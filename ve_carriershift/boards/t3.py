"""T3: beta-catenin knockout at E8.75 (500 genes, with 3-D coordinates).  Submission EE_T3_bcat_R218_DKR.

The knockout is read as a developmental delay: the file holds only real wild-type cells, half of them taken one stage early.

  carrier      Wild-type E8.5 (validation truth release) and wild-type E8.75 cells over the 500-gene panel.  Half-integer
               molecule counts are rounded stochastically (E8.75 seed 146000, E8.5 seed 214850).  E8.75 cells keep their
               released cell type; E8.5 cells are labelled by a kNN(15) classifier on a 30-component PCA of log-normalised
               E8.75 expression (8,000 E8.75 cells, seed 0).  The E8.75 carrier pool is a seeded draw of 7,449 rows (seed 141001).
  composition  7,449 rows: 3,725 random E8.5 cells, then 3,724 random cells of the E8.75 carrier pool (keep fraction 0.5,
               3,724.5 rounded half-to-even); one generator, seed 284741.
  shift        Dose 0: the operator is the identity; the delay is carried entirely by the composition.
  head         log1p(1e4 * counts / row total) at native depth, stored as float32.  E8.75 rows keep their own position; each
               E8.5 row takes the position of a not-yet-used E8.75 cell of the same class from outside the carrier pool
               (any class if none is left), drawn uniformly with seed 218001.
"""
from __future__ import annotations
from ..pipeline import Board, Context
from ..ops import dense, log1p_cp10k

CONFIG = dict(
    e875_file="released/T2/E8.75.h5ad",                 # wild-type E8.75: carriers, classifier training set, coordinates
    e85_file="released/T2/E8.5.h5ad",      # wild-type E8.5: the earlier-stage donors
    e875_round_seed=146000,                             # stochastic rounding of E8.75 half-integer counts
    e85_round_seed=214850,                              # stochastic rounding of E8.5 half-integer counts
    pool_seed=141001,                                   # draw of the E8.75 carrier pool
    n_rows=7449,                                        # rows of the file (= size of the carrier pool)
    clf_cells=8000, clf_seed=0, clf_pcs=30, clf_k=15,   # cell-type classifier for E8.5 cells
    clf_threads=8,                                      # BLAS threads while fitting/applying the classifier (as the original check)
    keep_frac=0.5,                                      # share of rows that are kept E8.75 carriers
    composition_seed=284741,                            # 216777 + int(sha256(design JSON)[:8], 16) % 100000, design
                                                        # {"base": "donor", "depth": "keep", "dsrc": "near", "keep875": 0.5}
    shift_dose=0.0,                                     # identity operator
    coord_seed=218001,                                  # draw of E8.5 rows' coordinates
)


def round_counts(x, seed):
    """Stochastic rounding of half-integer counts to int32."""
    import numpy as np
    x = np.asarray(x, np.float64); fl = np.floor(x)
    return (fl + (np.random.default_rng(seed).random(x.shape) < x - fl)).astype(np.int32)


def classify_cell_types(w8, X, cfg):
    """Cell types of X by kNN on PCA of log-normalised E8.75 expression."""
    import numpy as np
    from sklearn.decomposition import PCA
    from sklearn.neighbors import KNeighborsClassifier
    from threadpoolctl import threadpool_limits
    W = dense(w8.X).astype(np.float32); lab = np.asarray(w8.obs["celltype"]).astype(str)
    idx = np.random.default_rng(cfg["clf_seed"]).choice(len(W), min(cfg["clf_cells"], len(W)), replace=False)
    with threadpool_limits(cfg["clf_threads"]):
        pca = PCA(cfg["clf_pcs"], random_state=cfg["clf_seed"]).fit(W[idx])
        knn = KNeighborsClassifier(cfg["clf_k"]).fit(pca.transform(W[idx]), lab[idx])
        return np.asarray(knn.predict(pca.transform(np.asarray(X, np.float32)))).astype(str)


def carrier(ctx: Context) -> dict:
    """Wild-type E8.5 and E8.75 counts and cell types; the E8.75 carrier pool."""
    import numpy as np, anndata as ad
    cfg = ctx.cfg
    w8 = ad.read_h5ad(ctx.data(cfg["e875_file"])); genes = list(w8.var_names)
    x8 = round_counts(dense(w8.layers["counts"]), cfg["e875_round_seed"])
    pool8 = np.sort(np.random.default_rng(cfg["pool_seed"]).choice(len(x8), cfg["n_rows"], replace=False))
    a = ad.read_h5ad(ctx.data(cfg["e85_file"])); col = a.var_names.get_indexer(genes)
    x5 = round_counts(dense(a.layers["counts"])[:, col], cfg["e85_round_seed"])
    lab5 = classify_cell_types(w8, dense(a.X)[:, col].astype(np.float32), cfg)
    ctx.pool.update(genes=genes, x8=x8, lab8=w8.obs.celltype.values.astype(str), pool8=pool8,
                    coords8=np.asarray(w8.obsm["spatial_3D"], np.float64), x5=x5, lab5=lab5)
    return dict(E85_cells=len(x5), E875_cells=len(x8), E875_carrier_pool=len(pool8))


def composition(ctx: Context) -> dict:
    """3,725 E8.5 rows followed by 3,724 rows of the E8.75 carrier pool."""
    import numpy as np
    cfg, P = ctx.cfg, ctx.pool
    n_keep = round(cfg["keep_frac"] * cfg["n_rows"]); n_early = cfg["n_rows"] - n_keep
    rng = np.random.default_rng(cfg["composition_seed"])
    i5 = np.sort(rng.choice(len(P["x5"]), n_early, replace=False))
    i8 = np.sort(rng.choice(P["pool8"], n_keep, replace=False))
    ctx.rows.update(counts=np.vstack([P["x5"][i5], P["x8"][i8]]).astype(np.int64), e85_lab=P["lab5"][i5], e875_row=i8)
    return dict(E85_rows=n_early, E875_rows=n_keep)


def shift(ctx: Context) -> dict:
    """Dose 0: the composed rows pass unchanged."""
    ctx.X = ctx.rows["counts"]
    return dict(dose=ctx.cfg["shift_dose"])


def head(ctx: Context) -> dict:
    """log1p(CP10K) at native depth; positions from wild-type E8.75 cells of the same class."""
    import numpy as np
    P, R = ctx.pool, ctx.rows
    y = log1p_cp10k(ctx.X)                              # native depth
    g = np.random.default_rng(ctx.cfg["coord_seed"])
    taken = np.zeros(len(P["x8"]), bool); taken[P["pool8"]] = True       # carrier pool and already-used rows
    rows5, fallback = [], 0
    for c in R["e85_lab"]:
        cand = np.flatnonzero((P["lab8"] == c) & ~taken)
        if len(cand) == 0:
            cand = np.flatnonzero(~taken); fallback += 1
        r = int(cand[g.integers(len(cand))]); taken[r] = True; rows5.append(r)
    crow = np.concatenate([np.array(rows5, np.int64), R["e875_row"]])
    ctx.out.update(X=y, coords=P["coords8"][crow], obs_names=[str(i) for i in range(len(y))], var_names=P["genes"])
    return dict(rows=len(y), genes=y.shape[1], coord_fallback=fallback)



BOARD = Board(name="t3", title="T3 beta-catenin knockout, E8.75", submission="EE_T3_bcat_R218_DKR",
              file_name="T3_bcat_R218_A_DKR.h5ad",
              sha256="a0fd8a52fed84758e682941360114ed5153e16848cb7432f09f2d79ff5ef82a1", threads=0, config=CONFIG,
              carrier=carrier, composition=composition, shift=shift, head=head)
