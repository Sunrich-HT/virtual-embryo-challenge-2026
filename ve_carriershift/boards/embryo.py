"""T2 whole embryo: E7.75 interpolation (497 genes, cell types, 3-D coordinates).  Submission EE_T2EI_R268_OVFEC.

The hidden E7.75 embryo lies between two released embryos, E7.5 and E8.0. The prediction is built in four steps.

  carrier      Load the released E7.5 and E8.0 embryos over the board's 498-gene panel (expression, coordinates, cell
               types), and fit a 30-component PCA on 8,000 cells drawn from both. Load the stored placement design:
               5,000 positions produced before the deadline by a wall-clock-budgeted optimiser (read, not re-run).
  composition  Draw 5,000 real cells without replacement, 2,500 from each embryo (mixing weight 0.5, seed 261), and
               shuffle them.
  shift        Dose 0: the expression of the drawn cells is passed on unchanged.
  head         Assign each drawn cell to one designed position, in three passes:
                 1. linear-sum assignment on squared distance between each cell's own (canonical, flip-matched)
                    coordinate and the position;
                 2. a second linear-sum assignment whose cost adds an expression-smoothness term (PCA embedding of the
                    cell vs the mean embedding of the 15 cells nearest the position) at 8x the base distance cost, and a
                    cell-type term (share of those 15 neighbours of another type) at 16x;
                 3. swap passes that exchange same-type neighbouring cells between a fixed subset of positions and the
                    rest, so that the subset's mean feature vector matches the whole set: first PCA moment features
                    (2,000 positions), then gene-pair variogram features (1,500 positions), 3 passes each.
               Write log1p(CP10K) expression for 497 genes (the panel minus AI646519) with each cell's own type label,
               and scale the design so the cloud has RMS radius 255.65.
"""
from __future__ import annotations

from ..pipeline import Board, Context, sha256
from ..ops import dense, read_panel

CONFIG = dict(
    stages=("E7.5", "E8.0"),                                         # released embryos that bracket E7.75
    specimen_files={"E7.5": "released/T2/E7.5.h5ad",    # released validation truth
                    "E8.0": "released/T2/E8.0.h5ad"},                # released training embryo
    gene_panel="panels/T2__embryo__val_interp.genes.txt",    # the board's published 498-gene panel
    panel_genes=498,
    dropped_gene="AI646519",                                         # not written; 497 genes remain
    design="embryo/des_OVF_EC.npz",                                  # stored 5,000 placement positions
    design_sha256="4e3fc3222133aad96ead47d137ba406cce58d8ab5833c89375a730c2c57da489",
    pca_components=30, pca_fit_cells=8000, pca_seed=0,               # expression embedding used by the head
    mix=0.5, n_rows=5000, seed=261,                                  # composition; seed 261 also drives the swap passes
    shift_dose=0.0,
    flip_grid=16, flip_extent=3.0,                                   # voxel grid (16^3 over +-3 RMS) for flip matching
    neighbours=15,                                                   # cells per position neighbourhood
    expr_weight=8.0, type_weight=16,                                 # second assignment: multiples of the base cost
    swap_passes=3, subset_seed=0,
    moment_subset=2000,                                              # positions in the PCA-moment swap subset
    variogram_subset=1500, variogram_pairs=4000, variogram_seed=4321,  # variogram swap subset and gene-pair draw
    coord_rms=255.65,                                                # RMS radius of the written cloud
)


# ---------------------------------------------------------------------------------------------------- data loading

def load_specimen(path: str, genes: list) -> dict:
    """Expression (float32, panel order), 3D coordinates and cell types of one released embryo."""
    import anndata as ad
    import numpy as np
    a = ad.read_h5ad(path)
    C = np.asarray(a.obsm["spatial_3D"], float)[:, :3].copy()
    ct = a.obs["celltype"].astype(str).to_numpy()
    pos = a.var_names.get_indexer(genes)
    assert (pos >= 0).all(), path
    X = dense(a.X[:, pos]).astype(np.float32)
    return dict(X=X, C=C, ct=ct)


# ---------------------------------------------------------------------------------------------------- geometry helpers

def rms(C):
    """RMS distance of a point cloud from its centroid."""
    import numpy as np
    Xc = C - C.mean(0)
    return float(np.sqrt((Xc ** 2).sum(1).mean()))


def canonical(C):
    """Centre, rotate onto principal axes and scale to RMS radius 1."""
    import numpy as np
    X = np.asarray(C, float)
    X = X - X.mean(0)
    _, _, Vt = np.linalg.svd(X, full_matrices=False)
    Z = X @ Vt.T
    return Z / np.sqrt((Z ** 2).sum(1).mean())


def voxel_mask(Z, cfg):
    """Occupied voxels of a canonical cloud on the 16^3 grid over [-3, 3)^3."""
    import numpy as np
    ng, ext = cfg["flip_grid"], cfg["flip_extent"]
    v = np.floor((np.clip(Z, -ext, ext - 1e-9) + ext) / (2 * ext) * ng).astype(int)
    m = np.zeros(ng ** 3, bool)
    m[v[:, 0] * ng * ng + v[:, 1] * ng + v[:, 2]] = True
    return m


def cell_and_position_frames(cells_xyz, positions, cfg):
    """Canonical frames of the drawn cells' own coordinates and of the design; cells get the axis flip that best
    overlaps the design's voxel occupancy (Dice; first of the 8 flips on ties)."""
    import itertools
    import numpy as np
    Zs, Zt = canonical(cells_xyz), canonical(positions)
    ref = voxel_mask(Zt, cfg)

    def dice(f):
        a = voxel_mask(Zs * f, cfg)
        return 2 * float((a & ref).sum()) / max(float(a.sum() + ref.sum()), 1.0)
    flip = max(np.array(list(itertools.product((1, -1), repeat=3)), float), key=dice)
    return Zs * flip, Zt


def knn_self(P, k):
    """Indices of the k nearest points of each point in P (itself first)."""
    from sklearn.neighbors import NearestNeighbors
    return NearestNeighbors(n_neighbors=k).fit(P).kneighbors(P)[1]


# ---------------------------------------------------------------------------------------------------- assignment chain

def assign_by_distance(Dm):
    """Pass 1: linear-sum assignment minimising total squared cell-to-position distance. Returns o[position] = row."""
    import numpy as np
    from scipy.optimize import linear_sum_assignment
    i, j = linear_sum_assignment(Dm)
    o = np.empty(len(Dm), int)
    o[i] = j
    return o


def assign_with_expression_and_type(Dm, Zs, Zt, emb, lab, o_dist, cfg):
    """Pass 2: linear-sum assignment on distance + expression smoothness + cell-type agreement.

    For each position, its 15 nearest drawn cells (by their own coordinates) define a neighbourhood. The expression term
    is the squared distance between a cell's normalised PCA embedding and the mean embedding of the neighbourhood; the
    type term is the share of the neighbourhood not of the cell's type. Both are scaled so that, at the pass-1
    assignment, their mean equals expr_weight x and type_weight x the mean distance cost."""
    import numpy as np
    from scipy.optimize import linear_sum_assignment
    from scipy.spatial import cKDTree
    nb = cKDTree(Zs).query(Zt, k=cfg["neighbours"])[1]
    types = np.unique(lab)
    ti = np.searchsorted(types, lab)
    onehot = np.eye(len(types))[ti]
    Etype = 1.0 - onehot[nb].mean(1)[:, ti]
    fe = emb[nb].mean(1)
    Eexpr = (fe ** 2).sum(1)[:, None] + (emb ** 2).sum(1)[None] - 2 * fe @ emb.T
    r = np.arange(len(Zt))
    base = float(Dm[r, o_dist].mean())
    lam_expr = cfg["expr_weight"] * base / max(float(Eexpr[r, o_dist].mean()), 1e-12)
    lam_type = base / max(float(Etype[r, o_dist].mean()), 1e-12)
    C = Dm + lam_expr * Eexpr + cfg["type_weight"] * lam_type * Etype
    i, j = linear_sum_assignment(C)
    o = np.empty(len(Zt), int)
    o[i] = j
    return o


def moment_features(emb):
    """Per-cell PCA features and their pairwise products (upper triangle), each block scaled by 1/sqrt(width)."""
    import numpy as np
    iu = np.triu_indices(emb.shape[1])
    s2 = (emb[:, :, None] * emb[:, None, :])[:, iu[0], iu[1]]
    return np.hstack([emb / np.sqrt(emb.shape[1]), s2 / np.sqrt(s2.shape[1])]).astype(np.float32)


def variogram_features(X, cfg):
    """Per-cell sqrt|x_g - x_h| over 4,000 random gene pairs (pairs with g == h dropped)."""
    import numpy as np
    G = X.shape[1]
    rng = np.random.default_rng(cfg["variogram_seed"])
    gi = rng.integers(0, G, cfg["variogram_pairs"])
    gj = rng.integers(0, G, cfg["variogram_pairs"])
    k = gi != gj
    return (np.abs(X[:, gi[k]] - X[:, gj[k]]) ** 0.5).astype(np.float32)


def position_subset(n, size, cfg):
    """A fixed random subset of position indices (seed 0)."""
    import numpy as np
    return np.random.default_rng(cfg["subset_seed"]).choice(n, min(size, n), replace=False)


def swap_to_match_subset_mean(F, lab_rows, nb, o, subset, cfg):
    """Pass 3: greedy swaps so the subset's mean feature vector approaches the mean over all drawn cells.

    Positions in the subset are visited in random order (seed 261); each may swap its cell with that of one of its 14
    nearest positions outside the subset holding a cell of the same type, taking the swap that lowers the squared error
    most. Repeated for swap_passes passes. Returns the new o[position] = row."""
    import numpy as np
    rng = np.random.default_rng(cfg["seed"])
    o = o.copy()
    lab = lab_rows[o]
    inside = np.zeros(len(o), bool)
    inside[subset] = True
    Fp = F[o]
    target = F.mean(0)
    s = Fp[inside].sum(0)
    m = inside.sum()
    cur = float(((s / m - target) ** 2).sum())
    for _ in range(cfg["swap_passes"]):
        for p in rng.permutation(np.flatnonzero(inside)):
            cands = nb[p][1:]
            cands = cands[(lab[cands] == lab[p]) & ~inside[cands]]
            best = None
            for q in cands:
                sn = s - Fp[p] + Fp[q]
                v = float(((sn / m - target) ** 2).sum())
                if v < cur and (best is None or v < best[0]):
                    best = (v, q, sn)
            if best is not None:
                cur, q, s = best
                Fp[p], Fp[q] = Fp[q].copy(), Fp[p].copy()
                o[p], o[q] = o[q], o[p]
    return o


# ---------------------------------------------------------------------------------------------------- the four steps

def carrier(ctx: Context) -> dict:
    """Released E7.5 and E8.0 embryos over the panel, the expression PCA, and the stored placement design."""
    import numpy as np
    from sklearn.decomposition import PCA
    cfg = ctx.cfg
    genes = read_panel(ctx.data(cfg["gene_panel"]))
    assert len(genes) == cfg["panel_genes"]
    A, B = (load_specimen(ctx.data(cfg["specimen_files"][s]), genes) for s in cfg["stages"])
    Xsrc = np.vstack([A["X"], B["X"]])
    rng = np.random.default_rng(cfg["pca_seed"])
    fit_rows = Xsrc[rng.choice(len(Xsrc), min(cfg["pca_fit_cells"], len(Xsrc)), replace=False)]
    pca = PCA(cfg["pca_components"], random_state=cfg["pca_seed"]).fit(fit_rows)
    design = ctx.param(cfg["design"])
    assert sha256(design) == cfg["design_sha256"]
    Zd = np.load(design)["X"].astype(float)
    assert len(Zd) == cfg["n_rows"]
    ctx.pool.update(A=A, B=B, genes=genes, pca=pca, Zd=Zd)
    return dict(stages=list(cfg["stages"]), cells=[len(A["X"]), len(B["X"])], genes=len(genes), design_rows=len(Zd))


def composition(ctx: Context) -> dict:
    """2,500 cells from each embryo without replacement, then shuffled (one generator, seed 261)."""
    import numpy as np
    cfg, A, B = ctx.cfg, ctx.pool["A"], ctx.pool["B"]
    n = cfg["n_rows"]
    rng = np.random.default_rng(cfg["seed"])
    nB = int(round(cfg["mix"] * n))
    ia = rng.choice(len(A["X"]), n - nB, replace=False)
    ib = rng.choice(len(B["X"]), nB, replace=False)
    p = rng.permutation(n)
    ctx.rows.update(X=np.vstack([A["X"][ia], B["X"][ib]])[p], xyz=np.vstack([A["C"][ia], B["C"][ib]])[p],
                    lab=np.r_[A["ct"][ia], B["ct"][ib]][p], src=np.r_[np.zeros(len(ia), int), np.ones(len(ib), int)][p])
    src = ctx.rows["src"]
    return dict(rows=n, from_E75=int((src == 0).sum()), from_E80=int((src == 1).sum()))


def shift(ctx: Context) -> dict:
    """Dose 0: expression of the drawn cells is unchanged."""
    assert ctx.cfg["shift_dose"] == 0.0
    ctx.X = ctx.rows["X"]
    return dict(dose=0.0)


def head(ctx: Context) -> dict:
    """Place the drawn cells on the designed positions and put the result in board format."""
    import numpy as np
    cfg, D, Zd = ctx.cfg, ctx.rows, ctx.pool["Zd"]
    n = len(Zd)
    Zs, Zt = cell_and_position_frames(D["xyz"], Zd, cfg)
    Dm = ((Zt[:, None, :] - Zs[None, :, :]) ** 2).sum(-1)
    emb = ctx.pool["pca"].transform(D["X"])
    emb = emb / np.sqrt(emb.var(0).sum())
    o = assign_by_distance(Dm)
    o = assign_with_expression_and_type(Dm, Zs, Zt, emb, D["lab"], o, cfg)
    nb = knn_self(Zt, cfg["neighbours"])
    o = swap_to_match_subset_mean(moment_features(emb), D["lab"], nb, o, position_subset(n, cfg["moment_subset"], cfg), cfg)
    o = swap_to_match_subset_mean(variogram_features(D["X"], cfg), D["lab"], nb, o,
                                  position_subset(n, cfg["variogram_subset"], cfg), cfg)
    X0 = ctx.X[o].astype(np.float32)
    k = cfg["coord_rms"] / rms(Zd)
    keep = [i for i, g in enumerate(ctx.pool["genes"]) if g != cfg["dropped_gene"]]
    ctx.out.update(X=np.ascontiguousarray(X0[:, keep], dtype=np.float32), coords=Zd * k,
                   celltype=[str(x) for x in D["lab"][o]], var_names=[ctx.pool["genes"][i] for i in keep],
                   obs_names=[str(i) for i in range(n)])
    return dict(rows=n, genes=len(keep), scale_k=float(k), coord_rms=rms(ctx.out["coords"]),
                cell_types=len(set(ctx.out["celltype"])))



BOARD = Board(name="embryo", title="T2 whole embryo, E7.75 interpolation", submission="EE_T2EI_R268_OVFEC",
              file_name="EI_OVF_EC_E0_um255.h5ad",
              sha256="c892c7ca5802601aae197d81e1ffa47eb6557e667e3b40a62942d1ddc77ed4ae", threads=8, config=CONFIG,
              carrier=carrier, composition=composition, shift=shift, head=head,
              output=dict(sparse=True, gzip=True))
