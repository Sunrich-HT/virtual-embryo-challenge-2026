"""T1: whole-transcriptome heart at E12.5 (32,285 genes).  Submission EE_T1_R21_K1E1.

The target lies beyond the last released stage (E10.5), so the E10.5 cells are joined by real cells of two public E14.5
references and the whole file is shifted part of the way toward E14.5 (dose 0.30).

  carrier      The released E10.5 heart (24,979 cells) plus two public references measured later than the target, each
               turned into log1p(CP10K) on the 32,285-gene panel from raw counts:
                 WT610     610 wild-type E14.5 heart nuclei (GEO GSE272154, sample GSM8394736, 10x Multiome), a fixed
                           draw (seed 20261012) from the 8,482 called cells;
                 HeartMat  the 8,889 E14.5 cells of the HeartMat atlas (GEO GSE150817, CELLxGENE object).
               No held-out stage is read.
  composition  4,096 rows: 2,560 E10.5 + 819 WT610 + 717 HeartMat.  4,096 E10.5 cells are drawn (seed 0) and 1,536 row
               slots (seed 2) go to external rows: WT610 at fraction 0.20 (819 rows, seed 1) and HeartMat at the fraction
               of the fitted rule f = 0.07 + 0.17 * ratio, ratio = (12.5 - 10.5) / (13.75 - 10.5), i.e. 0.1746 rounded
               to 0.175 (717 rows, seed 102).  The 1,536 external rows are shuffled (seed 8) into the slots.
  shift        External rows are first put on the board's platform with fixed per-gene offsets (params/t1/offsets.npz:
               'nuc10x' for WT610, 'dropseq' for HeartMat): x -> log1p(expm1(x) * exp(-offset)) on non-zero entries.
               E10.5 rows are spread about their coarse-lineage centroid by a factor 2 in a 50-PC space (PCA of 8,000
               E10.5 cells on the 3,000 most variable genes), then scaled per gene so that the pseudobulk of all 4,096
               rows equals 0.7 * carrier pseudobulk + 0.3 * WT610 mean (scale ratio clipped to [1/3, 3]).
  head         The 32,285-gene board panel, float32 log1p(CP10K), no coordinates; gzip h5ad.
"""
from __future__ import annotations

from ..pipeline import Board, Context
from ..ops import dense, read_panel

CONFIG = dict(
    panel="panels/T1__test.genes.txt",     # 32,285-gene board panel
    carrier="released/T1/E10.5_RNA.h5ad",                 # released E10.5 heart, obs 'celltype'
    wt610_h5="public/GSM8394736_Wildtype_raw_feature_bc_matrix.h5",         # GEO GSM8394736, raw UMI (genes first)
    wt610_metrics="public/GSM8394736_Wildtype_per_barcode_metrics.csv.gz",  # GEO GSM8394736, is_cell calls
    heartmat="public/heartmat_287a43aa_a1bd_41bd_925e_0ac43fdb1228.h5ad",
    heartmat_age="E14.5",
    offsets="t1/offsets.npz",                                          # per-gene platform offsets (params)
    wt610_called=8482, wt610_cells=610,                                # called cells in GSM8394736, cells kept
    wt610_tile=4,                                                      # the pin's WT610 mean is over the bank x4
    carrier_t=10.5, target_t=12.5, late_t=13.75,                       # stages of carrier, target, external pool
    n_rows=4096,
    wt610_fraction=0.20,
    rule=(0.07, 0.17),                                                 # f = a + b * ratio, rounded to 3 decimals
    late_rows=(819, 717),                                              # WT610, HeartMat rows (checked)
    seeds=dict(wt610_bank=20261012, carrier=0, slots=2, wt610=1, heartmat=102, shuffle=8, pca_cells=0, pca=0),
    lineages={"CM": ["OFT/RV-CM", "IFT-CM", "AVC-CM", "RV-CM", "LV-CM", "SV-CM", "V-CM", "OFT-CM"],
              "SHF": ["pSHF", "aSHF", "JCF"], "PHM": ["pPHM", "aPHM"],
              "ENDO": ["Endothelium", "Endocardium", "BEC", "Endocardium-1", "Endocardium-2", "EndoMT Endocardium",
                       "Early VIC"],
              "EPI": ["Proepicardium", "ST", "Epicardium"], "PERI": ["Pericardium"],
              "ENDODERM": ["Foregut", "Hepatocyte", "Epithelium", "Gut Endoderm"],
              "NEURAL": ["Neural Tube", "NCC", "NCC-derived"], "SE": ["Surface Ectoderm"],
              "PM_EXEM": ["Paraxial Mesoderm", "EXEM"], "BLOOD": ["Blood"], "MAC": ["Macrophage"]},
    spread=2.0,                                                        # spread about the lineage centroid
    pca_cells=8000, pca_genes=3000, pca_k=50,                          # PCA sample, top-variance genes, PCs
    spread_floor=1e-3,                                                 # non-zero entries stay >= this
    pin_weight=0.3, pin_clip=3.0,                                      # target = 0.7 carrier + 0.3 WT610 mean
    obs_prefix="r21_",                                                 # obs names r21_00000 ... (file bytes)
    recipe_tag="K1_E1_dWT.2+dHM14_frule",
    units="native log1p(CP10K) source with inherited transport/spread/pin; final row totals not constrained to10000",
)


def load_wt610(ctx: Context, n_genes: int):
    """WT610 bank: 610 called nuclei drawn once from GSM8394736, raw UMI -> float32 log1p(CP10K) CSR."""
    import h5py, numpy as np, pandas as pd, scipy.sparse as sp
    calls = pd.read_csv(ctx.data(ctx.cfg["wt610_metrics"]), usecols=["gex_barcode", "is_cell"])
    with h5py.File(ctx.data(ctx.cfg["wt610_h5"]), "r") as f:
        m = f["matrix"]
        pool = np.flatnonzero(np.isin(m["barcodes"][:].astype(str), calls.gex_barcode[calls.is_cell == 1].to_numpy(str)))
        assert len(pool) == ctx.cfg["wt610_called"], len(pool)
        pick = np.random.default_rng(ctx.cfg["seeds"]["wt610_bank"]).choice(pool, size=ctx.cfg["wt610_cells"], replace=False)
        ptr, rows = m["indptr"][:], []
        for j in pick:
            ix, v = m["indices"][ptr[j]:ptr[j + 1]], m["data"][ptr[j]:ptr[j + 1]]
            g = ix < n_genes                                           # gene-expression features come first
            rows.append(sp.csr_matrix((v[g], (np.zeros(g.sum(), np.int64), ix[g])), shape=(1, n_genes)))
    counts = sp.vstack(rows, format="csr")
    counts.sort_indices()
    W = counts.astype(np.float64)
    W.data *= np.repeat(1e4 / np.asarray(counts.sum(1), dtype=np.int64).ravel(), np.diff(W.indptr))
    W.data = np.log1p(W.data)
    return W.astype(np.float32)


def load_heartmat(ctx: Context, genes: list):
    """HeartMat E14.5 cells: raw counts -> float32 log1p(CP10K) CSR on the panel (unmeasured genes 0)."""
    import anndata as ad, numpy as np, scipy.sparse as sp
    h = ad.read_h5ad(ctx.data(ctx.cfg["heartmat"]), backed="r")
    ix = np.flatnonzero(np.asarray(h.obs.age.astype(str)) == ctx.cfg["heartmat_age"])
    raw = sp.csr_matrix(h.raw.X[ix])
    names = np.asarray(h.raw.var.feature_name.astype(str))
    lib = np.asarray(raw.sum(1)).ravel()
    gi = {g: i for i, g in enumerate(genes)}
    cols = np.array([gi.get(n, -1) for n in names]); ok = cols >= 0
    X = sp.diags(1e4 / np.maximum(lib, 1)).dot(raw.astype(np.float32)).tocsr()
    X.data = np.log1p(X.data)
    X = X[:, np.where(ok)[0]].tocoo()
    h.file.close()
    return sp.csr_matrix((X.data, (X.row, cols[ok][X.col])), shape=(len(ix), len(genes)), dtype=np.float32)


def spread_about_lineage(rows, lineage, pool, cfg):
    """Spread rows about their lineage centroid in the PCA space of the carrier pool; zeros stay zero."""
    import numpy as np
    from sklearn.decomposition import PCA
    c = cfg
    S = pool[np.random.default_rng(c["seeds"]["pca_cells"]).choice(len(pool), min(c["pca_cells"], len(pool)), replace=False)]
    hv = np.sort(np.argsort(-S.var(0))[:c["pca_genes"]])
    pca = PCA(c["pca_k"], random_state=c["seeds"]["pca"]).fit(S[:, hv])
    mean, V = pca.mean_, pca.components_
    X = rows.copy()
    Z = X[:, hv] @ V.T
    Z -= mean.reshape(1, -1) @ V.T
    Zn = Z.copy()
    for g in np.unique(lineage):
        m = lineage == g; mu = Z[m].mean(0); Zn[m] = mu + c["spread"] * (Z[m] - mu)
    dX = ((Zn - Z) @ V).astype(np.float32)
    sub = X[:, hv]
    X[:, hv] = np.where(sub > 0, np.maximum(sub + dX, c["spread_floor"]), 0)
    return X


def to_board_platform(X, offset):
    """Rows of another platform -> board platform: log1p(expm1(x) * exp(-offset)) on non-zero entries."""
    import numpy as np
    return np.where(X > 0, np.log1p(np.expm1(X) * np.exp(-offset)[None, :]), 0).astype(np.float32)


def carrier(ctx: Context) -> dict:
    """Released E10.5 heart on the panel, and the two public E14.5 references."""
    import anndata as ad, numpy as np
    genes = read_panel(ctx.data(ctx.cfg["panel"]))
    a = ad.read_h5ad(ctx.data(ctx.cfg["carrier"]))
    X = a.X[:, a.var_names.get_indexer(genes)]
    ctx.pool.update(genes=genes, E105=dense(X).astype(np.float32),
                    lab=np.asarray(a.obs["celltype"]).astype(str), WT610=load_wt610(ctx, len(genes)),
                    HeartMat=load_heartmat(ctx, genes))
    p = ctx.pool
    return dict(E105_cells=len(p["E105"]), WT610_cells=p["WT610"].shape[0], HeartMat_cells=p["HeartMat"].shape[0],
                genes=len(genes))


def composition(ctx: Context) -> dict:
    """4,096 rows: E10.5 cells, with 1,536 slots given to WT610 and HeartMat rows."""
    import numpy as np
    c, s, p = ctx.cfg, ctx.cfg["seeds"], ctx.pool
    ratio = (c["target_t"] - c["carrier_t"]) / (c["late_t"] - c["carrier_t"])
    f = round(c["rule"][0] + c["rule"][1] * ratio, 3)
    ks = tuple(int(round(x * c["n_rows"])) for x in (c["wt610_fraction"], f))
    assert ks == c["late_rows"], ks
    n, n_late = c["n_rows"], sum(ks)
    idx = np.sort(np.random.default_rng(s["carrier"]).choice(len(p["E105"]), n, replace=False))
    late = np.zeros(n, bool); late[np.sort(np.random.default_rng(s["slots"]).permutation(n)[:n_late])] = True
    nl = np.flatnonzero(~late)
    W, HM = p["WT610"], p["HeartMat"]
    iw = np.random.default_rng(s["wt610"]).choice(np.arange(W.shape[0]), ks[0], replace=W.shape[0] < ks[0])
    ih = np.random.default_rng(s["heartmat"]).choice(np.arange(HM.shape[0]), ks[1], replace=HM.shape[0] < ks[1])
    ctx.rows.update(late=late, nl=nl, carrier=p["E105"][idx[nl]].copy(), lab=p["lab"][idx[nl]].copy(),
                    WT610=W[iw].toarray().astype(np.float32), HeartMat=HM[ih].toarray().astype(np.float32),
                    shuffle=np.random.default_rng(s["shuffle"]).permutation(n_late))
    return dict(rows=n, E105_rows=len(nl), WT610_rows=ks[0], HeartMat_rows=ks[1], f_rule=f)


def shift(ctx: Context) -> dict:
    """Platform offsets for external rows; spread and per-gene pin for E10.5 rows (dose 0.30)."""
    import numpy as np
    c, r, p = ctx.cfg, ctx.rows, ctx.pool
    off = np.load(ctx.param(c["offsets"]))
    ext = np.concatenate([to_board_platform(r["WT610"], off["nuc10x"]), to_board_platform(r["HeartMat"], off["dropseq"])])
    lineage = np.array([{l: g for g, ls in c["lineages"].items() for l in ls}.get(x, "OTHER") for x in r["lab"]])
    late, nl = r["late"], r["nl"]
    X = np.empty((c["n_rows"], len(p["genes"])), np.float32)
    X[late] = ext[r["shuffle"]]
    X[nl] = spread_about_lineage(r["carrier"], lineage, p["E105"], c)
    W = p["WT610"]
    wt_mean = np.asarray(W[np.tile(np.arange(W.shape[0]), c["wt610_tile"])].mean(0)).ravel().astype(np.float64)
    w = c["pin_weight"]
    target = (1 - w) * r["carrier"].mean(0, dtype=np.float64) + w * wt_mean
    need = np.maximum((len(X) * target - X[late].sum(0, dtype=np.float64)) / len(nl), 0)
    m = X[nl].mean(0, dtype=np.float64)
    X[nl] *= np.where(m > 1e-12, np.clip(need / np.maximum(m, 1e-12), 1 / c["pin_clip"], c["pin_clip"]), 1.0
                      ).astype(np.float32)[None, :]
    assert np.isfinite(X).all() and (X >= 0).all()
    ctx.X = X
    return dict(spread=c["spread"], pin_weight=w, pin_clip=c["pin_clip"])


def head(ctx: Context) -> dict:
    """Board format: panel order, float32, row names."""
    import numpy as np
    X, genes = ctx.X, ctx.pool["genes"]
    assert X.shape == (ctx.cfg["n_rows"], 32285) and len(genes) == 32285
    ctx.out.update(X=X.astype(np.float32), var_names=genes,
                   obs_names=[f"{ctx.cfg['obs_prefix']}{i:05}" for i in range(len(X))])
    return dict(rows=X.shape[0], genes=X.shape[1])



BOARD = Board(name="t1", title="T1 (E12.5 heart, whole transcriptome)", submission="EE_T1_R21_K1E1",
              file_name="R21_T1_K1_E1_dWT.2+dHM14_frule.h5ad",
              sha256="8167f6bcc0d237197bb02e4e97863bcdb1ef9e00b2df8e95db0b149cb2d663a0", threads=1, config=CONFIG,
              carrier=carrier, composition=composition, shift=shift, head=head,
              output=dict(gzip=True, uns={"r21_recipe": CONFIG["recipe_tag"], "units": CONFIG["units"]}))
