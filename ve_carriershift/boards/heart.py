"""T2 heart: E12.5 extrapolation (500 genes, with 3-D coordinates).  Submission EE_T2HX_R288_f75J_PMIs_CSH25.

The target lies beyond the last released stage (E10.5), so real E10.5 cells are recomposed toward the heart lineage and
their molecules are moved along a measured developmental rate (dose 0.23).

  carrier      The released E10.5 heart specimen (167,864 cells): integer molecule counts (counts layer / per-row unit
               1, 1/2, 1/4 or 1/8), measured 3-D positions, and the cell annotation mapped to 8 lineage classes
               (0 VCM, 1 ACM, 2 ENDO, 3 EPI = heart lineage; 4 SHF, 5 NCC, 6 ENDOD, 7 OTHER).
  composition  25,000 target rows split over the classes: heart-lineage share 0.884, split among the four heart classes
               as in the heart territory of the specimen (organ outline grown from core heart cells, widened by one
               median 15th-neighbour distance, 21.457 um); the non-heart share 0.116 split as in the whole specimen.
               Class quotas are water-filled under class availability and floored, giving 24,996 distinct E10.5 cells;
               within each class cells are drawn by spatially stratified sampling (40 um voxels per section,
               seed 100 * 31 + class).
  shift        Molecule-level transport E10.5 -> E12.5.  Per gene j, m_j = exp(s * ln(12.5/10.5) * M_j), with M the
               per-unit-ln(time) rate measured on MOSTA heart bins between E9.5 and E14.5 (params/heart/mosta_rate_M.tsv).
               m_j < 1: the row's molecules of gene j are thinned binomially with probability m_j.
               m_j >= 1: Poisson((m_j - 1) * kbar_j * row_total / tbar) molecules are injected, kbar / tbar being the
               carrier's whole-tissue mean molecule profile / mean row total.  The dose s is the value at which the
               median expected injected mass fraction reaches the cap 0.0306, solved by 30 bisection steps on [0, 1]
               (s = 0.2316).
  head         Every row is thinned binomially to 75 % sequencing depth (same generator as the shift; a row left empty
               keeps its carrier molecules) and written as log1p(CP10K) over the 500-gene panel.  Each row keeps the
               measured position of its carrier cell plus isotropic Gaussian jitter (sd 15 um), and the cloud is scaled
               about its centroid by 433.7 / 413.06.
"""
from __future__ import annotations
from ..pipeline import Board, Context
from ..ops import log1p_cp10k, read_panel

CONFIG = dict(
    specimen="released/T2/E10.5.h5ad",                            # released E10.5 heart specimen (carrier)
    panel="panels/T2__heart__test_extrap.genes.txt",  # 500-gene heart board panel
    rate="heart/mosta_rate_M.tsv",                                              # params: MOSTA per-gene rate M
    heart_classes=[0, 1, 2, 3],                                                 # VCM, ACM, ENDO, EPI
    heart_share=0.884, n_target=25000, sampler_seed=100, voxel_um=40.0,         # 'H88' class mix and stratified sampler
    core_labels=["V-CM", "A-CM", "SV-CM", "OFT-CM", "IFT-CM", "Chamber-Endo", "Cush-EndoMT-Endo", "Valve-EndoMT-Endo",
                 "Epi", "Proepi"],                                              # labels seeding the heart-organ outline
    core_k=40, core_frac=0.5, link_k=15,                                        # core cell: >= 50 % core labels among 40 NN
    grid_um=15.0, grid_pad=6, closing_radius=3, shell_um=21.457,                # organ outline grid; A1 = outline + 1 shell
    t_carrier=10.5, t_target=12.5,
    injected_mass_cap=0.0306, dose_steps=30, depth=0.75, transport_key=[287, 99],
    jitter_um=15.0, jitter_key=[275, 99], coord_scale=433.7 / 413.06,
)

CLASSES = {  # specimen annotation -> lineage class; anything else is 7 OTHER
    0: ["V-CM", "OFT-CM"], 1: ["A-CM", "SV-CM", "IFT-CM"],
    2: ["Chamber-Endo", "Endo", "early-VEC", "BEC", "Great Artery Endoth", "HEM-Endoth", "Intra-Endoth-1", "Intra-Endoth-2",
        "Cush-EndoMT-Endo", "Valve-EndoMT-Endo", "DMP"],
    3: ["Epi", "Proepi", "Peri"],
    4: ["JCF", "aPHM", "pPHM", "Late-a-PHM", "Dorsal-PAM", "Lateral-PAM", "PAM-1", "PAM-2", "PAM-3", "PAM-4", "Branch Arch"],
    5: ["NCC"],
    6: ["Foregut", "D-FG", "a-FG", "Lateral FG", "Gut Endoderm", "Hindgut", "EXE-Endoderm", "Hepatocytes", "Bronchus"],
}


def row_units(cnt):
    """Per-row count unit (1, 1/2, 1/4, 1/8): the largest one that makes every count of the row an integer."""
    import numpy as np
    u = np.full(len(cnt), np.nan)
    for cand in (1.0, 0.5, 0.25, 0.125):
        ok = np.all(np.abs(cnt / cand - np.rint(cnt / cand)) < 1e-6, axis=1) & np.isnan(u)
        u[ok] = cand
    return u


def heart_territory(C, ct, cfg):
    """A1 heart territory: cells within one shell (21.457 um) of the closed organ outline grown from core heart cells."""
    import numpy as np, scipy.sparse as sp
    from scipy import ndimage
    from scipy.sparse.csgraph import connected_components
    from sklearn.neighbors import NearestNeighbors
    n, kc, kl = len(C), cfg["core_k"], cfg["link_k"]
    nb = NearestNeighbors(n_neighbors=kc + 1).fit(C).kneighbors(C)[1]
    core = np.isin(ct, cfg["core_labels"])[nb[:, 1:]].mean(1) >= cfg["core_frac"]
    r, c = np.repeat(np.arange(n), kl), nb[:, 1:kl + 1].ravel()
    keep = core[r] & core[c]
    _, lab = connected_components(sp.coo_matrix((np.ones(keep.sum(), np.int8), (r[keep], c[keep])), shape=(n, n)).tocsr(),
                                  directed=False)
    size = np.bincount(lab[core], minlength=lab.max() + 1)
    seed = core & np.isin(lab, np.flatnonzero(size >= max(0.10 * size.max(), 200)))   # drop core components < 10 % / 200
    h, pad, rc = cfg["grid_um"], cfg["grid_pad"], cfg["closing_radius"]
    ijk = np.floor((C - C.min(0)) / h + 1e-6).astype(np.int64) + pad
    occ = np.zeros(tuple(ijk.max(0) + pad + 1), bool)
    occ[tuple(ijk[seed].T)] = True
    b = np.arange(-rc, rc + 1)
    X, Y, Z = np.meshgrid(b, b, b, indexing="ij")
    M = ndimage.binary_fill_holes(ndimage.binary_closing(occ, structure=X ** 2 + Y ** 2 + Z ** 2 <= rc * rc))
    for k in range(M.shape[2]):
        M[:, :, k] = ndimage.binary_fill_holes(M[:, :, k])
    d = ndimage.distance_transform_edt(~M, sampling=h)[tuple(ijk.T)]
    return np.flatnonzero(d <= cfg["shell_um"] + 1e-9)


def stratified_pick(rows, C, n, vox, seed):
    """Draw n of `rows` spread over (section, 40 um x, 40 um y) voxels: largest-remainder voxel quotas, uniform draw within."""
    import numpy as np
    z = np.round(C[rows, 2], 3)
    xi = np.floor(C[rows, 0] / vox).astype(np.int64); yi = np.floor(C[rows, 1] / vox).astype(np.int64)
    key = np.stack([np.searchsorted(np.unique(z), z), xi - xi.min(), yi - yi.min()], 1)
    vid = np.unique(key, axis=0, return_inverse=True)[1].ravel()
    cnt = np.bincount(vid)
    exact = n * cnt / len(rows)
    q = np.floor(exact).astype(np.int64)
    frac = exact - q
    q[np.lexsort((np.arange(len(cnt)), -frac))[:n - q.sum()]] += 1
    rng = np.random.default_rng(seed)
    srt, bounds = np.argsort(vid, kind="stable"), np.concatenate([[0], np.cumsum(cnt)])
    keep = [rng.choice(rows[srt[bounds[v]:bounds[v + 1]]], q[v], replace=False) for v in range(len(cnt)) if q[v]]
    return np.sort(np.concatenate(keep))


def carrier(ctx: Context) -> dict:
    """Released E10.5 specimen: molecule counts, units, lineage classes, positions."""
    import anndata as ad, numpy as np, scipy.sparse as sp
    a = ad.read_h5ad(ctx.data(ctx.cfg["specimen"]))
    cnt = a.layers["counts"]
    cnt = np.ascontiguousarray(cnt.toarray() if sp.issparse(cnt) else cnt, np.float32)
    ct = a.obs["celltype"].astype(str).to_numpy()
    cls = {lab: c for c, labs in CLASSES.items() for lab in labs}
    ctx.pool.update(cnt=cnt, unit=row_units(cnt), tot=cnt.sum(1).astype(np.float64), ct=ct, n=len(ct),
                    C=np.asarray(a.obsm["spatial_3D"], float)[:, :3].copy(),
                    g=np.array([cls.get(x, 7) for x in ct], np.int8),
                    genes=read_panel(ctx.data(ctx.cfg["panel"])))
    return dict(E105_cells=len(ct), genes=int(cnt.shape[1]), classes=int(len(np.unique(ctx.pool["g"]))))


def composition(ctx: Context) -> dict:
    """24,996 distinct cells at heart-lineage share 0.884, spatially stratified within classes."""
    import numpy as np
    cfg, P = ctx.cfg, ctx.pool
    g, C, H, h, N = P["g"], P["C"], cfg["heart_classes"], cfg["heart_share"], cfg["n_target"]
    shares = lambda rows: np.bincount(g[rows], minlength=8).astype(float) / len(rows)
    whole, a1 = shares(np.arange(P["n"])), shares(heart_territory(C, P["ct"], cfg))
    nonh = whole.copy(); nonh[H] = 0; nonh /= nonh.sum()
    K = (1 - h) * nonh; K[H] += h * (a1[H] / a1[H].sum())
    K = K / np.sum(K)
    avail = np.bincount(g, minlength=8).astype(float)
    want, rem, open_ = np.zeros(8), float(N), K > 0
    for _ in range(10):                                       # water-filling under class availability
        w = np.where(open_, K, 0); w = w / w.sum() if w.sum() > 0 else w
        want_new = np.minimum(avail, want + rem * w); rem = N - want_new.sum(); want = want_new
        open_ = open_ & (want < avail - 0.5)
        if rem < 0.5 or not open_.any():
            break
    want = np.floor(want).astype(int)
    picks = []
    for c in range(8):
        pc = np.flatnonzero(g == c)
        if want[c] > 0:
            picks.append(pc if want[c] >= len(pc) else
                         stratified_pick(pc, C, int(want[c]), cfg["voxel_um"], cfg["sampler_seed"] * 31 + c))
    rows = np.sort(np.concatenate(picks))
    ctx.rows.update(rows=rows, g=g[rows])
    return dict(heart_mix=K.round(4).tolist(), rows=len(rows), per_class=np.bincount(g[rows], minlength=8).tolist())


def shift(ctx: Context) -> dict:
    """Molecule transport along the MOSTA rate M at the dose given by the injected-mass cap."""
    import numpy as np
    cfg, P, rows = ctx.cfg, ctx.pool, ctx.rows["rows"]
    cnt, unit, tot = P["cnt"], P["unit"], P["tot"]
    M = np.array([float(l.split("\t")[1]) for l in open(ctx.param(cfg["rate"])).read().splitlines()[1:]])
    LT = float(np.log(cfg["t_target"] / cfg["t_carrier"]))
    kbar, tbar = np.rint(cnt / unit[:, None]).mean(0), float(tot.mean())     # whole-tissue molecule profile
    k = np.rint(cnt[rows] / unit[rows][:, None]); mol = k.sum(1)

    def injection(s):
        """Median over rows of expected injected molecules / row molecules at dose s."""
        Lv = s * LT * M
        dn = np.exp(Lv) < 1
        lam = (np.exp(np.broadcast_to(Lv, k.shape)) - 1) * kbar[None, :] * (tot[rows] / tbar)[:, None]
        return float(np.median(np.where(dn[None, :], 0.0, np.maximum(lam, 0)).sum(1) / mol))

    cap, s = cfg["injected_mass_cap"], 1.0
    if injection(1.0) > cap:
        lo, hi = 0.0, 1.0
        for _ in range(cfg["dose_steps"]):
            mid = .5 * (lo + hi)
            lo, hi = (mid, hi) if injection(mid) < cap else (lo, mid)
        s = .5 * (lo + hi)
    rng = np.random.default_rng(cfg["transport_key"])
    m = np.exp(np.broadcast_to(s * LT * M, k.shape)); out = k.copy(); dn = m < 1
    out[dn] = rng.binomial(k[dn].astype(np.int64), m[dn])                       # down: binomial thinning
    lam = (m - 1) * kbar[None, :] * (tot[rows] / tbar)[:, None]
    out[~dn] = k[~dn] + rng.poisson(np.maximum(lam[~dn], 0))                    # up: Poisson injection
    ctx.X = out                                                                 # shifted molecule counts
    ctx.rows.update(rng=rng, k=k)                                               # the head continues this generator
    return dict(dose_s=s, ln_time_ratio=LT, injected_mass_median=injection(s), genes_up=int((M > 0).sum()))


def head(ctx: Context) -> dict:
    """75 % depth, log1p(CP10K), carrier positions with jitter and scale."""
    import numpy as np
    cfg, R = ctx.cfg, ctx.rows
    rows, k = R["rows"], R["k"]
    out = R["rng"].binomial(ctx.X.astype(np.int64), cfg["depth"]).astype(np.float64)   # 75 % sequencing depth
    z = out.sum(1) == 0; out[z] = k[z]                                                 # an emptied row keeps its carrier
    X = log1p_cp10k(out * ctx.pool["unit"][rows][:, None])
    CB = ctx.pool["C"][rows].astype(np.float32)
    J = np.random.default_rng(cfg["jitter_key"]).normal(0, cfg["jitter_um"], CB.shape)
    Cj = (CB.astype(np.float64) + J).astype(np.float32)
    c0 = Cj.astype(np.float64).mean(0)
    C = (c0 + cfg["coord_scale"] * (Cj.astype(np.float64) - c0)).astype(np.float32)
    ctx.out.update(X=np.ascontiguousarray(X, np.float32), coords=C, var_names=ctx.pool["genes"],
                   obs_names=[f"hxe125_{i:05d}" for i in range(len(rows))])
    return dict(rows=len(rows), genes=int(X.shape[1]))



BOARD = Board(name="heart", title="T2 heart (E12.5)", submission="EE_T2HX_R288_f75J_PMIs_CSH25",
              file_name="HX_R288_f75J_PMIs_CSH25.h5ad",
              sha256="4f48a7dc1b78106239d1b26f5f9f788a291c34d22f7da4dce75007bb8ed2db4e", threads=1, config=CONFIG,
              carrier=carrier, composition=composition, shift=shift, head=head)
