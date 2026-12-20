"""Small operations shared by every board: panel, dense view, log1p(CP10K), and writing a board file."""
from __future__ import annotations


def read_panel(path: str) -> list:
    """Gene names of a board panel file, in board order."""
    return open(path).read().split()


def dense(x):
    """Dense ndarray of a sparse or dense matrix."""
    import numpy as np, scipy.sparse as sp
    return x.toarray() if sp.issparse(x) else np.asarray(x)


def log1p_cp10k(counts):
    """log1p of counts per 10,000 (row-normalised), computed in float64, returned as float32."""
    import numpy as np
    c = np.asarray(counts, np.float64)
    return np.log1p(c / c.sum(1, keepdims=True) * 1e4).astype(np.float32)


def write_board(path: str, X, obs_names, var_names, coords=None, celltype=None, *, sparse=False, gzip=False, uns=None):
    """Write the board file: X (cells x genes), optional obs 'celltype' and obsm 'spatial_3D', optional uns."""
    import anndata as ad, pandas as pd, scipy.sparse as sp
    obs = pd.DataFrame({"celltype": pd.Categorical(celltype)} if celltype is not None else None, index=obs_names)
    a = ad.AnnData(sp.csr_matrix(X) if sparse else X, obs=obs, var=pd.DataFrame(index=var_names))
    if coords is not None:
        a.obsm["spatial_3D"] = coords
    for k, v in (uns or {}).items():
        a.uns[k] = v
    a.write_h5ad(path, compression="gzip" if gzip else None)
