"""CLAMP-style leaf-climate model and the small helpers shared by all scripts."""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA, RAW = ROOT / "data", ROOT / "raw"
RESULTS, FIGURES = ROOT / "results", ROOT / "figures"
MONSOON_ASIA = ("India", "China", "Thailand", "Taiwan")
FLORAS = ["Subathu", "Liuqu", "Qiabulin", "Namling", "Gurha", "Tirap", "Kameng"]


def calibration():
    """Leaf scores and climate of the 177 modern sites, in the same order."""
    leaf = pd.read_csv(RAW / "calibration/PhysgAsia2AZ.csv", index_col=0).astype(float)
    climate = pd.read_csv(RAW / "calibration/WorldClim2_GRIDMet_Asia2AZ_22var.csv", index_col=0).astype(float)
    leaf.index, climate.index = leaf.index.str.strip(), climate.index.str.strip()
    if len(leaf) != 177 or len(climate) != 177:
        raise ValueError("expected 177 calibration sites")
    climate.index = leaf.index
    region = pd.read_csv(DATA / "modern_site_regions.csv", index_col=0)["region"].reindex(leaf.index)
    if region.isna().any():
        raise ValueError("a calibration site has no region")
    return leaf, climate.rename(columns={"Three_WET": "WET3", "Three_DRY": "DRY3"}), region


def leaf_types(columns):
    """The 85 Subathu leaf types, one row each."""
    d = pd.read_csv(DATA / "subathu_leaf_types.csv", index_col=0).astype(float)
    return d.set_axis(columns, axis=1)


def flora_score(types):
    """Percentage score of a flora. Bases are averaged over the types whose base is preserved."""
    base = list(types.columns[20:23])
    score = 100 * types.mean()
    score[base] = 100 * types.loc[types[base].sum(axis=1) > 0, base].mean()
    return score


def fossil_floras(columns):
    """Leaf scores of Subathu (from its leaf types) and of six published floras."""
    pub = pd.read_csv(DATA / "published_flora_leaf_scores.csv", index_col=0).set_axis(columns, axis=1)
    sub = flora_score(leaf_types(columns)).to_frame("Subathu").T
    return pd.concat([sub, pub]).loc[FLORAS]


def fit(leaf, climate, axes=4):
    """Canonical correspondence analysis, passive placement and one quadratic per climate variable.

    Returns predict(scores) and place(scores); both take an array with one row per sample.
    """
    Y = leaf.values / leaf.values.sum()
    r, c = Y.sum(axis=1), Y.sum(axis=0)
    keep = c > 0
    Q = (Y - np.outer(r, c))[:, keep] / np.sqrt(np.outer(r, c[keep]))
    X = climate.values - r @ climate.values
    X = X / np.sqrt(r @ X**2)
    q, _ = np.linalg.qr(X * np.sqrt(r)[:, None])
    U, d, Vt = np.linalg.svd(q @ (q.T @ Q), full_matrices=False)
    U, d, Vt = U[:, :axes], d[:axes], Vt[:axes]
    species = Vt.T / np.sqrt(c[keep])[:, None]

    def place(A):
        A = np.asarray(A, float)
        return (A / A.sum(axis=1, keepdims=True))[:, keep] @ species / d

    lc = U / np.sqrt(r)[:, None]
    biplot = (X * r[:, None]).T @ lc

    def vector(A):          # position along each climate vector
        return place(A) @ biplot.T / np.linalg.norm(biplot, axis=1)

    v = vector(leaf.values)
    curves = [np.polyfit(v[:, j], climate.values[:, j], 2) for j in range(climate.shape[1])]

    def predict(A):
        w = vector(A)
        return np.column_stack([np.polyval(p, w[:, j]) for j, p in enumerate(curves)])

    return predict, place


def held_out(leaf, climate, groups):
    """Predict every site from a model fitted without its group."""
    out = pd.DataFrame(np.nan, index=leaf.index, columns=climate.columns)
    groups = np.asarray(groups, dtype=object)
    for g in pd.unique(groups):
        te = groups == g
        out.loc[te] = fit(leaf[~te], climate[~te])[0](leaf.values[te])
    return out


def log_ratio(climate, floor=1.0):
    """ln of rain in the three wettest over the three driest months (cm), floored at 1 cm."""
    return np.log(climate["WET3"].clip(lower=1) / climate["DRY3"].clip(lower=floor)).values


def r2(obs, pred):
    obs, pred = np.asarray(obs), np.asarray(pred)
    return 1 - ((pred - obs) ** 2).sum() / ((obs - obs.mean()) ** 2).sum()


def rmse(obs, pred):
    return float(np.sqrt(np.mean((np.asarray(pred) - np.asarray(obs)) ** 2)))


def standardise(A, reference):
    """Leaf scores rescaled to a common row total, then z-scored on the modern sites."""
    a = A.values / A.values.sum(axis=1, keepdims=True) * 700
    m = reference.values / reference.values.sum(axis=1, keepdims=True) * 700
    return (a - m.mean(axis=0)) / m.std(axis=0, ddof=1)


def ridge(Xtr, ytr, Xte, lam=50):
    mu = Xtr.mean(axis=0)
    A = Xtr - mu
    b = np.linalg.solve(A.T @ A + lam * np.eye(A.shape[1]), A.T @ (ytr - ytr.mean()))
    return ytr.mean() + (Xte - mu) @ b


def nearest_mean(Xtr, ytr, Xte, k=10):
    d = ((Xte[:, None] - Xtr[None]) ** 2).sum(axis=2)
    return ytr[np.argsort(d, axis=1)[:, :k]].mean(axis=1)


def save_json(name, values):
    import json
    RESULTS.mkdir(exist_ok=True)
    clean = {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in values.items()}
    (RESULTS / name).write_text(json.dumps(clean, indent=2, default=float), encoding="utf8")
