"""Whole leaf form: a score that separates humid monsoon Asia from other humid sites (Table 4, Fig. 5)."""
import numpy as np, pandas as pd
from clamp import *

leaf, climate, region = calibration()
floras = fossil_floras(leaf.columns)
Z, Zf = standardise(leaf, leaf), standardise(floras, leaf)
reg = region.values
asia = region.isin(MONSOON_ASIA).values
humid = ((climate.MAT > 18) & (climate.GSP > 100)).values
types = leaf_types(leaf.columns)
rng = np.random.default_rng(1)
boot = pd.DataFrame([flora_score(types.iloc[rng.integers(0, len(types), len(types))]) for _ in range(2000)])
Zb = standardise(boot, leaf)

every = np.ones(leaf.shape[1], bool)
tip_shape = np.array(["apex" in c or c in ("Obovate", "Elliptic", "Ovate") for c in leaf.columns])
target = asia.astype(float)
out, modern = {}, pd.DataFrame({"region": region, "monsoon_asia": asia, "warm_humid": humid})
table = pd.DataFrame(index=floras.index)
for name, cols in (("all", every), ("no_tip_shape", ~tip_shape)):
    held = np.full(len(leaf), np.nan)
    for g in pd.unique(reg[humid]):
        te = humid & (reg == g)
        tr = humid & ~te
        held[te] = ridge(Z[tr][:, cols], target[tr], Z[te][:, cols])
    table[name] = ridge(Z[humid][:, cols], target[humid], Zf[:, cols])
    low, high = np.percentile(ridge(Z[humid][:, cols], target[humid], Zb[:, cols]), [2.5, 97.5])
    right = (held[humid] > .5) == asia[humid]
    out[name] = {"sites": int(humid.sum()), "sites_monsoon_asia": int((humid & asia).sum()), "correct": int(right.sum()),
                 "wrong": list(leaf.index[humid][~right]) if name == "all" else None, "subathu_low": low, "subathu_high": high}
    modern[f"score_{name}"] = held

d = ((Zf[:, None] - Z[None]) ** 2).sum(axis=2)
strong = np.exp(log_ratio(climate)) > 5
table["ten_nearest_with_ratio_above_5"] = strong[np.argsort(d, axis=1)[:, :10]].sum(axis=1)
dm = ((Z[:, None] - Z[None]) ** 2).sum(axis=2)
np.fill_diagonal(dm, np.inf)
table["nearest_modern_distance"] = np.sqrt(d.min(axis=1))
out["modern_nearest_distance_p95"] = float(np.percentile(np.sqrt(dm.min(axis=1)), 95))

ma = leaf[humid & asia]
s = floras.loc["Subathu"]
small = list(leaf.columns[7:12])   # nanophyll to microphyll 2
out["leaf_size"] = {"subathu_small": s[small].sum(), "asia_small_mean": ma[small].sum(axis=1).mean(), "asia_small_max": ma[small].sum(axis=1).max(),
                    "subathu_attenuate": s["Attenuate_apex"], "asia_attenuate_mean": ma["Attenuate_apex"].mean(), "asia_attenuate_min": ma["Attenuate_apex"].min(),
                    "subathu_acute_teeth": s["Acute_teeth"], "asia_acute_teeth_mean": ma["Acute_teeth"].mean()}
RESULTS.mkdir(exist_ok=True)
table.round(3).to_csv(RESULTS / "table4_leaf_monsoon_score.csv")
modern.round(3).to_csv(RESULTS / "modern_leaf_monsoon_score.csv")
save_json("leaf_monsoon_score.json", out)
print(table.round(2).to_string())
