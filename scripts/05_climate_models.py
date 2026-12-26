"""Rainfall seasonality in nine DeepMIP models at six fossil sites (Table 3, Section 4.4)."""
import json
import numpy as np, pandas as pd
from scipy.stats import spearmanr
from clamp import DATA, RESULTS, save_json

MONTHS = [f"m{i:02d}" for i in range(1, 13)]
SITES = ["Nangwalbibra", "Subathu", "Gurha", "Changchang", "Youganwo", "Markam"]


def season(p):
    """p: monthly rain in mm, last axis months. Ratio (dry rain floored at 10 mm), wet and dry rain."""
    s = np.sort(p, axis=-1)
    wet, dry = s[..., 9:].sum(-1), s[..., :3].sum(-1)
    return wet / np.maximum(dry, 10), wet, dry


rain = pd.read_csv(DATA / "deepmip_site_monthly_rain.csv")
rain["ratio"], rain["wet"], rain["dry"] = season(rain[MONTHS].values)
rain["annual"] = rain[MONTHS].sum(axis=1)
rain["jjas"] = 100 * rain[MONTHS[5:9]].sum(axis=1) / rain.annual
rain["peak"] = rain[MONTHS].values.argmax(axis=1) + 1
f1 = json.loads((RESULTS / "modern_test.json").read_text(encoding="utf8"))["factor_single"]
rows, change, out = [], {}, {}
for s in SITES:
    e, p = (rain[(rain.site == s) & (rain.period == k)].set_index("model") for k in ("Eocene", "PI"))
    p = p.loc[e.index]
    change[s] = e.ratio / p.ratio
    rows.append({"site": s, **{f"{v}_{k}{q}": f(x[v]) for v in ("ratio",) for k, x in (("PI", p), ("Eocene", e))
                               for q, f in (("", np.median), ("_min", np.min), ("_max", np.max))},
                 **{f"{v}_{k}": np.median(x[v]) / (10 if v != "jjas" else 1) for v in ("wet", "dry", "jjas") for k, x in (("PI", p), ("Eocene", e))},
                 "annual_min_m": e.annual.min() / 1000, "annual_max_m": e.annual.max() / 1000,
                 "models_ratio_lower": int((change[s] < 1).sum()), "models_wet_higher": int((e.wet > p.wet).sum()),
                 "models_dry_higher": int((e.dry > p.dry).sum()), "beyond_leaf_error": int((np.abs(np.log(change[s])) > np.log(f1)).sum()),
                 "peaks": " ".join(map(str, e.peak))})
table = pd.DataFrame(rows).set_index("site")
table.round(3).to_csv(RESULTS / "table3_models.csv")
pd.DataFrame(change).round(4).to_csv(RESULTS / "model_change.csv")

# the same assumed latitude in every model
sweep = pd.read_csv(DATA / "deepmip_subathu_latitude_sweep.csv")
sweep["ratio"] = season(sweep[MONTHS].values)[0]
lat = np.arange(-3, 13)
curves = pd.DataFrame({m: np.exp(np.interp(lat, g.latitude, np.log(g.ratio))) for m, g in sweep.groupby("model", sort=False)}, index=lat)
curves["median"] = np.exp(np.log(curves).median(axis=1))
curves.round(4).to_csv(RESULTS / "latitude_sweep.csv", index_label="latitude")

grid = pd.read_csv(DATA / "asia_grid_ratio.csv")
models = grid.drop(columns=["lat", "lon", "observed"])
save_json("climate_models.json", {
    "grid_points": len(grid), "rank_correlation": spearmanr(np.log(models).median(axis=1), grid.observed)[0],
    "beyond_leaf_error": int(table.beyond_leaf_error.sum()), "comparisons": 9 * len(SITES),
    "median_ratio_equator": curves["median"][0], "median_ratio_10N": curves["median"][10]})
print(table[["ratio_PI", "ratio_Eocene", "ratio_Eocene_min", "ratio_Eocene_max", "wet_PI", "wet_Eocene", "dry_PI", "dry_Eocene", "jjas_PI", "jjas_Eocene"]].round(1).to_string())
