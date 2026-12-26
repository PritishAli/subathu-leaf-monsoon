"""How well does CLAMP recover climate at 177 modern sites? (Table 1, Fig. 3)"""
import numpy as np, pandas as pd
from clamp import *

leaf, climate, region = calibration()
site = np.arange(len(leaf))
one_out, region_out = held_out(leaf, climate, site), held_out(leaf, climate, region)
obs, pred = log_ratio(climate), log_ratio(one_out)

table = pd.DataFrame(
    [(n, rmse(climate[v], one_out[v]), r2(climate[v], one_out[v])) for n, v in
     [("Mean annual temperature (C)", "MAT"), ("Growing-season rain (cm)", "GSP"),
      ("Three wettest months (cm)", "WET3"), ("Three driest months (cm)", "DRY3")]]
    + [("Wet:dry ratio (factor)", np.exp(rmse(obs, pred)), r2(obs, pred))],
    columns=["measure", "typical_error", "R2"])
RESULTS.mkdir(exist_ok=True)
table.round(3).to_csv(RESULTS / "table1_modern_skill.csv", index=False)

# error of one estimate and of a difference between two
f_single = np.exp(1.96 * rmse(obs, pred))
f_pair = np.exp(1.96 * np.sqrt(2) * rmse(obs, pred))

# order of pairs of sites, by their true difference
bins = np.array([1, 2, 4, 8, 16, np.inf])


def order(u, v):
    dt, dp = obs[u] - obs[v], pred[u] - pred[v]
    size = np.exp(np.abs(dt))
    return [100 * (np.sign(dt) == np.sign(dp))[(size >= a) & (size < b)].mean() for a, b in zip(bins, bins[1:])]


A, B = np.triu_indices(len(obs), 1)
share = np.array(order(A, B))
rng = np.random.default_rng(2)
boot = []
for _ in range(500):
    s = rng.integers(0, len(obs), len(obs))
    k = s[A] != s[B]
    boot.append(order(s[A][k], s[B][k]))
low, high = np.percentile(boot, [2.5, 97.5], axis=0)

# simpler methods
Z = standardise(leaf, leaf)
humid = (climate.GSP > 100).values
reg = region.values


def cross(method, mask, groups):
    out = np.full(len(obs), np.nan)
    for g in pd.unique(groups[mask]):
        te = mask & (groups == g)
        tr = mask & ~te
        out[te] = method(tr, te)
    return r2(obs[mask], out[mask])


near = lambda tr, te: nearest_mean(Z[tr], obs[tr], Z[te])
rid = lambda tr, te: ridge(Z[tr], obs[tr], Z[te])
clamp_ = lambda tr, te: log_ratio(pd.DataFrame(fit(leaf[tr], climate[tr])[0](leaf.values[te]), columns=climate.columns))
everywhere = np.ones(len(obs), bool)
strong = np.exp(obs) > 5
save_json("modern_test.json", {
    "rmse_ln_ratio": rmse(obs, pred), "factor_single": f_single, "factor_pair": f_pair,
    "predicted_min": np.exp(pred).min(), "predicted_max": np.exp(pred).max(), "observed_max": np.exp(obs).max(),
    "pair_order_percent": share, "pair_order_low": low, "pair_order_high": high,
    "correct_side_of_5_percent": 100 * np.mean((np.exp(pred) > 5) == strong),
    "commoner_class_percent": 100 * max(strong.mean(), 1 - strong.mean()),
    "R2_ten_nearest": cross(near, everywhere, site), "R2_ten_nearest_region_out": cross(near, everywhere, reg),
    "R2_humid_region_out_clamp": cross(clamp_, humid, reg),
    "R2_humid_region_out_ridge": cross(rid, humid, reg)})
pd.DataFrame({"region": region, "MAT_observed": climate.MAT, "MAT_predicted": one_out.MAT,
              "ratio_observed": np.exp(obs), "ratio_predicted": np.exp(pred)}).round(3).to_csv(RESULTS / "modern_sites.csv")
print(table.round(2).to_string(index=False))
print(f"95% range of one estimate: {f_single:.1f}-fold; to separate two: {f_pair:.1f}-fold")
