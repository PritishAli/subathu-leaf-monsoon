"""Climate of Subathu, the uniform rerun of seven floras and the published ratios (Table 2, Section 4.3)."""
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu
from clamp import *

leaf, climate, _ = calibration()
predict, _ = fit(leaf, climate)
floras = fossil_floras(leaf.columns)
est = pd.DataFrame(predict(floras.values), index=floras.index, columns=climate.columns)
est["ratio"] = est.WET3 / est.DRY3
RESULTS.mkdir(exist_ok=True)
est.round(3).to_csv(RESULTS / "uniform_rerun.csv")

types = leaf_types(leaf.columns)
rng = np.random.default_rng(1)
boot = np.array([flora_score(types.iloc[rng.integers(0, len(types), len(types))]).values for _ in range(2000)])
b = pd.DataFrame(predict(boot), columns=climate.columns)
low, high = np.percentile(b.WET3 / b.DRY3, [2.5, 97.5])

pub = pd.read_csv(DATA / "published_ratios.csv", index_col=0)
ratio = pub.ratio   # as printed in the sources
india = ratio[pub.region == "India"]
other = ratio[pub.region != "India"]
error = (climate.values - predict(leaf.values)).std(axis=0)
save_json("fossil_floras.json", {
    "subathu": est.loc["Subathu"].to_dict(), "method_error": dict(zip(climate.columns, error)),
    "subathu_ratio_low": low, "subathu_ratio_high": high,
    "ratios_rerun": est.ratio.to_dict(), "ratios_published": ratio.to_dict(),
    "published_span": ratio.max() / ratio.min(),
    "geometric_mean_india": np.exp(np.log(india).mean()), "geometric_mean_other": np.exp(np.log(other).mean()),
    "mann_whitney_p": mannwhitneyu(india, other, method="exact").pvalue})
print(est[["MAT", "WMMT", "CMMT", "GSP", "WET3", "DRY3", "ratio"]].round(1).to_string())
