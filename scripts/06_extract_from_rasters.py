"""Optional: rebuild the rainfall CSV files in data/ from the original grids."""
import numpy as np, pandas as pd
from clamp import DATA
from rasters import *

M = [f"m{i:02d}" for i in range(1, 13)]
MD, WC, S = models(), worldclim(), sites()
S.round(3).to_csv(DATA / "site_positions_55Ma.csv")
rows = [(s, m, k, *model_box(MD[m, k], *((S.latitude[s], S.longitude[s]) if k == "PI" else eocene_position(S.loc[s], m))))
        for s in ("Nangwalbibra", "Subathu", "Gurha", "Changchang", "Youganwo", "Markam") for m in RUN for k in ("PI", "Eocene")]
pd.DataFrame(rows, columns=["site", "model", "period"] + M).round(4).to_csv(DATA / "deepmip_site_monthly_rain.csv", index=False)
rows = [(s, *worldclim_box(WC, S.latitude[s], S.longitude[s])) for s in S.index]
pd.DataFrame(rows, columns=["site"] + M).round(3).to_csv(DATA / "worldclim_site_monthly_rain.csv", index=False)
rows = []
for m in RUN:
    la, lo = eocene_position(S.loc["Subathu"], m)
    rows += [(m, la + d, *model_box(MD[m, "Eocene"], la + d, lo)) for d in range(-8, 13)]
pd.DataFrame(rows, columns=["model", "latitude"] + M).round(4).to_csv(DATA / "deepmip_subathu_latitude_sweep.csv", index=False)


def ratio(p):
    s = np.sort(p)
    return s[9:].sum() / max(s[:3].sum(), 10)


rows = []
for la in np.arange(-8, 38, 2.):
    for lo in np.arange(68, 122, 2.):
        b = worldclim_box(WC, la, lo, .5)
        if np.isfinite(b).all():
            rows.append((la, lo, ratio(b), *(ratio(MD[m, "PI"][:, int(la + 90), int(lo + 180)]) for m in RUN)))
pd.DataFrame(rows, columns=["lat", "lon", "observed", *RUN]).round(4).to_csv(DATA / "asia_grid_ratio.csv", index=False)
print("wrote the rainfall tables in data/")
