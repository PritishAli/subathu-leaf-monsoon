"""Readers for the DeepMIP, WorldClim and plate rotation grids in raw/."""
import re
import netCDF4
import numpy as np
import pandas as pd
import tifffile
from clamp import DATA, RAW

DAYS = np.array([31, 28.25, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31])[:, None, None]
# Eocene run closest to three times pre-industrial CO2
RUN = {"CESM1.2-CAM5": "x3", "COSMOS": "x3", "GFDL-CM2.1": "x3", "HadCM3B": "x3", "HadCM3BL": "x3",
       "IPSLCM5A2": "x3", "MIROC4m": "x3", "NorESM1-F": "x4", "INM-CM4-8": "x6"}
LAT = np.arange(-89.5, 90)


def deepmip_folder():
    hits = sorted(RAW.glob("deepmip/**/LatLon_PD_55Ma_Herold2014.nc"))
    if not hits:
        raise SystemExit("run scripts/00_download_rasters.py first")
    return hits[0].parent


def models():
    """Monthly rain (mm) on a 1 degree grid, south to north and 180W to 180E, for the runs used."""
    out = {}
    for f in sorted(deepmip_folder().glob("data_for_DeepMIP_app/*/*/*/v1.0/climatology/pr_*.nc")):
        m, e = re.match(r"pr_(.+)_deepmip-eocene-p1-(\w+\.?\d*)_v1", f.name).groups()
        m = m.split("-M2")[0].split("-landveg")[0]
        if m not in RUN or e not in ("PI", RUN[m]):
            continue
        with netCDF4.Dataset(f) as d:
            p = np.ma.filled(d["pr"][:], np.nan).astype("f4") * 86400 * DAYS
            lat, lon = np.array(d["lat"][:]), np.array(d["lon"][:])
        if lat[0] > lat[-1]:
            p = p[:, ::-1]
        if lon.min() >= 0:
            p = np.roll(p, 180, axis=2)
        out[m, "PI" if e == "PI" else "Eocene"] = p
    if len(out) != 18:
        raise SystemExit(f"expected 18 model runs, found {len(out)}")
    return out


def worldclim():
    files = [next(RAW.glob(f"worldclim/**/wc2.1_10m_prec_{m:02d}.tif")) for m in range(1, 13)]
    p = np.stack([tifffile.imread(f).astype("f4") for f in files])
    p[p < -1000] = np.nan
    return p


def model_box(p, lat, lon, half=2):
    """Area-weighted mean of the 5 x 5 one-degree cells around a point."""
    i, j = int(np.floor(lat + 90)), int(np.floor(lon + 180))
    w = np.cos(np.deg2rad(LAT[i - half:i + half + 1]))[:, None]
    return np.nansum(p[:, i - half:i + half + 1, j - half:j + half + 1] * w, axis=(1, 2)) / (w.sum() * (2 * half + 1))


def worldclim_box(p, lat, lon, half=2.5):
    i0, i1 = int((90 - lat - half) * 6), int((90 - lat + half) * 6)
    j0, j1 = int((lon + 180 - half) * 6), int((lon + 180 + half) * 6)
    return np.nanmean(p[:, i0:i1, j0:j1], axis=(1, 2))


def rotate(name, lat, lon):
    """Position at about 55 Ma of a present-day point, from the nearest valid cell of a rotation file."""
    with netCDF4.Dataset(deepmip_folder() / f"LatLon_PD_55Ma_{name}.nc") as d:
        LA, LO = (np.ma.filled(d[v][:], np.nan) for v in ("LAT", "LON"))
        gla, glo = np.array(d["latitude"][:]), np.array(d["longitude"][:])
    q = (gla[:, None] - lat) ** 2 + ((glo[None] - lon) * np.cos(np.deg2rad(lat))) ** 2
    q = np.where(np.isfinite(LA) & np.isfinite(LO) & (np.abs(LA) <= 90) & (np.abs(LO) <= 360), q, 1e9)
    i, j = np.unravel_index(q.argmin(), q.shape)
    return float(LA[i, j]), float(LO[i, j])


def sites():
    s = pd.read_csv(DATA / "fossil_sites.csv", index_col=0)
    for n, tag in (("Herold2014", "herold"), ("Baatsen2016", "baatsen")):
        s[[f"lat55_{tag}", f"lon55_{tag}"]] = [rotate(n, a, b) for a, b in zip(s.latitude, s.longitude)]
    return s


def eocene_position(site, model):
    tag = "baatsen" if model == "NorESM1-F" else "herold"
    return site[f"lat55_{tag}"], site[f"lon55_{tag}"]
