"""Optional: Figure 1. Needs the grids from 00_download_rasters.py."""
import json
import netCDF4
import numpy as np, pandas as pd
import matplotlib as mpl
import matplotlib.patheffects as pe
import tifffile
from matplotlib.collections import LineCollection
from matplotlib.colors import LightSource, LinearSegmentedColormap, LogNorm
from scipy.ndimage import zoom
from clamp import RAW
from rasters import *
from style import *

halo = [pe.withStroke(linewidth=1.8, foreground="white")]
MD, WC, S = models(), worldclim(), sites()


def ratio(p):
    s = np.sort(p, axis=0)
    return s[9:].sum(axis=0) / np.maximum(s[:3].sum(axis=0), 10)


def lines(name):
    out = []
    for f in json.loads((RAW / f"naturalearth/{name}.geojson").read_text(encoding="utf8"))["features"]:
        g = f["geometry"]
        if g:
            out += [np.array(c)[:, :2] for c in ([g["coordinates"]] if g["type"] == "LineString" else g["coordinates"])]
    return out


coast, rivers = lines("ne_50m_coastline"), lines("ne_50m_rivers_lake_centerlines")
elev = tifffile.imread(next(RAW.glob("worldclim/**/wc2.1_5m_elev.tif"))).astype("f4")
elev[elev < -1e4] = np.nan
with netCDF4.Dataset(deepmip_folder() / "herold_etal_eocene_topo_1x1.nc") as d:
    topo = np.roll(np.ma.filled(d["topo"][:], np.nan).astype("f4"), 180, axis=1)
eocene = np.exp(np.median([np.log(ratio(MD[m, "Eocene"])) for m in RUN if m != "NorESM1-F"], axis=0))
today = np.where(np.isnan(WC[0]), np.nan, ratio(WC))
relief = LinearSegmentedColormap.from_list("relief", [(0, "#DDE5D0"), (.06, "#EDE9CF"), (.2, "#DDC89B"), (.45, "#B98F62"), (.7, "#8F6B53"), (.88, "#CFC6C0"), (1, "#FFFFFF")])
wet = LinearSegmentedColormap.from_list("wet", ["#FBF6E6", "#F3DDA8", "#9FCFB4", "#3E9DAE", "#24618F", "#1C2B5E", "#120F2E"])
norm = LogNorm(1.5, 60)


def frame(ax, x, y):
    ax.set(xlim=x, ylim=y)
    ax.set_aspect(1 / np.cos(np.deg2rad(abs(np.mean(y)))))
    ax.set_xticks(np.arange(np.ceil(x[0] / 20) * 20, x[1] + .1, 20))
    ax.set_yticks(np.arange(np.ceil(y[0] / 10) * 10, y[1] + .1, 10))
    ax.xaxis.set_major_formatter(lambda v, _: f"{v:g}°E")
    ax.yaxis.set_major_formatter(lambda v, _: "0°" if v == 0 else f"{abs(v):g}°" + ("N" if v > 0 else "S"))
    ax.spines[:].set_visible(True)


def mark(ax, x, y, n):
    new, ind = n == "Subathu", n in ("Nangwalbibra", "Gurha", "Tirap")
    ax.plot(x, y, "*" if new else "o" if ind else "s", mfc=SUBATHU if new else INDIA if ind else CHINA, mec=INK if new else "white", mew=.8, ms=13 if new else 6, zorder=9)


def name(ax, x, y, n, dx, dy, ha):
    ax.text(x + dx, y + dy, {"Youganwo": "Maoming"}.get(n, n), ha=ha, va="center", fontweight="bold" if n == "Subathu" else "normal", path_effects=halo, zorder=10)


fig = plt.figure(figsize=(7.05, 6.6))
A, B = fig.add_axes([.06, .615, .41, .345]), fig.add_axes([.555, .615, .41, .345])
C = fig.add_axes([.06, .06, .52, .42])
D1, D2 = fig.add_axes([.70, .285, .265, .145]), fig.add_axes([.70, .06, .265, .145])
x, y = (66, 120), (3, 42)
cut = lambda a, k: a[int((90 - y[1]) * k):int((90 - y[0]) * k), int((x[0] + 180) * k):int((x[1] + 180) * k)]
e = cut(elev, 12)
shade = LightSource(315, 40).shade(np.nan_to_num(e), relief, vert_exag=.012, blend_mode="soft", norm=mpl.colors.PowerNorm(.75, 0, 6000))
shade[np.isnan(e)] = mpl.colors.to_rgba("#DCE8F0")
A.imshow(shade, extent=[*x, *y], interpolation="bilinear")
A.add_collection(LineCollection(rivers, colors="#5E93B5", lw=.35, alpha=.8))
B.set_facecolor("#EEF1F4")
im = B.imshow(cut(today, 6), extent=[*x, *y], cmap=wet, norm=norm, interpolation="nearest")
for ax in (A, B):
    ax.add_collection(LineCollection(coast, colors="#4B5560", lw=.45))
    frame(ax, x, y)
    for n in ("Nangwalbibra", "Gurha", "Liuqu", "Changchang", "Youganwo", "Markam", "Tirap", "Subathu"):
        mark(ax, S.longitude[n], S.latitude[n], n)
for n, p in {"Subathu": (-1.5, 1.9, "right"), "Gurha": (0, -2.9, "center"), "Nangwalbibra": (-1.2, -3, "center"), "Tirap": (2, -2.6, "left"), "Liuqu": (-.6, 2.3, "center"),
             "Markam": (1.4, 2.2, "left"), "Youganwo": (0, 2.3, "center"), "Changchang": (-1.6, -2.8, "center")}.items():
    name(A, S.longitude[n], S.latitude[n], n, *p)
A.text(88.5, 35, "Tibetan Plateau", ha="center", style="italic", path_effects=halo)

up = lambda a: zoom(a, 8, order=1, mode="nearest", grid_mode=True)
T, world = up(topo), [-180, 180, -90, 90]
C.imshow(np.exp(up(np.log(eocene))), extent=world, origin="lower", cmap=wet, norm=norm, interpolation="bilinear")
sea = np.zeros(T.shape + (4,))
sea[T <= 0] = mpl.colors.to_rgba("#EEF1F4", .8)
C.imshow(sea, extent=world, origin="lower", interpolation="nearest")
C.contour(np.linspace(-180, 180, T.shape[1], endpoint=False) + 180 / T.shape[1], np.linspace(-90, 90, T.shape[0], endpoint=False) + 90 / T.shape[0], T, [0], colors="#4B5560", linewidths=.6)
frame(C, (48, 122), (-14, 42))
C.axhline(0, color="#4B5560", lw=.5, ls=":")
for n, p in {"Subathu": (0, 3.4, "center"), "Gurha": (-2, -2.4, "right"), "Nangwalbibra": (2, -2.3, "left"), "Changchang": (0, -3, "center"), "Youganwo": (0, 2.7, "center"), "Markam": (-1.6, 2.2, "right")}.items():
    mark(C, S.lon55_herold[n], S.lat55_herold[n], n)
    name(C, S.lon55_herold[n], S.lat55_herold[n], n, *p)
cb = fig.colorbar(im, cax=fig.add_axes([.62, .553, .28, .012]), orientation="horizontal", extend="both")
cb.set_ticks([2, 5, 10, 20, 50], labels=["2", "5", "10", "20", "50"])
cb.ax.minorticks_off()
cb.outline.set_linewidth(.5)
cb.ax.set_xlabel("Wet:dry rainfall ratio, b and c", labelpad=2, fontsize=8)
for ax, n, c, title in ((D1, "Subathu", INDIA, "Subathu"), (D2, "Changchang", CHINA, "Changchang, Hainan")):
    E = np.array([model_box(MD[m, "Eocene"], *eocene_position(S.loc[n], m)) for m in RUN])
    E = 100 * E / E.sum(axis=1, keepdims=True)
    o = worldclim_box(WC, S.latitude[n], S.longitude[n])
    ax.fill_between(range(12), *np.percentile(E, [25, 75], axis=0), color=c, alpha=.22, lw=0)
    ax.plot(E.mean(axis=0), color=c, lw=2)
    ax.plot(100 * o / o.sum(), color=INK, lw=1.2, ls=(0, (4, 2)))
    ax.set(xlim=(-.2, 11.2), ylim=(0, 33), yticks=[0, 10, 20, 30])
    ax.set_xticks(range(12), list("JFMAMJJASOND"))
    ax.set_title(title, fontsize=8, pad=3)
D1.set_xticklabels([])
D1.text(5.55, 26, "today", ha="right")
D1.text(11.2, 20, "Eocene", color=INDIA, ha="right")
D2.set_xlabel("Month")
fig.text(.648, .245, "Share of annual rain (%)", rotation=90, ha="center", va="center", fontsize=9)
for ax, l, dx, t in ((A, "a", -.13, "Fossil sites today"), (B, "b", -.13, "Rainfall seasonality today"), (C, "c", -.1, "Modelled seasonality, early Eocene"), (D1, "d", -.22, None)):
    letter(ax, l, dx, 1.03)
    if t:
        ax.set_title(t)
save(fig, "fig1_setting.png")
