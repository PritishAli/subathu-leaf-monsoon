"""Figures 3, 4 and 5 from the tables in results/ and data/."""
import json
import numpy as np, pandas as pd
import matplotlib.patheffects as pe
from scipy.stats import gaussian_kde
from clamp import *
from style import *

halo = [pe.withStroke(linewidth=1.8, foreground="white")]
load = lambda n: json.loads((RESULTS / n).read_text(encoding="utf8"))
key = lambda **k: plt.Line2D([], [], **k)
test = load("modern_test.json")
f95 = test["factor_single"]
modern = pd.read_csv(RESULTS / "modern_sites.csv", index_col=0)
asia = modern.region.isin(MONSOON_ASIA)


def figure3():
    fig, ax = plt.subplots(1, 3, figsize=(7, 2.75), layout="constrained")
    ax[0].plot([-1, 30], [-1, 30], color=INK, lw=.7, zorder=0)
    ax[1].plot([1, 130], [1, 130], color=INK, lw=.7, zorder=0)
    x = np.array([1, 130])
    ax[1].fill_between(x, x / f95, x * f95, color="#E7EAEE", lw=0, zorder=-1)
    for m, c, mk, l, s in ((~asia, OTHER, "o", "Other regions", 13), (asia, CHINA, "^", "Monsoon Asia", 17)):
        kw = dict(s=s, c=c, marker=mk, alpha=.75, lw=.3, ec="white")
        ax[0].scatter(modern.MAT_observed[m], modern.MAT_predicted[m], label=l, **kw)
        ax[1].scatter(modern.ratio_observed[m], modern.ratio_predicted[m], **kw)
    ax[0].set(xlabel="Observed (°C)", ylabel="From leaves (°C)", xlim=(-1, 30), ylim=(-1, 30), title="Mean annual temperature",
              xticks=[0, 10, 20, 30], yticks=[0, 10, 20, 30])
    log_axis(ax[1], "xy", [1, 2, 5, 10, 20, 50, 100])
    ax[1].set(xlim=(1, 130), ylim=(1, 130), xlabel="Observed", ylabel="From leaves", title="Wet:dry rainfall ratio")
    t = pd.read_csv(RESULTS / "table1_modern_skill.csv").R2.values
    for a, r in ((ax[0], t[0]), (ax[1], t[-1])):
        a.text(.05, .95, f"R² = {r:.2f}", transform=a.transAxes, va="top")
    p, lo, hi = (np.array(test["pair_order_" + k]) for k in ("percent", "low", "high"))
    ax[2].axhline(50, color=INK, lw=.7, ls=(0, (4, 2)))
    ax[2].bar(range(5), p - 50, bottom=50, width=.62, color=["#CFE0E5", "#A5C6CF", "#76A8B6", "#458A9C", CHINA])
    ax[2].errorbar(range(5), p, [p - lo, hi - p], fmt="none", ecolor=INK, lw=.9, capsize=2)
    ax[2].set_xticks(range(5), ["1–2", "2–4", "4–8", "8–16", ">16"])
    ax[2].set(ylim=(40, 101), xlim=(-.6, 4.6), xlabel="True difference (×)", ylabel="Pairs in right order (%)", title="Telling two sites apart")
    ax[2].text(4.55, 48.5, "chance", ha="right", va="top")
    for a, l in zip(ax, "abc"):
        a.set_box_aspect(1)
        letter(a, l, -.27)
    fig.legend(loc="outside lower center", ncols=2, handletextpad=.2)
    save(fig, "fig3_modern_test.png")


def figure4():
    pub = pd.read_csv(DATA / "published_ratios.csv", index_col=0)
    ratio = pub.wet3_cm / pub.dry3_cm
    months = [f"m{i:02d}" for i in range(1, 13)]
    season = lambda p: np.sort(p, axis=1)[:, 9:].sum(1) / np.maximum(np.sort(p, axis=1)[:, :3].sum(1), 10)
    rain = pd.read_csv(DATA / "deepmip_site_monthly_rain.csv")
    rain["ratio"] = season(rain[months].values)
    now = pd.read_csv(DATA / "worldclim_site_monthly_rain.csv", index_col=0)
    now = pd.Series(season(now.values), index=now.index)
    fig = plt.figure(figsize=(7, 6))
    A = fig.add_axes([.262, .475, .725, .415])
    B, C = fig.add_axes([.085, .075, .36, .29]), fig.add_axes([.615, .075, .372, .29])
    order = ["Nangwalbibra", "Subathu", "Gurha", "Tirap", "Liuqu", "Markam", "Changchang", "Youganwo", "Huangniuling L", "Huangniuling U", "Shangcun"]
    names = {"Huangniuling L": "L. Huangniuling", "Huangniuling U": "U. Huangniuling"}
    ys = [0, 1, 2, 3, 4.7, 5.7, 6.7, 7.7, 8.7, 9.7, 10.7]
    A.axhspan(.5, 1.5, color="#FFF4D1", lw=0, zorder=-2)
    for y, s in zip(ys, order):
        new, ind = s == "Subathu", pub.region[s] == "India"
        c = SUBATHU if new else INDIA if ind else CHINA
        A.plot([ratio[s] / f95, ratio[s] * f95], [y - .17] * 2, color=GOLD if new else c, lw=2.2, alpha=.35, zorder=2)
        A.plot(ratio[s], y - .17, "*" if new else "o" if ind else "s", mfc=c, mec=INK if new else "white", mew=.7, ms=12 if new else 6.5, zorder=6)
        v = rain.ratio[(rain.site == s) & (rain.period == "Eocene")]
        if len(v):
            A.scatter(v, [y + .24] * len(v), s=16, marker="|", c=INK, lw=1, zorder=4)
            A.plot(v.median(), y + .24, "D", mfc="white", mec=INK, ms=4.5, mew=.9, zorder=5)
        A.plot(now[s], y, "x", color="#7B3F98", ms=5, mew=1.3, zorder=5)
    log_axis(A, "x", [.5, 1, 2, 5, 10, 20, 50, 100])
    A.set_yticks(ys, [f"{names.get(s, s)}  ({pub.age[s].replace(' to ', '–')})" for s in order])
    A.set(ylim=(11.4, -.75), xlim=(.4, 140), xlabel="Wet:dry rainfall ratio")
    A.tick_params(axis="y", length=0)
    A.grid(axis="x", color="#E3E6EA", lw=.5)
    A.set_axisbelow(True)
    A.legend(handles=[key(marker="o", color=INDIA, mec="white", lw=2.2, ms=6.5, label="India: leaves, 95% error"),
                      key(marker="s", color=CHINA, mec="white", lw=2.2, ms=6.5, label="Tibet and South China: leaves"),
                      key(marker="*", color=GOLD, mfc=SUBATHU, mec=INK, lw=2.2, ms=11, label="Subathu (this study)"),
                      key(marker="|", color=INK, ls="", ms=5, label="Eocene climate models"),
                      key(marker="D", mfc="white", mec=INK, ls="", ms=4.5, label="Model median"),
                      key(marker="x", color="#7B3F98", ls="", ms=5, mew=1.3, label="Observed today")],
             loc="lower center", bbox_to_anchor=(.36, 1), ncols=3, columnspacing=1.4, handletextpad=.5)
    sweep = pd.read_csv(RESULTS / "latitude_sweep.csv", index_col=0)
    B.axhspan(ratio["Subathu"] / f95, ratio["Subathu"] * f95, color="#FFF4D1", lw=0)
    B.axhline(ratio["Subathu"], color=GOLD, lw=1.2)
    for m in sweep.columns.drop("median"):
        B.plot(sweep.index, sweep[m], color=OTHER, lw=.7, alpha=.7)
    B.plot(sweep.index, sweep["median"], color=INDIA, lw=2.2)
    B.axvline(pd.read_csv(DATA / "site_positions_55Ma.csv", index_col=0).lat55_herold["Subathu"], color=INK, lw=.7, ls=(0, (4, 2)))
    log_axis(B, "y", [1, 2, 5, 10, 20, 50, 100])
    B.set(xlim=(-3, 12), ylim=(.9, 140), xlabel="Assumed Eocene latitude of Subathu (°N)", ylabel="Wet:dry rainfall ratio", xticks=[0, 4, 8, 12])
    B.text(-2.75, 20, "leaf estimate,\n95% error", ha="left", va="top", color="#7A5900")
    change = pd.read_csv(RESULTS / "model_change.csv", index_col=0)
    C.axvspan(1 / f95, f95, color="#E7EAEE", lw=0, zorder=-2)
    C.axvline(1, color=INK, lw=.7)
    rows = ["Gurha", "Nangwalbibra", "Subathu", "Markam", "Youganwo", "Changchang"]
    off = np.linspace(-.2, .2, 9)[[0, 5, 2, 7, 4, 1, 6, 3, 8]]
    for i, s in enumerate(rows):
        c = SUBATHU if s == "Subathu" else INDIA if i < 2 else CHINA
        v = np.sort(change[s])
        C.scatter(v, i + off, s=15, c=c, ec=INK if i == 2 else "white", lw=.4, alpha=.9, zorder=3)
        C.plot([np.median(v)] * 2, [i - .33, i + .33], color=INK, lw=1.8, zorder=4)
    log_axis(C, "x", [.05, .1, .2, .5, 1, 2, 5, 10, 20])
    C.set_yticks(range(6), rows)
    C.set(ylim=(5.6, -.95), xlim=(.045, 22), xlabel="Eocene ratio ÷ pre-industrial ratio")
    C.tick_params(axis="y", length=0)
    C.text(1.07, -.62, "within leaf error", ha="center", va="center", color="#5A616A", bbox=dict(fc="#E7EAEE", ec="none", pad=.8))
    for a, l, dx in ((A, "a", -.345), (B, "b", -.2), (C, "c", -.3)):
        letter(a, l, dx, 1.06)
    save(fig, "fig4_floras_models.png")


def figure5():
    leaf, climate, region = calibration()
    floras = fossil_floras(leaf.columns)
    place = fit(leaf, climate)[1]
    s = place(leaf.values)
    sd = s.std(axis=0)
    s, g = s / sd, pd.DataFrame(place(floras.values) / sd, index=floras.index)
    m = pd.read_csv(RESULTS / "modern_leaf_monsoon_score.csv", index_col=0)
    t = pd.read_csv(RESULTS / "table4_leaf_monsoon_score.csv", index_col=0)
    humid, ma = m.warm_humid.values, m.monsoon_asia.values
    fig = plt.figure(figsize=(7, 3.75))
    A, B = fig.add_axes([.07, .15, .41, .76]), fig.add_axes([.67, .15, .315, .76])
    colour = lambda n: SUBATHU if n == "Subathu" else INDIA if n in ("Gurha", "Tirap", "Kameng") else TIBET
    A.scatter(*s[~humid, :2].T, s=9, c="#D5D9DE", lw=0, zorder=1)
    u = np.linspace(-3.5, 3.5, 140)
    X, Y = np.meshgrid(u, u)
    for k, c, mk, size in ((humid & ~ma, OTHER, "o", 20), (humid & ma, CHINA, "^", 24)):
        p = s[k, :2].T
        A.scatter(*p, s=size, c=c, marker=mk, ec="white", lw=.4, zorder=3)
        d = gaussian_kde(p)
        Zd, level = d(np.vstack([X.ravel(), Y.ravel()])).reshape(X.shape), np.quantile(d(p), .15)
        A.contourf(X, Y, Zd, [level, Zd.max()], colors=[c], alpha=.13, zorder=0)
        A.contour(X, Y, Zd, [level], colors=[c], linewidths=.8, zorder=2)
    label = {"Tirap": (-2, 2.35, "right"), "Kameng": (-2, 1.95, "right"), "Gurha": (-2, 1.55, "right"), "Liuqu": (-2, 1.15, "right"),
             "Subathu": (-1.75, .6, "right"), "Qiabulin": (.05, 1, "left"), "Namling": (1.35, .2, "left")}
    for n, (x, y, ha) in label.items():
        new = n == "Subathu"
        A.plot(g[0][n], g[1][n], "*" if new else "D", mfc=colour(n), mec=INK if new else "white", mew=.8, ms=14 if new else 6.5, zorder=8)
        A.text(x, y, n, ha=ha, va="center", fontweight="bold" if new else "normal", path_effects=halo, zorder=9)
        if ha == "right":
            A.plot([x + .06, g[0][n]], [y, g[1][n]], color=INK, lw=.6, zorder=7)
    x0, y0 = 1, -2.15
    for v, l, ha, va, dx, dy in (("MAT", "temperature", "center", "top", .15, -.12), ("WET3", "wet-season rain", "center", "bottom", 0, .03),
                                 ("DRY3", "dry-season rain", "left", "center", .05, .02)):
        x, y = (np.corrcoef(climate[v], s[:, k])[0, 1] for k in (0, 1))
        A.annotate("", xy=(x0 + x, y0 + y), xytext=(x0, y0), arrowprops=dict(arrowstyle="-|>", color=INK, lw=.9, mutation_scale=7, shrinkA=0, shrinkB=0), zorder=6)
        A.text(x0 + 1.1 * x + dx, y0 + 1.1 * y + dy, l, fontsize=7, ha=ha, va=va, path_effects=halo, zorder=7)
    A.set(xlabel="Leaf form axis 1", ylabel="Leaf form axis 2", xlim=(-2.95, 2.6), ylim=(-2.9, 2.9), xticks=[-2, -1, 0, 1, 2], title="Leaf form of modern and fossil sites")
    B.axvspan(.5, 1.45, color="#E3EFF2", lw=0, zorder=-2)
    B.axvline(.5, color=INK, lw=.7, ls=(0, (4, 2)), zorder=0)
    ticks = [(0, "Other humid sites"), (1, "Humid monsoon Asia")]
    for i, (k, c, mk) in enumerate(((humid & ~ma, OTHER, "o"), (humid & ma, CHINA, "^"))):
        v = m.score_all[k].values
        B.scatter(v, i + np.random.default_rng(3).permutation(np.linspace(-.25, .25, len(v))), s=16, c=c, marker=mk, ec="white", lw=.35, zorder=3)
    full = {"Subathu": "Subathu (late\nPaleocene–early Eocene)", "Gurha": "Gurha (early Eocene)", "Tirap": "Tirap (late Oligocene)", "Kameng": "Kameng (~13 Ma)",
            "Liuqu": "Liuqu (~56 Ma)", "Qiabulin": "Qiabulin (21–19 Ma)", "Namling": "Namling (~15 Ma)"}
    for j, (n, l) in enumerate(full.items()):
        y, new = 2.4 + .85 * j, n == "Subathu"
        c = GOLD if new else colour(n)
        if new:
            B.axhspan(y - .4, y + .4, color="#FFF4D1", lw=0, zorder=-1)
        B.plot([t.no_tip_shape[n], t["all"][n]], [y, y], color=c, lw=1.6, alpha=.45, zorder=2)
        B.plot(t.no_tip_shape[n], y, "D", mfc="white", mec=c, mew=1.1, ms=5, zorder=4)
        B.plot(t["all"][n], y, "*" if new else "D", mfc=colour(n), mec=INK if new else "white", mew=.7, ms=12 if new else 6, zorder=5)
        ticks.append((y, l))
    B.set_yticks(*zip(*ticks))
    B.set(ylim=(8.1, -.55), xlim=(-.35, 1.35), xlabel="Leaf monsoon score", xticks=[0, .5, 1], title="How monsoon-like is each flora?")
    B.tick_params(axis="y", length=0)
    fig.legend(handles=[key(marker="^", color=CHINA, mec="white", ls="", ms=6, label="Humid monsoon Asia"),
                        key(marker="o", color=OTHER, mec="white", ls="", ms=5.5, label="Other humid sites"),
                        key(marker="o", color="#D5D9DE", ls="", ms=4, label="Cooler or drier sites"),
                        key(marker="D", mfc="white", mec=INK, ls="", ms=5, label="No tip or shape traits")],
               loc="lower center", bbox_to_anchor=(.52, -.045), ncols=4, columnspacing=1.4, handletextpad=.3)
    letter(A, "a", -.13, 1.03)
    letter(B, "b", -.6, 1.03)
    save(fig, "fig5_leaf_form.png")


figure3()
figure4()
figure5()
