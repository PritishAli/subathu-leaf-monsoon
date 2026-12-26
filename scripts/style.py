"""Look of the figures."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter, NullLocator
from clamp import FIGURES

INDIA, CHINA, SUBATHU, OTHER, INK, TIBET = "#C8452D", "#14708A", "#F4B400", "#8A8F98", "#1B1F24", "#3B4A9C"
GOLD = "#B98500"
have = {f.name for f in font_manager.fontManager.ttflist}
plt.rcParams.update({
    "font.family": next((f for f in ("Inter", "Arial", "Liberation Sans", "DejaVu Sans") if f in have), "sans-serif"),
    "font.size": 8, "axes.titlesize": 9, "axes.labelsize": 9, "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 8,
    "axes.titlelocation": "left", "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
    "axes.linewidth": .6, "xtick.major.width": .6, "ytick.major.width": .6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "axes.edgecolor": "#22262B", "text.color": INK, "axes.labelcolor": INK, "lines.solid_capstyle": "round"})


def log_axis(ax, which, ticks):
    for w in which:
        getattr(ax, f"set_{w}scale")("log")
        a = getattr(ax, w + "axis")
        a.set_major_locator(FixedLocator(ticks))
        a.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
        a.set_minor_formatter(NullFormatter())
        a.set_minor_locator(NullLocator())


def letter(ax, text, dx, dy=1.04):
    ax.text(dx, dy, text, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")


def save(fig, name):
    FIGURES.mkdir(exist_ok=True)
    fig.savefig(FIGURES / name, dpi=400, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("saved", name)
