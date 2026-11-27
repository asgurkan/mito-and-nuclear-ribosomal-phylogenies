"""Shared look of the Python figures: amber = mito, teal = rDNA, purple / green = run 1 / 2."""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

MITO, RDNA = "#C77700", "#1F7A8C"
RUN1, RUN2 = "#7B3294", "#4DAC26"
INK, GREY, LIGHT = "#1B2430", "#5f6b7a", "#e4e6ea"
MARKER_COLOUR = {"mito": MITO, "rdna": RDNA}
MARKER_NAME = {"mito": "mito", "rdna": "rDNA"}

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 12,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": GREY, "axes.labelcolor": GREY, "xtick.color": GREY, "ytick.color": GREY,
    "axes.grid": True, "grid.color": LIGHT, "axes.axisbelow": True,
    "axes.titlelocation": "left", "axes.titleweight": "bold", "axes.titlecolor": INK,
    "legend.frameon": False, "figure.facecolor": "white",
})


def save(fig, path):
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print("saved", path)
