"""MCMC traces of both runs, one figure per program (MrBayes, BEAST).

Rows: mito, rDNA. Columns: log likelihood, log posterior, tree length, and the
topological agreement of the two runs (ASDSF). Grey band = burn-in. The number
at the top right is the smaller ESS of the two runs (convergence.tsv).

usage: python scripts/fig_traces.py
output: figures/mrbayes_traces.png, figures/beast_traces.png
"""
import pandas as pd

from style import GREY, LIGHT, MARKER_COLOUR, MARKER_NAME, RUN1, RUN2, plt, save

TRACES = pd.read_csv("results/mcmc/traces.tsv", sep="\t")
ASDSF = pd.read_csv("results/mcmc/asdsf.tsv", sep="\t")
CONVERGENCE = pd.read_csv("results/mcmc/convergence.tsv", sep="\t")
BURNIN = {"MrBayes": 0.25, "BEAST": 0.10}
PANELS = {"log_likelihood": "log likelihood", "log_posterior": "log posterior",
          "tree_length": "tree length"}


def trace_panel(ax, runs, column, burnin_end, ess):
    for (run, d), colour in zip(runs, (RUN1, RUN2)):
        ax.plot(d.step / 1e6, d[column], color=colour, lw=0.7, alpha=0.85, label=f"run {run}")
    # y range of the sampled part only, so the climb during burn-in does not flatten the trace
    kept = pd.concat([d.loc[d.step > burnin_end, column] for _, d in runs])
    pad = 0.15 * (kept.max() - kept.min())
    ax.set_ylim(kept.min() - pad, kept.max() + pad)
    ax.ticklabel_format(axis="y", useOffset=False, style="plain")
    ax.set_title(PANELS[column])
    ax.text(1, 1.02, f"ESS {ess:.0f}", transform=ax.transAxes, ha="right", va="bottom", color=GREY)


def asdsf_panel(ax, d):
    ax.plot(d.step / 1e6, d.asdsf, color="black", lw=1.4)
    ax.axhline(0.01, color=GREY, lw=1, ls="--")
    ax.set_yscale("log")
    ticks = [0.001, 0.003, 0.01, 0.03, 0.1]
    ax.set_yticks(ticks, [str(t) for t in ticks])
    ax.minorticks_off()
    ax.set_title("topology")
    ax.text(1, 1.02, f"ASDSF {d.asdsf.iloc[-1]:.3f}", transform=ax.transAxes, ha="right",
            va="bottom", color=GREY)


def figure(program, out):
    fig, axes = plt.subplots(2, 4, figsize=(20, 8.5))
    for row, marker in zip(axes, ["mito", "rdna"]):
        t = TRACES[(TRACES.program == program) & (TRACES.marker == marker)]
        runs = list(t.groupby("run"))
        burnin_end = BURNIN[program] * t.step.max()
        conv = CONVERGENCE[(CONVERGENCE.program == program) & (CONVERGENCE.marker == marker)]
        for ax, column in zip(row, PANELS):
            ess = conv.loc[conv.parameter == column, ["ess_run1", "ess_run2"]].min(axis=1).item()
            trace_panel(ax, runs, column, burnin_end, ess)
        asdsf_panel(row[3], ASDSF[(ASDSF.program == program) & (ASDSF.marker == marker)])
        for ax in row:
            ax.axvspan(0, burnin_end / 1e6, color=LIGHT, alpha=0.7, lw=0, zorder=0)
            ax.set_xlabel("generation (millions)" if program == "MrBayes" else "MCMC step (millions)")
        row[0].set_ylabel(MARKER_NAME[marker], color=MARKER_COLOUR[marker], fontsize=18,
                          fontweight="bold", labelpad=12)
    axes[0, 0].legend(loc="lower right")
    fig.tight_layout(h_pad=2.5, w_pad=2)
    save(fig, out)


figure("MrBayes", "figures/mrbayes_traces.png")
figure("BEAST", "figures/beast_traces.png")
