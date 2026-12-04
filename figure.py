"""Plot both decisions for the same fixed tolerance, using the released counts."""

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter


ROOT = Path(__file__).resolve().parent


def main():
    with (ROOT / "results/audit.csv").open() as f:
        rows = list(csv.DictReader(f))
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.4), sharey=True)
    cases = [("matched", "equivalent", "A   Confirm a preserved contrast"),
             ("erased", "outside", "B   Detect an erased contrast")]
    for ax, (scenario, decision, title) in zip(axes, cases):
        for allocation, label, color, marker in [
                ("balanced", "Equal groups", "#00645d", "o"),
                ("observed_mix", "Original group mix", "#b55c27", "s")]:
            selected = [r for r in rows if float(r["tolerance"]) == .1
                        and r["allocation"] == allocation and r["scenario"] == scenario]
            totals = [int(r["total"]) for r in selected]
            rates = [int(r[decision]) / int(r["replicates"]) for r in selected]
            ax.plot(totals, rates, marker=marker, markersize=4, color=color, label=label)
        ax.set_xscale("log", base=2)
        ax.set_xticks([100, 400, 1400, 5600], labels=["100", "400", "1,400", "5,600"])
        ax.set_ylim(-.025, 1.045)
        ax.axhline(.8, linewidth=.75, linestyle=":", color="#53616b")
        ax.set_title(title, loc="left", fontsize=11, fontweight="bold")
        ax.grid(axis="y", alpha=.22)
        ax.set_xlabel("Real participants per audit (total)")
        ax.spines[["right","top"]].set_visible(False)
    axes[0].yaxis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))
    axes[0].set_ylabel("Share of 4,000 audits")
    axes[0].legend(loc="upper left", frameon=False, fontsize=8)
    fig.tight_layout(pad=1.1)
    fig.savefig(ROOT / "results/validation.png", dpi=200, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
