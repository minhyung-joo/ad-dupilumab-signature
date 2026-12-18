"""Run the baseline benchmark and count eligible follow-up pairs from labels."""
from pathlib import Path
import os
import numpy as np
import pandas as pd

from fetch import fetch
from study import GENES, component_ranks, differences, expression, metadata, paired_samples

OUT = Path(__file__).parent / "results"


def plot(delta):
    os.environ.setdefault("MPLCONFIGDIR", str(OUT.parent / ".cache"))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import StrMethodFormatter

    fig, ax = plt.subplots(figsize=(10, 5.2))
    fig.subplots_adjust(left=.15, right=.95, top=.75, bottom=.24)
    navy, teal, rust = "#152f46", "#08786f", "#ac4a26"
    values = delta.sort_values().to_numpy() * 100
    colors = np.where(values > 0, teal, rust)
    ax.bar(np.arange(len(values)), values, width=.78, color=colors)
    ax.axhline(0, color=navy, lw=.9)
    ax.set_xlim(-1, len(values))
    ax.set_yticks([-8, -4, 0, 4, 8])
    ax.yaxis.set_major_formatter(StrMethodFormatter("{x:g}"))
    ax.set_ylim(-8.25, 8.25)
    ax.set_xticks([])
    ax.set_ylabel("Percentile points", color=navy, labelpad=12)
    ax.tick_params(colors=navy, length=0, pad=6)
    ax.spines[:].set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#dce5eb", lw=.8)
    fig.text(.06, .89, f"Lesions scored higher in {(values > 0).sum()} of {len(values)} participants",
             fontsize=21, weight="bold", color=navy)
    fig.text(.06, .81, "Each bar compares two biopsies from one person before treatment, ordered by difference.",
             fontsize=12, color=navy)
    fig.text(.15, .15, "Lower in lesion", color=rust, weight="bold", fontsize=11)
    fig.text(.95, .15, "Higher in lesion", color=teal, weight="bold", ha="right", fontsize=11)
    fig.text(.06, .045, f"GSE130588   /   Four-gene score   /   Median paired difference {np.median(values):+.2f} percentile points",
             color=navy, fontsize=10)
    fig.savefig(OUT / "baseline.png", dpi=160)
    plt.close(fig)


def main():
    fetch()
    OUT.mkdir(exist_ok=True)
    meta = metadata()
    base = paired_samples(meta, ("Week0", "NL"), ("Week0", "LS"))
    follow = paired_samples(meta, ("Week0", "LS"), ("Week4", "LS"))
    arm_counts = pd.DataFrame({
        "baseline_lesion": meta.query("week == 'Week0' and skin == 'LS'").groupby("arm").size(),
        "baseline_skin_pairs": base.groupby(level="arm").size(),
        "lesion_week0_week4_pairs": follow.groupby(level="arm").size(),
    })
    print(arm_counts.to_string())
    arm_counts.to_csv(OUT / "eligibility.csv")

    # Only the 84 baseline biopsies enter the expression calculation.
    genes = expression(base.to_numpy().ravel())
    ranks = component_ranks(genes)
    scores = {"four_gene": ranks.mean(axis=1),
              "without_SLC7A11": ranks.drop(columns="SLC7A11").mean(axis=1),
              **{symbol: ranks[symbol] for symbol in GENES}}
    rows = []
    for name, score in scores.items():
        delta = differences(base, score)
        if name == "four_gene":
            plot(delta)
        # A bootstrap unit is a participant with both biopsies.
        draws = np.random.default_rng(2026).choice(delta.to_numpy(), size=(10000, len(delta)))
        low, high = np.quantile(np.median(draws, axis=1), [.025, .975])
        rows.append([name, len(genes), len(delta), (delta > 0).sum(), delta.median(), low, high])
    report = pd.DataFrame(rows, columns=["score", "genes_ranked", "pairs", "positive",
                                         "median_delta", "lower_95", "upper_95"])
    report.to_csv(OUT / "baseline.csv", index=False, float_format="%.7f")
    print(report.to_string(index=False))


if __name__ == "__main__":
    main()
