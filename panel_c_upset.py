"""Plot exact GPCR RNA combinations in glia from the human DLPFC lifespan atlas."""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

GENES = ["GPRC5B", "GPR17", "GPR37L1"]
GROUPS = [("Astro", "Astrocytes"), ("OPC", "OPCs"), ("Oligo", "Oligodendrocytes")]
COMBINATIONS = [1, 2, 4, 3, 5, 6, 7]
COLORS = {5: "#007a79", 7: "#a04332"}


def summarize(path):
    with np.load(path) as atlas:
        assert list(atlas["genes"][:3]) == GENES
        # Encode the three detected/not-detected states as one exact combination (0–7).
        bits = (atlas["data"][:, :3] > 0) @ np.array([1, 2, 4])
        nuclei = pd.DataFrame({"donor": atlas["donor"], "group": atlas["cls"], "bits": bits})
    results = []
    for code, name in GROUPS:
        counts = pd.crosstab(nuclei.loc[nuclei.group.eq(code), "donor"],
                             nuclei.loc[nuclei.group.eq(code), "bits"]).reindex(columns=range(8), fill_value=0)
        # Keep donors with at least 20 nuclei of this type, including combination 0.
        counts = counts.loc[counts.sum(axis=1).ge(20)]
        denominators = counts.sum(axis=1)
        rates = counts.div(denominators, axis=0).mul(100)
        assert np.allclose(rates.sum(axis=1), 100)
        results.append((name, len(counts), int(denominators.sum()), rates.median()))
    return results


def plot(results, output):
    fig, axes = plt.subplots(2, 3, figsize=(13.8, 5.6),
                             gridspec_kw={"height_ratios": [4.0, 1.08]}, sharex="col")
    fig.subplots_adjust(left=0.10, right=0.98, top=0.78, bottom=0.17, wspace=0.15, hspace=0.08)
    fig.text(0.055, 0.93, "Exact GPCR RNA combinations in human prefrontal glia",
             fontsize=17, weight="bold", color="#142631")
    fig.text(0.055, 0.875, "Yang lifespan atlas (2026)  ·  Donor medians",
             fontsize=11, color="#405669")
    x = np.arange(len(COMBINATIONS))
    ymax = 5 + 10 * np.ceil(max(rates[COMBINATIONS].max() for _, _, _, rates in results) / 10)
    for i, (name, donors, nuclei, rates) in enumerate(results):
        bars, matrix = axes[:, i]
        values = rates.loc[COMBINATIONS]
        bars.bar(x, values, width=0.68, color=[COLORS.get(b, "#8197a5") for b in COMBINATIONS], zorder=3)
        bars.set_title(f"{name}  ·  {donors} donors", fontsize=13, weight="bold", pad=10)
        bars.set_ylim(0, ymax)
        bars.set_yticks(np.arange(0, ymax, 10))
        bars.grid(axis="y", lw=0.7, color="#e0e7e9")
        bars.tick_params(axis="both", length=0, labelsize=10, labelbottom=False, labelleft=i == 0)
        if i == 0:
            bars.set_ylabel("Nuclei per donor (%)", fontsize=10)
        for j, rate in enumerate(values):
            bars.text(j, rate + 0.9, f"{rate:.1f}", ha="center", va="bottom", fontsize=10)
        for group in (bars, matrix):
            for spine in group.spines.values():
                spine.set_visible(False)
        for row in (0, 2):
            matrix.axhspan(row-0.45, row+0.45, color="#f0f4f5", zorder=0)
        for j, combination in enumerate(COMBINATIONS):
            active = [k for k in range(3) if combination & (1 << k)]
            color = COLORS.get(combination, "#334c5a")
            matrix.scatter([j]*3, range(3), color="#ccd6da", s=22, zorder=1)
            matrix.vlines(j, min(active), max(active), color=color, lw=1.6, zorder=2)
            matrix.scatter([j]*len(active), active, color=color, s=29, zorder=3)
        matrix.set(xlim=(-0.6, 6.6), ylim=(2.45, -0.45))
        matrix.set_yticks(range(3), GENES if i == 0 else [""]*3, fontsize=11)
        matrix.tick_params(axis="both", length=0, labelbottom=False)
        matrix.text(0.5, -0.2, f"None detected: {rates[0]:.1f}%   ·   {nuclei:,} nuclei",
                    ha="center", va="top", transform=matrix.transAxes, color="#405669", fontsize=9)
    fig.savefig(output, dpi=300, facecolor="white")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("extraction", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    results = summarize(args.extraction)
    for name, donors, nuclei, rates in results:
        print(name, donors, nuclei, rates.round(2).to_dict())
    plot(results, args.output)


if __name__ == "__main__":
    main()
