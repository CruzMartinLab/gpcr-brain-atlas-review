"""Draw the aligned individual-detection and co-detection heatmaps."""
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
import numpy as np

COHORTS = {
    "Jin scRNA-seq Mouse · Isocortex Stratified sample": "Mouse · isocortex\nJin et al. (17 mice)",
    "Siletti snRNA-seq Human · subiculum and caudal DG/CA4": "Human · hippocampal\nformation\nSiletti et al. (3 donors)",
    "Yang lifespan snRNA-seq Human · DLPFC": "Human · prefrontal cortex\nYang et al. (274–283 donors)",
}


CELL_TYPES = ["Astrocyte", "OPC", "Oligodendrocyte"]


GENES = ["GPRC5B", "GPR17", "GPR37L1", "MLC1", "AQP4", "HEPACAM"]


PATTERNS = [
    ("GPCR pair\nGPR17 undetected", "GPRC5B + GPR37L1\nGPR17 undetected"),
    ("GPCR\ntriple", "All three\nGPCRs"),
    ("Pair + MLC1 + AQP4\n+ HEPACAM", "GPRC5B + GPR37L1\n+ MLC1 + AQP4 + HEPACAM"),
]


def plot(rows, path, cohorts=COHORTS, pair_cohorts=False, region_breaks=None, dot_overlap=False):
    fig, (left, right) = plt.subplots(
        1, 2, figsize=(13.8, 5.9 if not pair_cohorts else max(8.3, 2.3 + 0.34 * len(rows))), gridspec_kw={"width_ratios": [6, 4.7]}
    )
    palette = plt.get_cmap("GnBu")
    panels = [
        (left, "A  Individual gene detection", GENES, GENES),
        (right, "B  Same-cell RNA co-detection", [k for k, _ in PATTERNS], [v for _, v in PATTERNS]),
    ]
    for ax, title, keys, labels in panels[:1] if dot_overlap else panels:
        values = np.array([[row[key][0] for key in keys] for row in rows])
        img = ax.imshow(values, cmap=palette, norm=Normalize(0, 100), aspect="auto")
        ax.set_title(title, loc="left", pad=45, fontweight="bold", fontsize=12)
        ax.set_xticks(range(len(labels)), labels, fontsize=10 if ax is left else 9)
        ax.xaxis.tick_top()
        ax.tick_params(length=0, pad=7)
        for spine in ax.spines.values():
            spine.set_visible(False)
        ax.set_yticks(range(len(rows)), CELL_TYPES * len(cohorts) if ax is left else [""] * len(rows),
                      fontsize=9.5)
        for i in range(len(rows) - 1):
            if (i + 1) % 3 == 0:
                major_break = ((i + 1) % 6 == 0 if region_breaks is None else i + 1 in region_breaks)
                width = 5 if not pair_cohorts or major_break else 2
            else:
                width = 0.8
            ax.axhline(i + 0.5, color="white", lw=width)
        for j in range(len(keys) - 1):
            ax.axvline(j + 0.5, color="white", lw=0.8)
        for (i, j), value in np.ndenumerate(values):
            ax.text(j, i, f"{value:.1f}", ha="center", va="center", fontsize=10,
                    color="white" if value >= 65 else "#142631")
    if dot_overlap:
        right.set_title("B  Same-cell RNA co-detection", loc="left", pad=45,
                        fontweight="bold", fontsize=12)
        right.set_xlim(-2, 100)
        right.set_ylim(len(rows) - 0.5, -0.5)
        right.xaxis.tick_top()
        right.set_xticks([0, 25, 50, 75, 100], ["0%", "25%", "50%", "75%", "100%"], fontsize=9)
        right.set_yticks([])
        right.tick_params(length=0, pad=7)
        right.set_axisbelow(True)
        right.grid(axis="x", color="#dfe5e7", lw=0.8)
        for spine in right.spines.values():
            spine.set_visible(False)
        for i in range(len(rows) - 1):
            edge = i + 1
            color = "#a7b6bd" if edge in (region_breaks or ()) else "#e6ecee"
            right.axhline(i + 0.5, color=color, lw=1.25 if edge % 3 == 0 else 0.55)
        markers = [
            ("#007a79", "o", "GPRC5B + GPR37L1, GPR17 undetected"),
            ("#a04332", "s", "All three GPCRs"),
            ("#54638c", "D", "GPRC5B + GPR37L1 + MLC1 + AQP4 + HEPACAM"),
        ]
        for (key, _), (color, marker, label), offset in zip(PATTERNS, markers, [-0.23, 0, 0.23]):
            right.scatter([row[key][0] for row in rows], np.arange(len(rows)) + offset,
                          s=22, color=color, marker=marker, label=label, zorder=3)
        right.legend(loc="upper left", bbox_to_anchor=(-0.02, -0.018),
                     frameon=False, fontsize=8, borderaxespad=0.3, labelspacing=0.45)
    for i, label in enumerate(cohorts.values()):
        left.text(-0.59, i * 3 + 1, label, transform=left.get_yaxis_transform(),
                  va="center", fontsize=9, fontweight="bold", color="#204451")
    top, bottom = (0.85, 0.16) if pair_cohorts else (0.74, 0.21)
    fig.subplots_adjust(left=0.29, right=0.98, top=top, bottom=bottom, wspace=0.09 if dot_overlap else 0.045)
    scale_y = 0.104 if pair_cohorts else 0.144
    cax = fig.add_axes([0.29, scale_y, 0.24, 0.018])
    bar = fig.colorbar(img, cax=cax, orientation="horizontal", ticks=[0, 25, 50, 75, 100])
    bar.outline.set_visible(False)
    bar.ax.tick_params(labelsize=9, length=2)
    fig.text(0.55, scale_y + 0.001, "RNA detected (%)" if dot_overlap else "Cells or nuclei with detected RNA (%)", fontsize=10)
    fig.savefig(path, dpi=300, facecolor="white")
    plt.close(fig)
