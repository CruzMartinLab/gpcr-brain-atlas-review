"""Compare glial gene detection in sampled cortical, striatal, and thalamic regions."""
import argparse
from pathlib import Path

from yao_counts import analyze_mouse
from atlas_counts import lifespan, siletti
from heatmap_plot import CELL_TYPES, plot

REGIONS = [
    (
        "Cortex",
        "WMB-10Xv3-Isocortex-2.h5ad", "WMB-10Xv3-Isocortex-2", "PL-ILA-ORB",
        "Mouse · frontal cortex\nPL/ILA/ORB (Yao, 2023)",
        ["human-a46.h5ad"], "Human · frontal cortex\nArea 46 (Siletti, 2023)",
    ),
    (
        "Striatum",
        "WMB-10Xv3-STR.h5ad", "WMB-10Xv3-STR", "STRd",
        "Mouse · dorsal striatum\nYao et al., 2023",
        ["human-caudate.h5ad", "human-putamen.h5ad"],
        "Human · striatum\nCaudate body + putamen\nSiletti et al., 2023",
    ),
    (
        "Thalamus",
        "thalamus.h5ad", "WMB-10Xv2-TH", "TH",
        "Mouse · thalamus\nYao et al., 2023",
        ["pulvinar.h5ad"], "Human · thalamus\nPulvinar (Siletti, 2023)",
    ),
]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("data", "annotations", "figure"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--lifespan", type=Path)
    parser.add_argument("--dot-overlap", action="store_true")
    args = parser.parse_args()
    cohorts, tiles, breaks = {}, [], []
    for region, matrix, matrix_label, acronym, mouse_label, human_files, human_label in REGIONS:
        mouse = analyze_mouse(args.data / matrix, args.annotations, matrix_label, acronym)
        human = [row for row in siletti([args.data / name for name in human_files])
                 if row[0] in CELL_TYPES]
        for label, rows, name in [(mouse_label, mouse, "mouse"), (human_label, human, "human")]:
            assert [row[0] for row in rows] == CELL_TYPES
            individuals = sorted({row[2] for row in rows})
            count = str(individuals[0]) if len(individuals) == 1 else f"{individuals[0]}–{individuals[-1]}"
            cohorts[region, name] = f"{label}\n{count} {'mice' if name == 'mouse' else 'donors'}"
            tiles.extend(row[3] for row in rows)
            print(region, name, flush=True)
            for cell_type, cells, donors, values in rows:
                summary = {key.replace("\n", " "): round(float(rate), 2)
                           for key, (rate, _) in values.items()}
                print(cell_type, cells, donors, summary, flush=True)
        if region == "Cortex" and args.lifespan:
            overall, _, _ = lifespan(args.lifespan)
            wanted = {"Astrocytes", "OPCs", "Oligodendrocytes"}
            lifespan_rows = [row for row in overall if row[0] in wanted]
            assert [row[0].removesuffix("s") for row in lifespan_rows] == CELL_TYPES
            donor_counts = [row[2] for row in lifespan_rows]
            cohorts[region, "lifespan"] = (
                "Human · prefrontal cortex\nLifespan atlas (Yang, 2026)\n"
                f"{min(donor_counts)}–{max(donor_counts)} donors"
            )
            tiles.extend(row[3] for row in lifespan_rows)
        breaks.append(len(tiles))
    plot(tiles, args.figure, cohorts=cohorts, pair_cohorts=True,
         region_breaks=breaks, dot_overlap=args.dot_overlap)


if __name__ == "__main__":
    main()
