# GPCR RNA detection in mouse and human glia

This package reproduces the analysis behind the review figure. Panels A and B
run together because they use the same cells, donors and row order. Panel C
and the age/sex analysis have separate commands.

| Script | What it does |
| --- | --- |
| `extract_yang_counts.py` | Extracts raw counts for the six genes from the Yang H5AD into a smaller NPZ file. |
| `panels_ab_heatmaps.py` | Generates panel A (individual genes) and panel B (same-cell or same-nucleus overlap). |
| `panel_c_upset.py` | Generates the seven exact GPCR combinations for Yang prefrontal glia. |
| `combine_panels.py` | Combines the heatmaps and UpSet plot into one PNG. |
| `age_sex_opc.py` | Runs the separate donor-level age and sex analyses for human prefrontal OPCs. |

## Set up

Open Terminal in this folder. Use Python 3.13 and run these commands once:

```sh
python3.13 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
mkdir -p inputs outputs
```

## Obtain the inputs

Place the downloaded or exported files in `inputs/`. The filenames below
are local names expected by the commands. Keep the atlas inputs and the
donor-linked Yang NPZ out of the shareable code archive.

| Source | Files used |
| --- | --- |
| [Yao et al., Nature 2023](https://doi.org/10.1038/s41586-023-06812-z), [Allen Brain Cell Atlas](https://portal.brain-map.org/atlases-and-data/bkp/abc-atlas) | Raw count matrices `WMB-10Xv3-Isocortex-2.h5ad`, `WMB-10Xv3-STR.h5ad`, and `thalamus.h5ad` (the Allen matrix labeled `WMB-10Xv2-TH`). Supply the matching Allen cell annotations as `yao_annotations.csv` with columns `cell_label`, `matrix_label`, `region_of_interest_acronym`, `subclass`, and `donor_label`. |
| [Siletti et al., Science 2023](https://doi.org/10.1126/science.add7046) | H5AD exports restricted to area 46 (`human-a46.h5ad`), caudate body (`human-caudate.h5ad`), putamen (`human-putamen.h5ad`), and pulvinar (`pulvinar.h5ad`). Use exports with integer counts and `obs` fields `supercluster_term`, `CellID`, `donor_id`, and `dissection`, with gene symbols in `var/feature_name`. Caudate body and putamen are pooled within donor. |
| [Yang et al., Nature 2026](https://doi.org/10.1038/s41586-026-10271-7), [Synapse H5AD](https://www.synapse.org/Synapse:syn77643981) | `aging_umap40pca_age_synapse_clean.h5ad`. This file is about 100 GB and requires authorized access. The age and sex models also use [SupplementaryData1_Jan2026.csv](https://www.synapse.org/Synapse:syn72107266). |

These are the exact public files used for panels A and B:

| Save as | Download |
| --- | --- |
| `WMB-10Xv3-Isocortex-2.h5ad` | [Allen isocortex raw counts](https://allen-brain-cell-atlas.s3.us-west-2.amazonaws.com/expression_matrices/WMB-10Xv3/20230630/WMB-10Xv3-Isocortex-2-raw.h5ad) |
| `WMB-10Xv3-STR.h5ad` | [Allen striatum raw counts](https://allen-brain-cell-atlas.s3.us-west-2.amazonaws.com/expression_matrices/WMB-10Xv3/20230630/WMB-10Xv3-STR-raw.h5ad) |
| `thalamus.h5ad` | [Allen thalamus raw counts](https://allen-brain-cell-atlas.s3.us-west-2.amazonaws.com/expression_matrices/WMB-10Xv2/20230630/WMB-10Xv2-TH-raw.h5ad) |
| `yao_annotations.csv` | [Allen cell metadata with cluster annotations](https://allen-brain-cell-atlas.s3.us-west-2.amazonaws.com/metadata/WMB-10X/20230630/views/cell_metadata_with_cluster_annotation.csv) |
| `human-a46.h5ad` | [CELLxGENE area 46](https://datasets.cellxgene.cziscience.com/17e6555e-4a78-4196-81a3-d2698c37109c.h5ad) |
| `human-caudate.h5ad` | [CELLxGENE caudate body](https://datasets.cellxgene.cziscience.com/defe49cc-ccee-42ca-9251-a6ec33f11b65.h5ad) |
| `human-putamen.h5ad` | [CELLxGENE putamen](https://datasets.cellxgene.cziscience.com/99a7f50b-40a2-4ac6-8d74-3b1cefe5dcfe.h5ad) |
| `pulvinar.h5ad` | [CELLxGENE pulvinar](https://datasets.cellxgene.cziscience.com/cc594962-643a-4e37-9ad8-b074097326fe.h5ad) |

## Run the figure

Run the extraction once, then run either or both plotting scripts. The
Siletti reader loads each regional sparse matrix into memory. Run on a
machine with sufficient RAM for the largest regional export.

```sh
python extract_yang_counts.py inputs/aging_umap40pca_age_synapse_clean.h5ad outputs/yang_six_genes.npz
python panels_ab_heatmaps.py inputs inputs/yao_annotations.csv outputs/panels_ab.png --lifespan outputs/yang_six_genes.npz
python panel_c_upset.py outputs/yang_six_genes.npz outputs/panel_c.png
python combine_panels.py outputs/panels_ab.png outputs/panel_c.png outputs/review_figure.png
```

The figure uses at least one RNA count as the detection threshold. Each
heatmap value is a median across eligible mouse or donor percentages.
The minimum is 20 cells per mouse and cell type for Yao, and 20 nuclei per
donor and cell type for Yang. Panel C includes nuclei with zero GPCRs in the
denominator. The five-transcript overlap in panel B allows either state of GPR17.
Re-rendered PNGs can differ slightly in spacing and fonts from the review draft.

## Run the age and sex analysis

```sh
python age_sex_opc.py inputs/aging_umap40pca_age_synapse_clean.h5ad outputs/yang_six_genes.npz inputs/SupplementaryData1_Jan2026.csv > outputs/age_sex_opc.txt
```

The script reports the full lifespan model, a sensitivity model without the
RNA detection-depth proxy, and a sensitivity analysis in donors aged 20 and
older. Outcomes are donor-level OPC detection percentages for each gene and
the triple GPCR combination. Models include a nonlinear age term, sex,
brain bank, postmortem interval and pH, with the depth proxy included where
specified. The script also prints exploratory age-by-sex interactions.

## Reproduction check

The scripts were run with Python 3.13 and the pinned dependencies on the atlas
files linked above. All 189 displayed heatmap values matched the review draft.
The UpSet bars and donor and nucleus counts reproduced, and the primary
lifespan and two sensitivity models matched the previous age and sex tables
at their reported precision.
