# Integrative Multi-Omics Analysis Reveals Cellular and Spatial Heterogeneity of Efferocytosis-Related Signatures in Alzheimer's Disease

This repository contains the analysis and figure-generation code for the study **Integrative Multi-Omics Analysis Reveals Cellular and Spatial Heterogeneity of Efferocytosis-Related Signatures in Alzheimer's Disease**.

The study integrates human brain bulk transcriptomes, single-nucleus RNA sequencing, and spatial transcriptomics to characterize efferocytosis-related signatures in Alzheimer's disease, including cellular and spatial heterogeneity, candidate genes, and a three-gene signature (`BIRC3`, `CD44`, and `NFKBIA`).

## Repository layout

| Path | Contents |
|---|---|
| `manuscript-code/` | Scripts and notebooks used to generate the manuscript figures, together with the corresponding PDF panels |
| `bin/` | Shared analysis functions, configuration, and plotting utilities |
| `output-results/` | Analysis outputs and plotting checkpoints (not tracked except for a placeholder) |

## Requirements

- R, with the packages required by the figure scripts in `manuscript-code/` and the helpers in `bin/`
- Python, for the single-nucleus and spatial notebooks

R figure scripts locate the project root through `workflow.Rproj` or the `AD_EFFEROCYTOSIS_ROOT` environment variable, then source `bin/init.R` and `bin/Figure-Init.R`. Plotting scripts read previously computed checkpoints from `output-results/plot-inputs/` and write PDF panels into the corresponding `manuscript-code/Figure*` directory.

## License

This code is released under the GNU General Public License v3.0. See [LICENSE](LICENSE).
