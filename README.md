# Cross-Platform Reproducibility of Glial Lineage Programs in H3 K27M Diffuse Midline Glioma

Analysis code, curated SQLite resource, and supplementary tables accompanying the manuscript:

> **Cross-platform reproducibility of glial lineage programs despite variable cell-state assignments in H3 K27M diffuse midline glioma**

## Public Source Cohorts (NCBI GEO)

| Cohort | Platform | Role in Study | Scale / Size |
| :--- | :--- | :--- | :--- |
| `GSE184357` | Smart-seq2 (scRNA-seq & snRNA-seq) | Primary reference cohort (43 specimens) | 9,248 cells/nuclei |
| `GSE102130` | Smart-seq2 (scRNA-seq) | Plate-and-well provenance audit (6 shared donors) | 2,449 matched cells |
| `GSE227983` | Smart-seq2 (scRNA-seq) | External scale-harmonization audit (8 tumors) | 780 cells |
| `GSE210567` | 10x Genomics (scRNA-seq & snRNA-seq) | Cross-platform & cross-method transfer (17 midline tumors) | 41,927 strict midline cells |
| `GSE268577` | 10x Visium | Spatial autocorrelation & niche architecture (3 sections) | 1,649 spots |

## Repository Structure

```text
.
├── README.md
├── LICENSE
├── environment.yml
├── data/
│   └── DMG_public_resource.sqlite        # Audited record-level SQLite resource (22 MB)
├── tables/
│   └── Supplementary_Tables.xlsx         # Supplementary Tables S1-S10
└── scripts/
    ├── python/                           # Unified Python 3.12 analysis pipeline (RNG_SEED = 207)
    │   ├── inputs.py
    │   ├── state_analysis.py
    │   ├── sensitivity.py
    │   ├── jessa_transfer.py
    │   ├── spatial_analysis.py
    │   ├── cross_method_benchmark.py     # 5-paradigm benchmark (L2, CellTypist, ingest, Harmony-kNN, Spearman)
    │   └── reviewer_validation_analyses.py  # OPC-OC continuum, canonical-marker ablation, Visium host adjustment
    └── R/                                # Publication figure scripts (ggplot2 + patchwork)
        ├── plot_fig1_final_karimi.R
        ├── plot_fig2_final_karimi.R
        ├── plot_fig3_final_karimi.R
        ├── plot_fig4_final_karimi.R
        ├── plot_fig5_final_karimi.R
        ├── plot_figS1_dotplot_karimi.R
        ├── plot_figS2_benchmark_karimi.R
        └── plot_figS3_sensitivity_karimi.R
```

## Quick Start

1. **Create the unified Python 3.12 environment**:
   ```bash
   conda env create -f environment.yml
   conda activate dmg-py312
   ```
2. **Inspect the curated SQLite database**:
   ```bash
   sqlite3 data/DMG_public_resource.sqlite ".tables"
   ```
3. **Reproduce figures in R** (`ggplot2`, `patchwork`, `dplyr`, `tidyr`, `scales`, `png`):
   ```bash
   Rscript scripts/R/plot_fig5_final_karimi.R
   ```

## Acknowledgments & AI-Assisted Tools Disclosure

OpenAI Codex and Google Gemini were used under author direction to assist with language editing, reference verification, code and statistical-reporting review, and manuscript formatting. Study conception, analytical decisions, interpretation, and the original draft were the authors' work. The authors reviewed and verified all assisted output and take responsibility for the final manuscript.

## Ethics & Data Availability

This repository contains no patient-identifying information and relies exclusively on publicly released, deidentified NCBI GEO datasets.
