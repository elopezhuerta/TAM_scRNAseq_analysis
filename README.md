# TAM_scRNAseq_analysis

This repository contains code and data analysis pipelines for processing and analyzing tumor-associated macrophage (TAM) populations and the tumor microenvironment using single-cell RNA-seq (scRNA-seq) datasets.

The main dataset analyzed in this study is the **Wu BRCA scRNA-seq dataset** (GSE176078).  
Additionally, an example pipeline is provided for a normal mammary tissue dataset (Twigger dataset, E-MTAB studies) used in complementary analyses.

---

## Project Structure

```
TAM_scRNAseq_analysis/
├── data/                                             # Input data and downloaded datasets
│   ├── Twigger_Downloads/                            # Downloads from ArrayExpress (E-MTAB studies)
│   └── Wu_downloads_GSE176078/                       # Downloads from GEO (GSE176078)
├── results/                                          # Processed results, figures, and tables
│   ├── figures/                                      # Figures generated during the analyses
│   │   ├── annotation_plots/                         # Plots from cell type annotation
│   │   └── manuscript/                               # Figures used in the manuscript
│   ├── seurat_objects/                               # Processed Seurat objects, organized by dataset
│   │   ├── TwiggerDataset/                           # Twigger normal mammary tissue
│   │   ├── WuDataset/                                # Wu BRCA dataset
│   │   └── WuTAM_analysis/                           # TAM-focused analysis of the Wu dataset
│   └── tables/                                       # Supplementary tables
└── scripts/                                          # Analysis scripts by theme and processing component
    ├── In_process/                                   # Scripts used to run the code locally, but still in progress
    │   ├── 1-QC Clustering Annotation Cleaning/      # QC, clustering, annotation and cleaning
    │   ├── 2-TAM Modules/                            # Signature discovery and scoring and TAM
    │   ├── 3-Infiltration scores/                    # Signature scores in other tumor-infiltrating cell populations 
    │   ├── 4-Across tissues/                         # Analysis across blood (monocytes) and non tumoral tissue (tissue macrophages) 
    │   ├── 5-Tissue vs Mono/                         # Pathways enriched in monocytes vs tissue macrophages
    │   └── 6-TCGA analysis/                          # Deconvolution and survival analysis
    ├── WuDataset_pipeline/                           # Full reproducible pipeline for Wu BRCA (main dataset)
    ├── WuTAM_Modules/                                # Scripts focused on singnature discovery and scoring in TAM (wu dataset)
    └── example_pipeline_Twigger/                     # Example pipeline processing extra datasets
```

---

## Main Pipeline — Wu BRCA scRNA-seq Dataset (GSE176078)

The pipeline implemented in `scripts/WuDataset_pipeline/` was used to process the main dataset of this study:

1. Downloading dataset from GEO.
2. Pre-processing and data integration.
3. Automatic annotation using **SingleR**.
4. Manual annotation refinement based on marker expression and cluster identity.
5. Final visualization and saving of results.

---

## Example Pipeline — Twigger Normal Mammary Tissue Dataset (E-MTAB Series)

An example pipeline is provided in `scripts/example_pipeline_Twigger/` for the processing of a normal mammary tissue dataset, used as complementary analysis in the study.

This pipeline follows the same overall structure:

1. Downloading datasets.
2. Pre-processing and data integration.
3. Automatic annotation using **SingleR**.
4. Manual annotation refinement.
5. Final visualization and saving of results.

---

## Notes

- The `scripts/In_process/` folder contains additional modular scripts used in advanced analyses (e.g. TAM modules, infiltration scores, cross-tissue comparisons, etc.).
- The `figures/` and `tables/` folders contain figures and tables used in the final manuscript.
- All pipelines are organized for reproducibility and were used to generate key results reported in the study.

---

**Maintainer:** [elopezhuerta]

