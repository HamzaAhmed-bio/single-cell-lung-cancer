# Project 3 — Single-cell lung cancer analysis

An exploratory reanalysis of GSE131907 comparing matched tumor and non-tumor lung. Core analysis uses **R and Seurat**, with donor-paired edgeR pseudobulk inference. Published cell labels are explicitly attributed to the original authors.

**Completed analysis:** 80,576 cells, 10 paired donors, 30,000 cells in the balanced Seurat embedding, and 26 passed validation checks.

![Published labels on the Seurat UMAP](figures/08_umap_labels.png)

Start with the [research summary](Research_Summary.md), download and open the [full report](Research_Report.html), or use the [learning guide](Learning_Guide.md).

## Read first

- `Research_Report.html`: completed results and interpretation; download and open in a browser.
- `analysis_plan.md`: question, cohort, inference units and predeclared analysis choices.
- `Learning_Guide.md`: concepts and questions to practice before discussing this project.
- `metadata/`: cohort manifests and source receipts.
- `results/`: complete tables, QC decisions and software versions.
- `figures/`: standalone figures.

## Reproduce

Start from this repository folder. Python 3.12 requires numpy, pandas, scipy and openpyxl. R packages are installed by `scripts/00_install.R`. Runtime installers and raw counts are intentionally excluded from the review ZIP.

1. Run `scripts/01_inventory.py` and `scripts/02_sample_audit.py` using Python.
2. Run `scripts/03_prepare_counts.py` using Python; this downloads the official text count matrix and builds the selected sparse matrix. The alternative author RDS is not required.
3. Run `scripts/04_qc.R` using Rscript; inspect the resulting distributions before proceeding.
4. Run `scripts/05_analyze.R` using Rscript for Seurat, paired composition and pseudobulk.
5. Run `scripts/06_doublet_sensitivity.R` using Rscript to score doublets separately per sample and repeat myeloid inference without predicted doublets.
6. Run `scripts/07_pathways_markers.R` using Rscript. The saved Hallmark GMT is included and its source is recorded.
7. Run `scripts/10_donor_sensitivity.R` for the post-hoc leave-one-donor-out robustness check.
8. Run `scripts/08_report.py` using Python to assemble the report and review package.
9. Run `scripts/09_validate.py` to independently check joins, denominators, paired tests, multiple-testing corrections and archive integrity. Rebuild the report package to include the validation receipt.

Scripts resolve their project directory from their own location, so the checkout can be placed anywhere. Install R and set `R_LIBS_USER` to a local package library before running `scripts/00_install.R` with that library path as its argument. For example, in PowerShell: `$env:R_LIBS_USER = Join-Path (Get-Location) '.r-library'`, then `Rscript scripts/00_install.R $env:R_LIBS_USER`. Install Python dependencies using `python -m pip install numpy pandas scipy openpyxl`. Major intermediates are saved to avoid recomputing prior stages. Random seed 42 is used, with deterministic sample offsets for doublet modeling. Exact results can vary with package versions and numerical libraries; the run's `results/sessionInfo.txt` records its environment.

For the recorded run, doublet scoring was split into three independent sample groups by invoking `06_doublet_sensitivity.R` with arguments `0 3`, `1 3`, and `2 3`. After all three finished, the script was run without arguments to assemble saved calls and perform the sensitivity analysis. The sample-specific seeds and settings are identical to a sequential run. Use separate logs for concurrent groups. Individual sample outputs are saved atomically and reused on restart.

## Interpretation boundaries

This is an AI-assisted portfolio analysis of an existing dataset. It is not an independent wet-lab study, clinical validation, a peer-reviewed publication, or evidence that every epithelial cell is malignant. Broad myeloid changes can reflect different myeloid subtypes as well as within-subtype expression. Cell composition reflects captured cells and tissue-processing bias. Donor pairing reduces between-person variation but does not eliminate all confounding. Understand and review the analysis before representing it as your work in an application or interview.

## Sources

- Data: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE131907
- Study: https://doi.org/10.1038/s41467-020-16164-1
- Seurat: https://satijalab.org/seurat/
- edgeR: https://bioconductor.org/packages/edgeR/
- scDblFinder: https://bioconductor.org/packages/scDblFinder/
- Hallmark 2020 snapshot: https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=MSigDB_Hallmark_2020

## Related research projects

- [Project 1: TCGA-LUAD expression and survival](https://github.com/HamzaAhmed-bio/tcga-luad-expression-survival)
- [Project 2: Erlotinib response prediction](https://github.com/HamzaAhmed-bio/erlotinib-drug-response-prediction)
