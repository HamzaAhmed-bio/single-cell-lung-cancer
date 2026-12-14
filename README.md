# Single-cell analysis of paired lung tumor and non-tumor tissue

**How does immune cell composition differ between tumor and non-tumor lung from the same donor?**

T cells made up **52.1% of captured immune cells in tumor samples versus 31.3% in matched non-tumor lung**, on average. The mean paired difference was 20.8 percentage points (FDR = 0.016). Four of five immune cell comparisons passed the 5% false discovery rate threshold.

The analysis included [80,576 cells across 20 samples](results/cell_composition.csv) from 10 donors in GSE131907. Each donor contributed one matched pair. For each sample, the immune cell denominator included T, B, NK, myeloid, and mast cells.

[Research summary](Research_Summary.md) · [Analysis plan](analysis_plan.md) · [Paired tests](results/immune_composition_tests.csv) · [Validation notes](validation_notes.md) · [Full report](Research_Report.html)

## What changed across donors?

![Paired immune cell proportions for the ten matched donors](figures/03_paired_immune.png)

| Analysis | Result | Interpretation |
| --- | --- | --- |
| Paired immune composition | T cells, B cells, NK cells, and myeloid cells passed FDR < 0.05. Mast cells did not. | These proportions describe cells captured during sampling. |
| Myeloid pseudobulk with edgeR | 4,386 of 14,065 tested genes passed FDR < 0.05. | Differences in myeloid subtype proportions may explain part of the signal. |
| Sensitivity analysis | After excluding predicted doublets, log₂ fold changes had a Spearman correlation of 0.988 with the primary estimates. | Leaving out one donor pair at a time gave correlations of 0.984 to 0.994. |

[Myeloid expression results](results/myeloid_pseudobulk_DE.csv) · [Doublet analysis](results/doublet_sensitivity_summary.json) · [Donor sensitivity](results/leave_one_donor_out.csv)

## How to read the cell map

![Published cell annotations on the Seurat UMAP](figures/08_umap_labels.png)

The Seurat embedding shows a balanced subset of 30,000 cells. Labels come from the original study. The composition analysis used every retained cell, and the paired tests used donors as the independent units.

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

This is an AI-assisted portfolio analysis of an existing dataset. It is not an independent wet-lab study, clinical validation, a peer-reviewed publication, or evidence that every epithelial cell is malignant. Broad myeloid changes can reflect different myeloid subtypes as well as within-subtype expression. Cell composition reflects captured cells and tissue-processing bias. Donor pairing reduces between-person variation but does not eliminate all confounding.

## Sources

- Data: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE131907
- Study: https://doi.org/10.1038/s41467-020-16164-1
- Seurat: https://satijalab.org/seurat/
- edgeR: https://bioconductor.org/packages/edgeR/
- scDblFinder: https://bioconductor.org/packages/scDblFinder/
- Hallmark 2020 snapshot: https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=MSigDB_Hallmark_2020

## More research

[Hamza Ahmed](https://github.com/HamzaAhmed-bio) · [Erlotinib response prediction](https://github.com/HamzaAhmed-bio/erlotinib-drug-response-prediction) · [Lung adenocarcinoma and survival](https://github.com/HamzaAhmed-bio/tcga-luad-expression-survival)
