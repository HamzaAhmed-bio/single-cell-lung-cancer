# Single-cell lung cancer: research summary

An AI-assisted exploratory reanalysis prepared for Hamza Ahmed using public GSE131907 data.

## Design

- Ten donors with matched tumor and non-tumor lung: 20 samples, 80,576 retained cells.
- R/Seurat analysis with a balanced 30,000-cell embedding, PCA, UMAP and 26 clusters at resolution 0.5.
- Published broad cell labels reviewed against canonical markers; no independent malignancy calls.
- Composition uses all retained cells. Myeloid expression uses donor-paired raw-count pseudobulk in edgeR.

## Results

- Four of five paired immune-composition comparisons passed BH FDR < 0.05.
- 14,065 genes were tested; 4,386 passed expression FDR < 0.05, including 2,011 with absolute log2 fold change >= 1.
- In a descriptive subtype review, average alveolar-macrophage fractions among captured myeloid cells were 72.8% in non-tumor samples and 16.7% in tumors; mo-Mac fractions were 5.5% and 49.9%.
- Excluding predicted doublets retained 75,818 cells and all ten pairs; effect-size rank correlation with the primary model was 0.988.
- Leave-one-pair-out correlations ranged from 0.984 to 0.994.
- All 26 computational validation checks passed. Fourteen scientific figures and complete result tables are included.

## What this supports

The data show tissue-associated differences in the captured immune-cell mixture and broad myeloid expression. Myeloid subtype composition can explain part of the expression signal; the study does not isolate within-subtype regulation, establish clinical biomarkers or provide independent validation.

Download [Research_Report.html](Research_Report.html) and open it locally for the full report. See [analysis_plan.md](analysis_plan.md), [validation_notes.md](validation_notes.md), and [Learning_Guide.md](Learning_Guide.md).

Source: [GSE131907](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE131907), [Kim et al. (2020)](https://doi.org/10.1038/s41467-020-16164-1).
