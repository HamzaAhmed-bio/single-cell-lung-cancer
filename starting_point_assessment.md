# Starting-point assessment

## Observed and verified

- Public GEO accession GSE131907 supplies author-filtered raw UMI counts, cell annotations and a sample feature workbook.
- Cell annotations contain 208,506 unique identifiers, 58 sample IDs and seven metadata columns. Workbook sample counts and tissue origins match the cell annotation exactly.
- Ten donors have exactly one nLung and one tLung sample: 20 samples and 80,576 cells. The complete selected donor/sample mapping is saved in `metadata/selected_samples.csv`.
- The workbook contains malformed custom document metadata. The inventory reader omits only `docProps/custom.xml` in an in-memory ZIP copy so openpyxl can read the sheets. The downloaded original remains unchanged.
- The author's compressed RDS is double-gzipped and begins as a large serialized list of dense integer vectors. To avoid excessive memory consumption, the executable workflow uses the author's corresponding text count matrix, streamed gene by gene into a sparse selected-cohort matrix. It validates selected cell identities, unique genes, nonnegative counts and matrix dimensions.
- R and package libraries are installed within this workspace. The installed Seurat, edgeR and scDblFinder versions are recorded in the run's session information.

## Source-reported

The study describes 10x 3′ v2 chemistry, Cell Ranger 2.1.0 and GRCh38. It applied mitochondrial, UMI and detected-gene quality bounds before releasing the analyzed cells. Reference: Kim et al. (2020), https://doi.org/10.1038/s41467-020-16164-1. This reanalysis does not reconstruct the original raw-read pipeline.

## Assumptions and unknowns

- Treat each published sample as its own doublet-modeling partition; the exact capture-channel-to-sample mapping is not independently reconstructed.
- Published broad labels serve as the annotation reference. Marker concordance is an internal review, not independent cell-label validation.
- Raw empty droplets, complete processing-batch covariates and a new independent cohort are not available in this project.
- Tumor versus non-tumor contrasts can include technical and cellular-subtype mixture effects. Epithelial malignancy status is not newly inferred.

The design is suitable for exploratory paired composition and donor-level myeloid expression analysis. It does not support cell-as-replicate significance tests, treatment recommendations or clinical biomarker claims.
