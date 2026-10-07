# Explain Project 3 confidently

## Your short explanation

“I reanalyzed a public single-cell lung cancer dataset in R and Seurat. I selected tumor and non-tumor lung from the same ten donors, inspected quality, visualized cellular heterogeneity and checked published cell labels against known markers. For expression testing, I combined myeloid-cell counts within each sample and compared matched donors using edgeR. I also assessed whether suspected doublets changed the results. The findings are exploratory and require independent validation.”

Update this explanation only after reviewing the final results and limitations. Describe AI assistance honestly if asked about the workflow or your individual contribution.

## Concepts to understand

- **Single-cell counts:** rows are genes and columns are cells; a UMI approximates a captured transcript molecule. Many entries are zero.
- **Quality control:** low gene counts can reflect poor-quality cells; mitochondrial fractions can flag stressed cells but are context-dependent. The downloaded cells were already filtered by the study authors.
- **Doublet:** two cells captured together can look like a mixed cell identity. Computational predictions are uncertain; a sensitivity analysis checks their influence.
- **Seurat:** manages counts, normalization, variable genes, dimensional reduction, neighbors and clusters. It does not automatically prove the biological identity of a cluster.
- **PCA and UMAP:** PCA summarizes variation; UMAP visualizes neighborhood structure. Axis distances and separated islands are not formal tests of disease differences.
- **Annotation:** this project uses the authors' labels as a reference and reviews canonical markers. New unsupervised clusters and published labels are different pieces of evidence.
- **Pseudobulk:** add raw counts across cells of a chosen type within one sample. The statistical replicates are donors, avoiding falsely inflated precision from treating cells as independent people.
- **Paired design:** tumor and non-tumor samples belong to the same person. Donor terms account for baseline differences between people.
- **Log2 fold change:** +1 means an estimated twofold increase in tumor; -1 means half as much. Statistical significance alone does not establish importance.
- **FDR:** controls the expected fraction of false discoveries within a selected set under the model's assumptions. It is not the probability that a particular gene is false.
- **Pathways:** collections of genes with shared functions. Enrichment provides a hypothesis, not proof of a mechanism or treatment target.

## Questions to practice

1. Why are there ten biological pairs rather than 80,576 independent replicates?
2. Why does embedding use a balanced subset, while expression and composition use all retained cells?
3. What evidence supports a myeloid label? What would a conflicting marker pattern mean?
4. Why are epithelial cells not automatically called malignant?
5. Could a myeloid expression change reflect different macrophage/monocyte proportions?
6. What changed when predicted doublets were excluded?
7. Which conclusions survive adjustment for multiple tests, and which remain descriptive?
8. What would an independent validation dataset need to contain?

## Next learning exercise

Choose one figure and explain its input, method, result and limitation in your own words. Then reproduce one plot after changing only its visual style. Finally inspect the code that builds the donor-paired design and explain each column before changing any scientific settings.
