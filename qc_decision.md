# QC decision recorded before group contrasts

Reviewed the per-sample summary and `figures/01_quality_distributions.png` on 2026-10-06. Across the 20 samples, median detected genes range from 861 to 2,287.5; mitochondrial medians range from about 0.51% to 6.46%. The published filtering is visible in the bounded distributions. LUNG_T31 has a lower detected-gene tail, while LUNG_T30 has an unusually low mitochondrial median. These are review signals, not evidence sufficient to exclude a whole sample.

Primary policy: preserve the author-filtered cohort subject to the original basic bounds (200–10,000 genes, 100–150,000 UMIs, mitochondrial fraction <=20%). Do not apply additional universal or MAD-based trimming that could selectively remove biological cell types in this heterogeneous dataset. Save every cell's metrics and decision. Assess predicted doublets in a separate sensitivity analysis. Retain all donor pairs if their post-filter myeloid counts meet the prespecified minimum.

This choice preserves comparability with the published release. It does not prove absence of low-quality cells, ambient RNA, doublets or batch effects. The unusually low mitochondrial fraction in LUNG_T30 remains a limitation to inspect in donor-level diagnostics.
