from pathlib import Path
import base64, hashlib, html, json, zipfile
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
R=ROOT/'results'
summary=json.loads((R/'analysis_summary.json').read_text())
sensitivity=json.loads((R/'doublet_sensitivity_summary.json').read_text())
de=pd.read_csv(R/'myeloid_pseudobulk_DE.csv')
comp=pd.read_csv(R/'immune_composition_tests.csv')
paths=pd.read_csv(R/'hallmark_enrichment.csv')
doublets=pd.read_csv(R/'doublet_summary.csv')
retention=pd.read_csv(R/'retention.csv')
loo=pd.read_csv(R/'leave_one_donor_out.csv')
subtypes=pd.read_csv(R/'myeloid_subtype_composition.csv')
subwide=subtypes.pivot_table(index=['Sample','condition'],columns='Cell_subtype',values='fraction',fill_value=0)
submeans=subwide.groupby(level='condition').mean()
assert summary['retained_cells']==int(retention.retained.sum())
assert summary['donor_pairs']==10
assert len(pd.read_csv(ROOT/'metadata/embedding_cells.csv'))==summary['embedding_cells']
assert de.gene.is_unique and de.FDR.between(0,1).all()
assert comp.FDR.between(0,1).all() and len(comp)==5
assert doublets.cells.sum()==summary['retained_cells']
assert paths.padj.dropna().between(0,1).all()
def table(df):
    return '<div class="table">'+df.to_html(index=False,border=0,float_format=lambda x:f'{x:.4g}',escape=True)+'</div>'
def figure(name,caption):
    p=ROOT/'figures'/name
    data=base64.b64encode(p.read_bytes()).decode()
    return f'<figure><img alt="{html.escape(caption)}" src="data:image/png;base64,{data}"><figcaption>{html.escape(caption)}</figcaption></figure>'
sig=de[(de.FDR<.05)&(de.logFC.abs()>=1)]
ct=comp.copy();ct['mean_difference_pp']=100*ct.pop('mean_difference')
body=f'''<header><span class="eyebrow">PROJECT 03 · EXPLORATORY RESEARCH PORTFOLIO</span>
<h1>A paired view of the lung cancer microenvironment</h1>
<p class="subtitle">Single-cell reanalysis of GSE131907 using Seurat, donor-paired pseudobulk and sensitivity checks.</p>
<p>Prepared for Hamza Ahmed · 6 October 2026 · AI-assisted secondary analysis</p></header>
<main><section class="cards"><article><strong>10</strong><span>matched donor pairs</span></article><article><strong>{summary['retained_cells']:,}</strong><span>retained cells for inference</span></article><article><strong>{summary['embedding_cells']:,}</strong><span>cells in the balanced UMAP</span></article><article><strong>{summary['genes_tested']:,}</strong><span>genes tested in myeloid pseudobulk</span></article></section>
<section><h2>What this analysis found</h2>
<p><b>The cellular mixture changes substantially between tissues.</b> In a descriptive follow-up, the average captured myeloid fraction labeled alveolar macrophage was {100*submeans.loc['nLung','Alveolar Mac']:.1f}% in non-tumor samples versus {100*submeans.loc['tLung','Alveolar Mac']:.1f}% in tumors. The published mo-Mac fraction averaged {100*submeans.loc['nLung','mo-Mac']:.1f}% versus {100*submeans.loc['tLung','mo-Mac']:.1f}%, respectively. These are means of sample fractions, not pooled-cell estimates or new subtype significance tests.</p>
<p>The paired myeloid model identified <b>{summary['genes_FDR05']:,} genes at BH FDR &lt; 0.05</b>; {summary['genes_FDR05_logFC1']:,} also had an absolute log2 fold change of at least 1. These are associations within a broad published myeloid compartment. Changes in its subtype mix can contribute to the signal.</p>
<p>Of five paired immune-composition tests, <b>{int((comp.FDR<.05).sum())} passed BH FDR &lt; 0.05</b>. Fractions describe cells captured by this experiment, not unbiased cell abundance in intact tissue.</p>
<p>Removing computationally predicted doublets left {sensitivity['cells_without_predicted_doublets']:,} cells. Across {sensitivity['shared_genes']:,} commonly tested genes, primary and sensitivity log2 fold changes had Spearman correlation {sensitivity['logFC_spearman']:.3f}. A high correlation supports overall stability, but does not validate every individual gene.</p>
<div class="note">This is a reproducible portfolio reanalysis, not independent clinical validation. The original authors supplied the cell labels. No epithelial cell is classified as malignant solely from this UMAP.</div></section>
<section><h2>Study design and quality</h2><p>The original release contains 208,506 annotated cells. The prespecified cohort selected all ten donors with one nLung and one tLung sample, yielding 80,576 cells before this audit. Sample identities and published counts reconcile exactly. Donors, not cells, are the biological replicates.</p>
<p>The original study used 10x 3′ v2 chemistry, Cell Ranger 2.1.0 and GRCh38. Its released cells were already filtered. This reanalysis checks the published basic bounds: 200–10,000 detected genes, 100–150,000 UMIs and mitochondrial fraction no greater than 20%. It does not impose a new universal upper-count cutoff beyond those published bounds. Doublet predictions are assessed separately as a sensitivity check; empty-droplet data are unavailable for ambient-RNA correction.</p>
{figure('01_quality_distributions.png','Per-sample count, detected-gene and mitochondrial distributions before additional filtering. Boxplot outliers are hidden for readability, not removed from the data.')}
{table(retention)}
</section><section><h2>Cellular heterogeneity</h2><p>A seeded subset of at most 1,500 retained cells per sample was log-normalized in Seurat. The workflow uses 2,000 variable genes, 30 principal components, neighbor clustering at resolution 0.5 and UMAP. Resolutions 0.3 and 0.8 are also stored for inspection. No integration or batch correction was applied; donor structure is shown explicitly. The UMAP is descriptive.</p>
{figure('08_umap_labels.png','Published broad cell labels overlaid on the newly computed Seurat UMAP.')}
{figure('09_umap_clusters.png','New unsupervised clusters. These are not independent validated cell-type labels.')}
{figure('12_markers.png','Canonical-marker review: dot size shows detection fraction and color shows relative average expression within the displayed gene.')}
{figure('10_umap_condition.png','The same UMAP split by tissue condition; apparent separation is not a hypothesis test.')}
{figure('11_umap_donors.png','Donor distribution on the shared UMAP helps reveal donor-associated structure.')}
<p>Several epithelial islands are dominated by particular donors. They should not be interpreted as universal tumor subtypes or as independently established malignant populations. Broad immune regions contain cells from multiple donors, but visual mixing alone does not exclude technical effects.</p>
<p>Full cluster-to-label counts and descriptive cluster markers are supplied in the result tables. Marker contrasts have no cell-level significance claims. Mixed or discrepant clusters require review rather than automatic relabeling.</p>
</section><section><h2>Paired cellular composition</h2>
{figure('02_composition.png','All retained captured cells contribute to each sample’s broad composition denominator.')}
{figure('03_paired_immune.png','Lines connect samples from the same donor. Immune fractions use only T, B, NK, myeloid and mast cells in the denominator.')}
<p>Two-sided exact sign-flip tests enumerate all 1,024 donor sign assignments; BH adjustment covers five cell labels. The test assumes sign exchangeability under the null. Positive differences mean higher fractions in tumor.</p>{table(ct)}
</section><section><h2>Myeloid expression: donor-level inference</h2><p>Raw counts were summed over published myeloid cells within each sample. All included sample pairs passed the minimum of 30 myeloid cells per sample. edgeR expression filtering, TMM normalization and robust quasi-likelihood fitting used <code>~ donor_id + condition</code>. The contrast is tumor minus matched non-tumor lung. Genes below expression thresholds were not tested.</p>
{figure('04_pseudobulk_mds.png','Myeloid pseudobulk sample relationships; colors indicate tissue and labels indicate donors.')}
{figure('06_myeloid_volcano.png','Effect size and adjusted significance in the paired model. Color highlights FDR < 0.05 with absolute log2 fold change ≥ 1.')}
<h3>Leading genes by adjusted significance</h3>{table(de[['gene','logFC','logCPM','F','PValue','FDR']].head(15))}
<p>These genes are exploratory leads, not validated biomarkers. The full table includes every tested gene, avoiding selective reporting of only positive findings.</p>
{figure('14_myeloid_subtypes.png','A descriptive follow-up using published subtype labels. Changes in subtype proportions can contribute to broad myeloid expression differences.')}
<p>This subtype-composition inspection was added after reviewing the broad myeloid results to assess mixture effects; it is not a new prespecified inferential endpoint. Distinguishing within-subtype regulation would require a separate adequately replicated subtype analysis.</p>
</section><section><h2>Pathway interpretation</h2><p>Hallmark 2020 gene sets were obtained from Enrichr and saved with a checksum. fgsea ranks all tested genes by signed square root of the edgeR F statistic, with gene-set sizes 15–500 and seed 42. Positive enrichment indicates the tumor end of the ranking. Overlapping pathways and broad myeloid subtype mixtures limit mechanistic interpretation. Gene-set names such as epithelial mesenchymal transition and allograft rejection do not establish that those events occurred in these myeloid cells or patients.</p>
{figure('13_pathways.png','Top fifteen Hallmark pathways by adjusted P value; the complete tested set is saved.')}
{table(paths[['pathway','NES','pval','padj','size']].head(15))}
</section><section><h2>Sensitivity checks and limitations</h2><p>scDblFinder was run separately for each sample. Predicted doublets were excluded only in a secondary analysis, because these author-filtered data lack unfiltered droplets and the predictions are imperfect.</p>{table(doublets)}
<p>The sensitivity model retains {sensitivity['donor_pairs']} donor pairs. {sensitivity['significant_both']:,} shared genes pass FDR &lt; 0.05 in both analyses. Inspect individual effects and complete sensitivity tables before choosing any gene for follow-up.</p>
<h3>Leaving out one donor pair at a time</h3><p>A post-hoc robustness check, prompted by donor heterogeneity and the quality review, repeated the paired model ten times, each with nine donor pairs. Log2 fold-change correlations with the primary model ranged from {loo.logFC_spearman.min():.3f} to {loo.logFC_spearman.max():.3f}. Direction agreement among shared primary genes with FDR &lt; .05 and |logFC| ≥ 1 ranged from {100*loo.strong_direction_agreement.min():.1f}% to {100*loo.strong_direction_agreement.max():.1f}%. These are stability measures, not independent validation or proof of subtype-specific regulation.</p>{table(loo)}
<ul><li>Ten donor pairs provide limited population coverage; there is no independent validation cohort.</li><li>Dissociation, capture and prior filtering affect cell proportions.</li><li>Broad myeloid changes can reflect shifts among macrophages, monocytes and other subtypes.</li><li>Published annotation supplies the biological reference; marker review is not a blinded independent validation.</li><li>Ambient RNA and unmeasured technical effects remain possible. UMAP does not remove confounding.</li><li>No causal mechanism, treatment recommendation or clinical predictive performance is established.</li></ul>
</section><section><h2>Reproduce and learn</h2><p>The package contains the analysis plan, source receipts, cohort manifests, R/Python scripts, figures, result tables and software session information. Large raw matrices, serialized models and the R installation stay outside the review ZIP. See README.md for execution order and Learning_Guide.md for interview practice.</p>
<p>Data: <a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE131907">GSE131907</a> · Original study: <a href="https://doi.org/10.1038/s41467-020-16164-1">Kim et al., Nature Communications (2020)</a> · <a href="https://satijalab.org/seurat/">Seurat</a> · <a href="https://bioconductor.org/packages/edgeR/">edgeR</a> · <a href="https://bioconductor.org/packages/scDblFinder/">scDblFinder</a></p></section></main>'''
css='''*{box-sizing:border-box}body{margin:0;background:#f3f5f8;color:#182c40;font:16px/1.65 system-ui,sans-serif}header{padding:64px max(5vw,24px);background:#16344c;color:white}.eyebrow{font-size:12px;letter-spacing:2px;color:#9dd5d6}h1{font-size:clamp(34px,5vw,58px);line-height:1.12;max-width:1000px;margin:20px 0}.subtitle{font-size:21px;max-width:900px}main{max-width:1250px;margin:auto;padding:30px 22px}section{background:white;padding:30px;margin-bottom:24px;border-radius:12px}h2{font-size:29px;line-height:1.2}h3{font-size:21px}a{color:#186c88}figure{margin:30px 0}img{width:100%;height:auto}figcaption{font-size:14px;color:#526579;padding:8px 0}.cards{display:grid;grid-template-columns:repeat(4,1fr);gap:20px;background:transparent;padding:0}.cards article{background:white;border-top:4px solid #369394;padding:24px;border-radius:10px}.cards strong{display:block;font-size:33px}.cards span{font-size:14px;color:#526579}.note{border-left:4px solid #bf9149;background:#fff8ec;padding:20px}.table{overflow:auto}table{border-collapse:collapse;width:100%;font-size:13px}th,td{text-align:left;padding:9px;border-bottom:1px solid #e0e7ed}th{background:#edf3f6;white-space:nowrap}code{background:#edf3f6;padding:3px 6px}@media(max-width:700px){.cards{grid-template-columns:repeat(2,1fr)}section{padding:18px}.cards strong{font-size:26px}}'''
(ROOT/'Research_Report.html').write_text('<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Project 3 — Single-cell lung cancer</title><style>'+css+'</style></head><body>'+body+'</body></html>',encoding='utf-8')
receipts={'hallmark_2020.gmt':{'source':'https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=MSigDB_Hallmark_2020','sha256':hashlib.sha256((ROOT/'metadata/hallmark_2020.gmt').read_bytes()).hexdigest(),'provenance':'Exact saved Hallmark snapshot reused from Project 1'}}
(ROOT/'metadata/pathway_source.json').write_text(json.dumps(receipts,indent=2))
checks={str(p.relative_to(ROOT)).replace('\\','/'):hashlib.sha256(p.read_bytes()).hexdigest() for folder in ('scripts','metadata','figures') for p in sorted((ROOT/folder).glob('*')) if p.is_file()}
(ROOT/'results/artifact_checksums.json').write_text(json.dumps(checks,indent=2))
zip_path=ROOT.parent/'Project_3_Single_Cell_Lung_Review.zip'
with zipfile.ZipFile(zip_path,'w',zipfile.ZIP_DEFLATED) as z:
    for p in ROOT.rglob('*'):
        if p.is_file() and 'data' not in p.relative_to(ROOT).parts and p.suffix!='.rds':
            z.write(p,Path('single-cell-lung')/p.relative_to(ROOT))
with zipfile.ZipFile(zip_path) as z: assert z.testzip() is None
print(json.dumps({'report':str(ROOT/'Research_Report.html'),'review_package':str(zip_path),'checks_passed':True,**summary},indent=2))
