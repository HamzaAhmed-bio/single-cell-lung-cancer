"""Independently reconcile manifests, denominators, tests and delivered artifacts."""
from pathlib import Path
import itertools, json, re, zipfile, sys
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

root=Path(__file__).resolve().parents[1]; r=root/'results'
checks=[]
def check(condition,label):
    assert condition,label
    checks.append(label)
meta=pd.read_csv(r/'cell_manifest.csv.gz')
kept=meta[meta.keep]
samples=pd.read_csv(root/'metadata/selected_samples.csv')
check(meta.Index.is_unique and len(meta)==80576,'Unique selected cell manifest: 80,576 cells')
check(samples.donor_id.nunique()==10 and len(samples)==20,'Ten donor pairs and twenty samples')
check(samples.groupby('donor_id').condition.agg(set).apply(lambda x:x=={'tLung','nLung'}).all(),'Exact paired tissue design')
emb=pd.read_csv(r/'embedding_metadata.csv.gz')
check(emb.cell_id.is_unique and len(emb)==30000 and set(emb.cell_id)<=set(kept.Index),'Embedding cells are unique retained cells')
check((emb.groupby('Sample').size()==1500).all(),'Exactly 1,500 embedding cells per sample')
umap=[c for c in emb if c.lower().startswith('umap')]
check(len(umap)==2 and np.isfinite(emb[umap].to_numpy()).all(),'UMAP coordinates are finite')
comp=pd.read_csv(r/'cell_composition.csv')
check(np.allclose(comp.groupby('Sample').fraction.sum(),1),'Composition denominators sum to one per sample')
check(int(comp.N.sum())==len(kept),'Composition uses the entire retained cohort')
tests=pd.read_csv(r/'immune_composition_tests.csv')
immune=comp[comp.Cell_type.isin(tests.cell_type)].copy()
immune['f']=immune.N/immune.groupby('Sample').N.transform('sum')
for row in tests.itertuples():
    w=immune[immune.Cell_type==row.cell_type].pivot(index='donor_id',columns='condition',values='f')
    d=(w.tLung-w.nLung).to_numpy()
    null=np.array([np.mean(d*np.array(s)) for s in itertools.product([-1,1],repeat=len(d))])
    p=np.mean(np.abs(null)>=abs(d.mean())-1e-12)
    check(np.isclose(p,row.p_value) and np.isclose(d.mean(),row.mean_difference),f'Independent paired permutation calculation: {row.cell_type}')
check(np.allclose(false_discovery_control(tests.p_value),tests.FDR),'Composition BH correction')
de=pd.read_csv(r/'myeloid_pseudobulk_DE.csv')
check(de.gene.is_unique and len(de)==14065,'Unique tested pseudobulk genes')
check(np.allclose(false_discovery_control(de.PValue),de.FDR,rtol=1e-8,atol=1e-12),'Independent expression BH correction')
pb=pd.read_csv(r/'myeloid_pseudobulk_counts.csv.gz',index_col=0)
my=kept[kept.Cell_type=='Myeloid cells']
check((pb.sum().sort_index().to_numpy()==my.groupby('Sample').nCount_RNA.sum().sort_index().to_numpy()).all(),'Pseudobulk UMI totals match myeloid cell counts')
check((pb.to_numpy()>=0).all() and (pb.to_numpy()%1==0).all(),'Pseudobulk contains nonnegative integer raw counts')
if '--core-only' in sys.argv:
    print(json.dumps({'passed':len(checks),'checks':checks},indent=2))
    sys.exit(0)
doublets=pd.read_csv(r/'doublet_scores.csv.gz')
check(doublets.cell_id.is_unique and set(doublets.cell_id)==set(kept.Index),'One doublet assessment per retained cell')
check(doublets.score.between(0,1).all() and set(doublets.classification)<={'singlet','doublet'},'Valid doublet scores and classes')
paths=pd.read_csv(r/'hallmark_enrichment.csv')
loo=pd.read_csv(r/'leave_one_donor_out.csv')
check(loo.excluded_donor.is_unique and set(loo.excluded_donor)==set(samples.donor_id) and (loo.pairs==9).all(),'Ten leave-one-donor-out models each retain nine pairs')
check(loo.logFC_spearman.between(-1,1).all() and loo.strong_direction_agreement.between(0,1).all(),'Valid donor robustness summary measures')
valid=paths.pval.notna()
check(np.allclose(false_discovery_control(paths.loc[valid,'pval']),paths.loc[valid,'padj'],rtol=1e-8,atol=1e-12),'Pathway BH correction')
report=(root/'Research_Report.html').read_text(encoding='utf-8')
check(len(re.findall('data:image/png;base64,',report))>=12,'Report contains its figure images without external file dependencies')
with zipfile.ZipFile(root.parent/'Project_3_Single_Cell_Lung_Review.zip') as z:
    check(z.testzip() is None,'Review ZIP integrity')
    check(not any('/data/' in n or n.endswith('.rds') for n in z.namelist()),'Review ZIP excludes large raw matrices and serialized models')
(r/'validation.json').write_text(json.dumps({'passed':len(checks),'checks':checks},indent=2))
print(json.dumps({'passed':len(checks),'checks':checks},indent=2))
