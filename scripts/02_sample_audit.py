from pathlib import Path
import json
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
META=ROOT/'metadata'
cells=pd.read_csv(ROOT/'data/GSE131907_Lung_Cancer_cell_annotation.txt.gz',sep='\t')
samples=pd.read_csv(META/'FeatureSummary.csv',header=2).dropna(subset=['Samples'])
samples=samples.rename(columns={'Samples':'sample_id','Patient id':'donor_id','Tissue origins':'condition','No. of single-cells':'published_cells'})
assert samples.sample_id.is_unique and cells.Index.is_unique
counts=cells.groupby('Sample').size()
samples['observed_cells']=samples.sample_id.map(counts)
assert samples.observed_cells.notna().all()
assert (samples.observed_cells==samples.published_cells).all()
assert set(cells.Sample)==set(samples.sample_id)
origin=cells.groupby('Sample').Sample_Origin.agg(lambda x:','.join(sorted(x.unique())))
assert (samples.sample_id.map(origin)==samples.condition).all()
samples[['sample_id','donor_id','condition','published_cells','observed_cells']].to_csv(META/'sample_inventory.csv',index=False)
lung=samples[samples.condition.isin(['nLung','tLung'])]
table=pd.crosstab(lung.donor_id,lung.condition)
paired=table.index[(table.get('nLung',0)==1)&(table.get('tLung',0)==1)]
chosen=lung[lung.donor_id.isin(paired)][['sample_id','donor_id','condition','observed_cells']].sort_values(['donor_id','condition'])
chosen.to_csv(META/'selected_samples.csv',index=False)
assert len(chosen)==2*len(paired)
selected_cells=cells[cells.Sample.isin(chosen.sample_id)]
selected_cells.to_csv(META/'selected_cell_annotations.csv.gz',index=False,compression='gzip')
composition=pd.crosstab(selected_cells.Sample,selected_cells.Cell_type)
composition.to_csv(META/'published_label_counts_by_sample.csv')
summary={'accession':'GSE131907','full_cells':len(cells),'full_samples':len(samples),'full_donors':int(samples.donor_id.nunique()),
         'paired_donors':len(paired),'selected_samples':len(chosen),'selected_cells':len(selected_cells),
         'selection':'All donors with exactly one nLung and one tLung sample in published metadata',
         'cell_counts_match_published_summary':True,'cell_identifiers_unique':True,
         'labels':'Published author labels; not new independently inferred annotations'}
(META/'starting_point_summary.json').write_text(json.dumps(summary,indent=2))
print(json.dumps(summary,indent=2))
print(chosen.to_string(index=False))
