"""Stream the official text counts, retaining only the prespecified paired cohort."""
from pathlib import Path
import gzip, hashlib, json, urllib.request, time
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmwrite

ROOT=Path(__file__).resolve().parents[1]
name='GSE131907_Lung_Cancer_raw_UMI_matrix.txt.gz'
url='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE131nnn/GSE131907/suppl/'+name
path=ROOT/'data'/name
if not path.exists():
    print('Downloading official text matrix',flush=True)
    urllib.request.urlretrieve(url,path.with_suffix('.partial'))
    path.with_suffix('.partial').rename(path)
receipt={'url':url,'bytes':path.stat().st_size,'sha256':hashlib.file_digest(path.open('rb'),'sha256').hexdigest()}
(ROOT/'metadata/count_source.json').write_text(json.dumps(receipt,indent=2))
selected=pd.read_csv(ROOT/'metadata/selected_cell_annotations.csv.gz')
selected_ids=set(selected['Index'])
genes=[]; rows=[]; cols=[]; values=[]
with gzip.open(path,'rt') as f:
    header=f.readline().rstrip('\n').split('\t')
    header=[x.strip('"\r') for x in header]
    # R write.table may leave a blank leading field or omit its row-name heading.
    if header[0] not in selected_ids and (header[0]=='' or header[0] in ('Gene','gene','Index')):
        header=header[1:]
    positions=np.array([i for i,x in enumerate(header) if x in selected_ids])
    ids=[header[i] for i in positions]
    assert len(ids)==len(selected_ids) and len(set(ids))==len(ids),(len(ids),len(selected_ids),header[:3])
    for j,line in enumerate(f):
        gene,counts=line.rstrip('\n').split('\t',1)
        arr=np.fromstring(counts,sep='\t',dtype=np.int32)
        assert arr.size==len(header),(j,arr.size,len(header))
        arr=arr[positions]
        assert arr.min()>=0
        nz=np.flatnonzero(arr)
        rows.append(np.full(len(nz),j,dtype=np.int32)); cols.append(nz.astype(np.int32)); values.append(arr[nz])
        genes.append(gene.strip('"'))
        if j%2000==0: print('Genes processed:',j,flush=True)
assert len(set(genes))==len(genes)
matrix=sparse.coo_matrix((np.concatenate(values),(np.concatenate(rows),np.concatenate(cols))),shape=(len(genes),len(ids)))
out=ROOT/'data/paired_counts'; out.mkdir(exist_ok=True)
with gzip.open(out/'matrix.mtx.gz','wb',compresslevel=1) as stream: mmwrite(stream,matrix)
pd.Series(genes).to_csv(out/'genes.tsv',index=False,header=False,sep='\t')
pd.Series(ids).to_csv(out/'barcodes.tsv',index=False,header=False,sep='\t')
(ROOT/'metadata/count_validation.json').write_text(json.dumps({'genes':len(genes),'cells':len(ids),'nonzero_entries':matrix.nnz,'total_umi':int(matrix.sum()),'all_selected_cells_matched':True},indent=2))
print('Validated paired sparse counts:',matrix.shape,matrix.nnz,flush=True)
