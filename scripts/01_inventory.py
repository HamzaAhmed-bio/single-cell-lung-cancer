"""Download and audit public study metadata; no expression analysis is run."""
from pathlib import Path
from datetime import datetime, timezone
import urllib.request
import hashlib
import json
import pandas as pd
import io
import zipfile

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'data'
META=ROOT/'metadata'
BASE='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE131nnn/GSE131907/suppl/'
FILES=['GSE131907_Lung_Cancer_cell_annotation.txt.gz','GSE131907_Lung_Cancer_Feature_Summary.xlsx']

def main():
    DATA.mkdir(parents=True,exist_ok=True); META.mkdir(exist_ok=True)
    receipts=[]
    for name in FILES:
        path=DATA/name
        if not path.exists():
            with urllib.request.urlopen(BASE+name,timeout=90) as response:
                path.write_bytes(response.read())
        with path.open('rb') as f: digest=hashlib.file_digest(f,'sha256').hexdigest()
        receipts.append({'file':name,'url':BASE+name,'bytes':path.stat().st_size,'sha256':digest})
    (META/'source_receipt.json').write_text(json.dumps({'retrieved_utc':datetime.now(timezone.utc).isoformat(),'files':receipts},indent=2))
    annotations=pd.read_csv(DATA/FILES[0],sep='\t')
    print('Annotation dimensions:',annotations.shape)
    print('Annotation columns:',annotations.columns.tolist())
    print(annotations.head(3).to_string(index=False))
    # The source contains malformed custom document properties. Ignore only that
    # non-tabular ZIP member in memory; preserve all original downloaded bytes.
    clean=io.BytesIO()
    with zipfile.ZipFile(DATA/FILES[1]) as source, zipfile.ZipFile(clean,'w') as target:
        for item in source.infolist():
            if item.filename != 'docProps/custom.xml': target.writestr(item,source.read(item.filename))
    clean.seek(0)
    book=pd.ExcelFile(clean)
    print('Workbook sheets:',book.sheet_names)
    for sheet in book.sheet_names:
        frame=pd.read_excel(book,sheet_name=sheet)
        frame.to_csv(META/(sheet.replace('/','_')+'.csv'),index=False)
        print(sheet,frame.shape,frame.columns.tolist())
        print(frame.head(5).to_string(index=False))

if __name__=='__main__': main()
