"""Restore version-checked public inputs listed in the transfer source manifest.

Existing files are checked rather than overwritten. Changed upstream files fail
the recorded checksum instead of silently changing a frozen analysis.
"""
import argparse
import csv
import hashlib
import json
import shutil
import subprocess
import urllib.request
from common import ROOT


def digest(path, record):
    if record.get('json_projection'):
        obj=json.loads(path.read_text())
        value={key:obj[key] for key in record['json_projection']}
        if 'dataset_patient' in value:
            value['dataset_patient']=sorted(value['dataset_patient'],key=lambda r:r['patient'])
        return hashlib.sha256(json.dumps(value,sort_keys=True,separators=(',',':')).encode()).hexdigest()
    if record.get('tsv_sort_key'):
        with path.open() as f:rows=list(csv.DictReader(f,delimiter='\t'))
        rows.sort(key=lambda r:r[record['tsv_sort_key']])
        return hashlib.sha256(json.dumps(rows,sort_keys=True,separators=(',',':')).encode()).hexdigest()
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(1 << 20),b''):h.update(b)
    return h.hexdigest()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check-only',action='store_true')
    args=parser.parse_args()
    manifest=json.loads((ROOT/'config/source_manifest_v1.json').read_text())
    records=manifest['files']
    for record in records:
        path=ROOT/record['path']
        if not path.exists():
            if args.check_only:raise FileNotFoundError(path)
            path.parent.mkdir(parents=True,exist_ok=True)
            temp=path.with_suffix(path.suffix+'.part')
            print('Download',record['path'],flush=True)
            with urllib.request.urlopen(record['url'],timeout=120) as response,temp.open('wb') as out:
                shutil.copyfileobj(response,out,1 << 20)
            if digest(temp,record)!=record['validation_sha256']:
                raise ValueError(f"Upstream checksum changed for {path.name}; review provenance before replacing the frozen snapshot")
            temp.replace(path)
        if digest(path,record)!=record['validation_sha256']:
            raise ValueError(f'Local source checksum mismatch: {path}')
        print('Verified',record['path'],flush=True)
    # Base R can read the published .RData object without extra R packages.
    source=ROOT/'data/raw/gide/Gide_data_PASS_ON.RData'
    dest=ROOT/'data/raw/gide/pass_on_clinical_export.tsv'
    rscript=shutil.which('Rscript')
    if not dest.exists():
        if args.check_only:raise FileNotFoundError(dest)
        if not rscript:raise RuntimeError('Install base R to export the published Gide clinical object')
        code='a<-commandArgs(TRUE);e<-new.env();load(a[1],envir=e);write.table(e$Gide_data$Samples,a[2],sep="\\t",quote=FALSE,row.names=TRUE,col.names=NA)'
        subprocess.run([rscript,'-e',code,str(source),str(dest)],check=True)
    for record in manifest.get('derived_files',[]):
        if digest(ROOT/record['path'],{}) != record['sha256']:
            raise ValueError(f"Derived clinical export mismatch: {record['path']}")
    print('Public source checks complete.')


if __name__=='__main__':main()
