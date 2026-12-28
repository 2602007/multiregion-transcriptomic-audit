"""Print reproducible input URLs, never download unless --fetch is specified."""
from pathlib import Path as P
import csv,gzip,sys,hashlib,tempfile,argparse,os,shutil
from urllib.parse import quote
from urllib.request import urlopen

a=argparse.ArgumentParser(description=__doc__)
a.add_argument('cohort',choices=['seaad','msbb','madrc','matrices'])
a.add_argument('--fetch',type=P,help='New or resumable destination. Existing files must match.')
a.add_argument('--reference-dir',type=P,required=True)
args=a.parse_args()
repo=args.reference_dir.resolve()
def digest(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def emit(name,url,h):
 assert '..' not in P(name).parts and not P(name).is_absolute()
 print(name,url,h,sep='\t',flush=True)
 if not args.fetch:return
 p=args.fetch/name;p.parent.mkdir(mode=0o700,parents=True,exist_ok=True)
 if p.exists():
  if digest(p)!=h:raise SystemExit('Refusing to replace '+name)
  return
 with tempfile.NamedTemporaryFile(dir=p.parent,delete=False) as f:
  tmp=P(f.name)
  try:
   with urlopen(url,timeout=180) as src:shutil.copyfileobj(src,f)
   f.flush()
   if digest(tmp)!=h:raise SystemExit('Fingerprint mismatch '+name)
   os.link(tmp,p)
  finally:tmp.unlink(missing_ok=True)
base='https://ftp.ncbi.nlm.nih.gov/geo/'
if args.cohort=='seaad':
 viewer='https://sea-ad-single-cell-profiling.s3.us-west-2.amazonaws.com/Multiregion_2026/viewer/SEAAD_multiregion/'
 for line in (repo/'manifests/seaad.sha256').read_text().splitlines():
  h,k=line.split('  ',1)
  url=viewer+k if k!='donor.csv' else 'https://allen-brain-cell-atlas.s3.us-west-2.amazonaws.com/metadata/SEA-AD-Multiregion-10X/20260711/donor.csv'
  emit('seaad/'+k,url,h)
 with gzip.open(repo/'records/sea/source_data/V5_gene_manifest.tsv.gz','rt') as f:
  for r in csv.DictReader(f,delimiter='\t'):
   k='counts_by_gene/gene='+r['column']+'/data.parquet'
   emit('seaad/'+k,viewer+quote(k,safe='/='),r['sha256'])
elif args.cohort=='matrices':
 with gzip.open(repo/'records/ext/results/MADRC_members.tsv.gz','rt') as f:
  for r in csv.DictReader(f,delimiter='\t'):
   k=r['file'];g=k.split('_')[0]
   emit('geo-files/'+k,base+'samples/'+g[:-3]+'nnn/'+g+'/suppl/'+k,r['sha256'])
else:
 for r in csv.DictReader(open(repo/'manifests/external_sources.tsv'),delimiter='\t'):
  path=r['file'];k=P(path).name
  if not path.startswith(('geo-files/','papers/')) or 'family.soft' in k:continue
  ms='84422' in k or k.startswith('13073')
  if ms!=(args.cohort=='msbb'):continue
  if k.endswith('xlsx'):
   doi='10.1186%2Fs13073-016-0355-3' if ms else '10.1038%2Fs41593-024-01791-4'
   url='https://static-content.springer-cdn.net/esm/art%3A'+doi+'/MediaObjects/'+k
  else:
   acc='GSE84422' if ms else 'GSE268599'
   url=base+'series/'+acc[:-3]+'nnn/'+acc+('/matrix/' if 'matrix' in k else '/suppl/')+('filelist.txt' if k.endswith('_filelist.txt') else k)
  emit(path,url,r['sha256'])
