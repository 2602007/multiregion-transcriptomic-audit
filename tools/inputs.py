"""Derive admission joins from public series matrix headers and the corresponding published worksheets."""
import csv, gzip, json, hashlib, os, shutil, sys
from pathlib import Path as P
from collections import defaultdict
import pandas as pd
src=P(os.environ['DATA_DIR'])
repo=P(os.environ['LOCAL_REFERENCE_DIR'])
dst=P('admission')
for k in ['private','results','geo-files','papers']: (dst/k).mkdir(parents=True,exist_ok=True)
def link(name,sha):
 p=src/name
 if not p.is_file():raise SystemExit('Missing source '+str(p)+' (docs/INPUTS.md)')
 with p.open('rb') as f:
  if hashlib.file_digest(f,'sha256').hexdigest()!=sha: raise SystemExit('Source fingerprint mismatch '+name)
 (dst/name).symlink_to(p.resolve())
def parse(path):
 data=defaultdict(list)
 with gzip.open(path,'rt') as f:
  for line in f:
   if line.startswith('!series_matrix_table_begin'):break
   if line.startswith('!Sample_'):
    k,*row=next(csv.reader([line],delimiter='\t'))
    data[k[8:]].append(row)
 for i,g in enumerate(data['geo_accession'][0]):
  items=[r[i].split(': ',1) for r in data['characteristics_ch1'] if r[i]]
  assert all(len(j)==2 for j in items)
  files=[v[0][i] for k,v in data.items() if k.startswith('supplementary_file')]
  yield dict(accession=g,title=data['title'][0][i],platform_id=data['platform_id'][0][i],
             supplementary_files=files,characteristics=[dict(tag=k,value=v) for k,v in items])
which=sys.argv[1]
for row in csv.DictReader(open(repo/'manifests/external_sources.tsv'),delimiter='\t'):
 name=row['file']
 if name.startswith(('geo-files/','papers/')) and 'family.soft' not in name and (('84422' in name or '13073' in name)==(which=='msbb')):
  link(name,row['sha256'])
for k in ['panel3914','MSBB_probe_map','MSBB_reconciliation']:
 if which=='madrc' and k!='panel3914':continue
 src_table=repo/'examples'/(k+'.tsv')
 expected=next(r['sha256'] for r in csv.DictReader(open(repo/'manifests/external_sources.tsv'),delimiter='\t') if r['file']=='results/'+k+'.tsv')
 if hashlib.sha256(src_table.read_bytes()).hexdigest()!=expected:raise SystemExit('Local table fingerprint mismatch')
 shutil.copy(src_table,dst/'results')
samples=sorted([s for p in (dst/'geo-files').glob('*matrix*.gz') for s in parse(p)],key=lambda s:s['accession'])
assert len(samples)==len(set(s['accession'] for s in samples))==(2004 if which=='msbb' else 146)
acc='GSE84422' if which=='msbb' else 'GSE268599'
json.dump({'records':[{'accession':acc,'samples':samples}]},open(dst/'private/series.json','w'))
df=pd.DataFrame([dict(gsm=s['accession'],title=s['title'],gpl=s['platform_id'],sample=P(s['supplementary_files'][0]).name.split('_')[1],**{x['tag']:x['value'] for x in s['characteristics']}) for s in samples])
if which=='msbb':
 keys=['subject id','age','Sex','race','postmortem interval minutes','ph','clinical dementia rating','braak neurofibrillary tangle score','neuropathological category','average neuritic plaque density','sum of cerad rating scores in multiple brain regions','sum of neurofibrillary tangles density in multiple brain regions','brain region','tissue']
 df=df[['gsm','title','gpl','sample']+keys].rename(columns=dict(zip(keys,'id age sex race pmi_min ph CDR Braak category plaque_mean cerad_sum nft_sum region tissue'.split())))
 df['Braak_valid']=df.Braak.where(df.Braak.isin(list('0123456')))
 assert df.id.nunique()==118 and not df.duplicated(['id','region','gpl']).any()
else:
 wb=next((dst/'papers').glob('41593*.xlsx'))
 x=df.merge(pd.read_excel(wb,sheet_name=1),left_on='sample',right_on='SampleName',validate='1:1').merge(pd.read_excel(wb),on='Donor.ID',validate='m:1')
 assert len(x)==146 and (x.region==x.tissue).all()
 x['same_sex']=x.Sex_x.str.upper().str[0].eq(x.Sex_y);x['same_age']=x.age.eq(x.Age.astype(str))
 x['dup_qc']=x.duplicated(['Donor.ID','region'],False);x['clean']=x.same_sex&x.same_age
 x['RIN_numeric']=pd.to_numeric(x.RIN,errors='coerce')
 assert x.loc[~x.clean,'gsm'].tolist()==['GSM8295050']
 df=x.sort_values("sample")[['gsm','title','isolate','region','SampleName','Donor.ID','age','Age','Sex_x','Sex_y','same_age','same_sex','dup_qc','clean','RIN_numeric','Number_of_astrocytes','Braak','CERAD','Pathology Stage']]
 if '--matrices' in sys.argv:
  members=pd.read_table(repo/'records/ext/results/MADRC_members.tsv.gz')
  assert len(members)==438
  for j in members.itertuples():
   assert P(j.file).name==j.file
   link('geo-files/'+j.file,j.sha256)
df.to_csv(dst/'private'/(acc+'_linkage.tsv'),sep='\t',index=False,na_rep='NA')
print('PASS',acc,'public metadata reconstruction',len(df))
with (dst/'private'/(acc+'_linkage.tsv')).open('rb') as f:
 target=next(r['sha256'] for r in csv.DictReader(open(repo/'manifests/external_sources.tsv'),delimiter='\t') if r['file']=='private/'+acc+'_linkage.tsv')
 if hashlib.file_digest(f,'sha256').hexdigest()!=target:raise SystemExit('Derived linkage does not match frozen source')
print('PASS linkage SHA256',target)
