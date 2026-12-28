"""Optional preparation from 2026 viewer parquet. No model estimation, download or new gene selection."""
import os,hashlib,duckdb
import numpy as np,pandas as pd
from pathlib import Path as P
root=P(os.environ['DATA_DIR'])/'seaad'
meta=root/'metadata'
con=duckdb.connect(config={'threads':2})
def check(p,h):
 with p.open('rb') as f:
  if hashlib.file_digest(f,'sha256').hexdigest()!=h:raise ValueError('Source mismatch '+str(p))
def read(p):
 return con.read_parquet(str(p),file_row_number=True,hive_partitioning=False).order('file_row_number').df().drop(columns='file_row_number')
for line in (P(os.environ['LOCAL_REFERENCE_DIR'])/'manifests/seaad.sha256').read_text().splitlines():
 h,n=line.split('  ',1);check(root/n,h)
D='Donor ID';B='Brain Region';N='Number of nuclei'
axes=['CPS_Global_ABeta','CPS_Global_pTau']
m=pd.read_csv(meta/'global_cps_multiregion.csv').rename(columns={'donor_id':D})
m=m.merge(pd.read_csv(root/'donor.csv',usecols=['donor_label','donor_sex','donor_age_value','PMI']),left_on=D,right_on='donor_label',validate='1:1').sort_values(D).reset_index(drop=True)
assert len(m)==84
m['id']=m.index;m['age']=m.donor_age_value.astype(float);m['pmi']=m.PMI.astype(float)
m['sex']=(m.donor_sex=='Male').astype(int)
for k in axes:m[k]=(m[k]-m[k].mean())/m[k].std()
z=read(meta/'obs_metadata.parquet')
s=pd.read_csv(meta/'CPM_scaling.csv',float_precision='round_trip')
assert len(z)==117743 and z.sample_id.equals(s.row_label) and z.sample_id.is_unique
z['lib']=s.total_counts.astype('int64')
z['multi']=z.lib*(z.library_prep=='10xMultiome;GEX')
z['cell']=z.Class.map({'Neuronal: Glutamatergic':'Exc','Neuronal: GABAergic':'Inh'}).fillna(z.Subclass.map({'Astrocyte':'Ast','Oligodendrocyte':'Oli','OPC':'Opc'}))
z.loc[(z.Subclass=='Immune')&z.Supertype.str.startswith('Micro-PVM_'),'cell']='MicroPVM'
key=[D,B,'cell'];sel=z[B].isin(['AnG','DFC','HIP','LEC','MEC','MTG'])
rows=z[sel].groupby(key,observed=True)[[N,'lib','multi']].sum().reset_index()
rows=rows[(rows[N]>=50)&(rows.lib>0)].sort_values(key).reset_index(drop=True)
rows['multi']/=rows.lib
ix=z[key].merge(rows[key].assign(idx=np.arange(len(rows))+1),on=key,how='left',sort=False,validate='m:1').idx.fillna(0).to_numpy(dtype=int)
rows=rows.merge(m,on=D,validate='m:1').rename(columns={N:'nuc',B:'region'})
manifest=pd.read_table('sea/source_data/V5_gene_manifest.tsv',keep_default_na=False)
assert len(manifest)==manifest.gene.nunique()==3914
ref=pd.read_table('ref/gene_filter.tsv',keep_default_na=False)
Y=np.empty((len(rows),3914),dtype=np.int64)
# Compare row IDs inside DuckDB, retaining the original physical row order.
con.register("expected",pd.DataFrame({'i':np.arange(len(z)),'sid':z.sample_id}))
for j,v in enumerate(manifest.itertuples()):
 assert P(v.column).name==v.column
 f=root/'counts_by_gene'/('gene='+v.column)/'data.parquet';check(f,v.sha256)
 t=con.execute("""SELECT p.summed_counts,(p.sample_id=e.sid) ok FROM read_parquet(?,file_row_number=true,hive_partitioning=false) p JOIN expected e ON p.file_row_number=e.i ORDER BY e.i""",[str(f)]).fetchnumpy()
 y=t['summed_counts'];assert len(y)==len(ix) and t['ok'].all() and np.all(y>=0) and np.all(y==np.floor(y)) and np.all(y<=z.lib.to_numpy())
 Y[:,j]=np.bincount(ix,weights=y,minlength=len(rows)+1)[1:]
 if j%250==0:print('Prepared',j+1,'of 3914',flush=True)
out=P('dl/inputs')
for c in ['Ast','Exc','Inh','Oli','Opc']:
 d=rows.loc[rows.cell==c,['id','region','lib','age','sex','pmi','multi','nuc']+axes].copy()
 y=pd.DataFrame(Y[d.index],columns=manifest.gene)
 keep=(y.median()>=5)&((y.groupby(d.id.to_numpy()).sum()>0).mean()>=.20)
 assert set(y.columns[keep])==set(ref.loc[(ref.cell==c)&ref.eligible,'gene'])
 d['key']=['k%03d'%i for i in range(len(d))]
 d.to_csv(out/(c+'.tsv'),sep='\t',index=False,float_format='%.17g')
 y.index=d.key;y.loc[:,keep].T.to_csv(out/(c+'_Y.tsv'),sep='\t',index_label='gene')
print('PASS 3914 parquet checksums, sample order and locked eligibility')
