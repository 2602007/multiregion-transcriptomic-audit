from base import *
from urllib.parse import quote
l,m,z=data(); a=inp();gm=tab(T/'results/gene_manifest.tsv')
z=read('supertype_counts')
z.loc[z.Subclass=='OPC','cell']='Opc'
z.loc[(z.Subclass=='Immune')&z.Supertype.str.startswith('Micro-PVM_'),'cell']='MicroPVM'
zz=z[z.cell.isin(cls+['MicroPVM'])&z[B].isin(regions)]
base=zz.groupby(K)[[N,'total_counts']].sum().reset_index()
base=base[(base[N]>=50)&(base.total_counts>0)].reset_index(drop=True)
ix=z.merge(base[K].assign(ix=np.arange(1,len(base)+1)),on=K,how='left').ix.fillna(0).values.astype(int)
v=zz[(zz.library_prep=='10xV3.1')&zz[B].isin(core)&zz.cell.isin(cls)]
d=v.groupby(K)[[N,'total_counts']].sum().reset_index()
d=d[(d[N]>=50)&(d.total_counts>0)].reset_index(drop=True)
col=z.merge(d[K].assign(i=np.arange(1,len(d)+1)),on=K,how='left').i.fillna(0).values.astype(int)
col[z.library_prep!='10xV3.1']=0
d=d.merge(m,on=D,validate='m:1').rename(columns={B:'region','total_counts':'lib',N:'nuc'})
target=set(a[a.panel].gene)
log=[];counts0={};paths=gm.set_index('gene')
def extract(g):
 t=paths.loc[g];f=T/t.source
 if not f.is_file():
  f=P('../../N01/local/counts_by_gene')/('gene='+t.column)/'data.parquet'
 assert f.is_file(),str(f)
 assert hashlib.sha256(f.read_bytes()).hexdigest()==t.sha256,g
 y=duckdb.read_parquet(str(f),hive_partitioning=False,file_row_number=True).order('file_row_number').df()
 assert y.sample_id.equals(z.sample_id)
 c=y.summed_counts.values
 assert np.array_equal(np.bincount(ix,weights=c)[1:],np.load(T/'inputs/cache'/(t.column+'.npy'))),g
 if g in target: counts0[g]=np.bincount(col,weights=c)[1:]
 log.append([g,t.column,t.sha256,len(y),len(base),g in target])
for g in sorted(target):extract(g)
for c in cls:
 j=d.cell==c
 sub=a[(a.cell==c)&a.panel]
 r=d.loc[j,['id','region','lib','age','sex','pmi','nuc',*axes]].copy()
 r['multi']=0.
 for h,g in sub.gene.items():r['g'+str(h)]=counts0[g][j]
 r.to_csv(Q/(c+'_gex.tsv'),index=False,sep='\t')
print('pure prepared',len(log),flush=True)
for g in sorted(set(gm.gene)-target):
 extract(g)
 if len(log)%500==0:print(len(log),flush=True)
put(pd.DataFrame(log,columns=['gene','column','sha256','source_rows','rows','panel']),'raw_verified')
