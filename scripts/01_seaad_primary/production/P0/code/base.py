from pathlib import Path as P
import pandas as pd,numpy as np,duckdb,hashlib
R=P('results'); Q=P('private');H=P('../v0.5_methods_audit');S=H/'source_data'; T=H/'Phase1'
D='Donor ID'; B='Brain Region';N='Number of nuclei'; K=[D,B,'cell']
cls=['Ast','Exc','Inh','Oli','Opc'];regions=['AnG','DFC','HIP','LEC','MEC','MTG'];core=['DFC','MEC','MTG']
axes=['CPS_Global_ABeta','CPS_Global_pTau']
def tab(p):return pd.read_table(p,keep_default_na=False,na_values=['NA'],float_precision='round_trip')
def put(x,f):x.to_csv(R/(f+'.tsv'),sep='\t',index=False,na_rep='NA',float_format='%.12g')
def read(n):return duckdb.read_parquet('../../N01/local/derived/'+n+'.parquet',file_row_number=True).order('file_row_number').df().drop(columns='file_row_number')
def data():
 z=read('supertype_counts')
 z.loc[z.Subclass=='OPC','cell']='Opc'
 z.loc[(z.Subclass=='Immune')&z.Supertype.str.startswith('Micro-PVM_'),'cell']='MicroPVM'
 z['multi']=z.total_counts*(z.library_prep=='10xMultiome;GEX');z['ht']=z.total_counts*(z.library_prep=='10xV3.1_HT')
 z=z[z.cell.isin(cls+['MicroPVM'])&z[B].isin(regions)]
 l=z.groupby(K)[[N,'total_counts','multi','ht']].sum().reset_index()
 l=l[(l[N]>=50)&(l.total_counts>0)].reset_index(drop=True);l['ix']=l.index
 for k in ['multi','ht']:l[k]/=l.total_counts
 m=read('donor_covariates').merge(read('global_scores'),on=D).sort_values(D).reset_index(drop=True)
 m['id']=m.index
 for k in axes:m[k]=(m[k]-m[k].mean())/m[k].std()
 m['SA']=(m['Severely Affected Donor']=='Y').astype(int)
 m['sex']=(m.donor_sex=='Male').astype(int)
 m['age']=m.donor_age_value.astype(float);m['pmi']=m.PMI.astype(float);m['ph']=pd.to_numeric(m['Brain pH'],errors='coerce')
 assert m.sex.nunique()==2 and m.SA.sum()==11
 l=l.merge(m,on=D,validate='m:1').rename(columns={B:'region','total_counts':'lib',N:'nuc'})
 for c in cls:
  y=z[z.cell==c];a=y.pivot_table(index=[D,B],columns='Supertype',values=N,aggfunc='sum',fill_value=0)
  a=a.div(a.sum(axis=1),axis=0);a.index.names=[D,'region']
  j=l.cell==c;f=a.reindex(pd.MultiIndex.from_frame(l.loc[j,[D,'region']])).to_numpy()
  u,sv,_=np.linalg.svd(f-f.mean(0),full_matrices=False)
  for h in range(3):l.loc[j,'pc'+str(h+1)]=u[:,h]*sv[h]
 l=l[l.cell.isin(cls)].copy()
 return l,m,z
def inp():
 a=tab(S/'deep.tsv.gz');a=a[(a.family=='main')&(a.ld_support==a.ld_actual)].copy().reset_index(drop=True)
 assert len(a)==2821
 a['event']=a[['M3_beta','M4_beta']].abs().min(axis=1)<.7*a.M1_beta.abs()
 a['key']=[hashlib.sha256(('|'.join(t)+'|v06').encode()).hexdigest() for t in a[['gene','cell','axis']].values]
 a['panel']=a.groupby(['cell','axis','event']).key.rank()<=6
 a['panel']|=a.gene.isin(['ELAVL4','ENTPD1','FSD1'])
 return a
def counts(a):
 gm=tab(T/'results/gene_manifest.tsv').set_index('gene').column.to_dict()
 return np.column_stack([np.load(T/'inputs/cache'/(gm[g]+'.npy')) for g in a.gene]).astype(float)
def masks(l):
 pool=np.zeros((84,5),bool);keep=pool.copy()
 for i,c in enumerate(cls):
  d=l[l.cell==c];pool[d.id.unique(),i]=1
  j=d[d.region.isin(core)].groupby('id').size();keep[j[j==3].index,i]=1
 allx=[keep.copy()];rng=np.random.default_rng(6122601)
 for _ in range(999):
  ix=np.arange(84)
  for row in np.unique(pool,axis=0):
   j=np.flatnonzero((pool==row).all(1));ix[j]=rng.permutation(j)
  allx.append(keep[ix])
 return pool,np.array(allx)
def design(d,ax):
 reg=pd.get_dummies(d.region,drop_first=True,dtype=float)
 return np.column_stack([np.ones(len(d)),d[ax],(d.age-88)/8,d.sex,(d.pmi-7)/4,reg,d.multi-d.groupby('region').multi.transform('mean')])
if __name__=='__main__':
 l,m,z=data();a=inp();p,k=masks(l);print(p.sum(0),k[0].sum(0),m.ph.isna().sum(),a.panel.sum())
 y=counts(a);assert a.event.sum()==467
 assert all(np.allclose(np.median(y[l.loc[l.cell==c,'ix']][:,a.cell==c],axis=0),a.loc[a.cell==c,'median_umi']) for c in cls)
 np.save(Q/'mask',k);put(a[['gene','cell','axis','event','panel','key']],'locked')
 print(l.groupby(['cell']).size(),m.donor_sex.unique(),len(y))
 for c in cls:
  for ax in axes:
   for j in [1,2]:
    d=l[(l.cell==c)&(l.region.isin(core) if j==2 else True)]
    x=design(d,ax);q=a[(a.cell==c)&(a.axis==ax)&a[f'M{j}_beta'].notna()]
    np.savez(Q/f'{c}_{ax}_{j}',x=x,id=d.id.values,y=y[d.ix][:,q.index].T,off=np.log(d.lib.values),idx=q.index.to_numpy(),pars=q[[f'M{j}_beta',f'M{j}_phi',f'M{j}_sigma']].values)
