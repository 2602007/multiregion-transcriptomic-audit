from common import *
d=src('private/GSE84422_linkage')
assert not d.duplicated(['gpl','id','region']).any()
keys={g:set(zip(k.id,k.region)) for g,k in d.groupby('gpl')}
assert keys['GPL96']==keys['GPL97'] and not keys['GPL96']&keys['GPL570'] and len(keys['GPL96'])==951 and len(keys['GPL570'])==102
z=d.drop_duplicates(['id','region']);assert len(z)==1053 and z.id.nunique()==118
v=pd.crosstab(d.region,d.gpl).join(z.groupby('region').size().rename('tissues')).reset_index()
v['main']=v.GPL96;save(v,'results/platform_audit')
w=pd.read_excel(next((root/'papers').glob('13073*.xlsx')),header=2)
q=z.drop_duplicates('id');j=w.merge(q,left_on='Sampleid',right_on='id',how='outer',indicator=True,validate='one_to_one')
assert len(j)==125 and (j._merge=='left_only').sum()==7
f=j[j._merge=='both'];assert len(f)==118
for a,b in [('Age','age'),('CDR','CDR_y'),('Braak','Braak_y'),('PLQ_Mn','plaque_mean'),('NPrSum','cerad_sum'),('NTrSum','nft_sum'),('PMI','pmi_min'),('pH','ph')]:
 A=f[a if a in f else a+'_x'];B=f[b]
 if a=='Braak':B=B.replace(9,np.nan)
 np.testing.assert_allclose(A,B,equal_nan=True)
zz=j[j._merge=='left_only'].Braak_x.astype(int)
assert sorted(zz)==[0,3,6,6,6,6,6]
save(pd.DataFrame([[k,int(w.Braak.fillna(9).eq(k).sum()),int(q.Braak.eq(k).sum()),int(zz.eq(k).sum())] for k in [*range(7),9]],columns=['Braak_9_is_missing','Table_S1','GEO_ids','S1_only']),'results/Table_S1_reconciliation')
save(src('results/MSBB_reconciliation'),'results/S1_fields')
d=d[d.gpl=='GPL96'].copy().reset_index(drop=True)
d=d.drop(columns=['Braak_valid']);d['Braak']=d.Braak.replace(9,np.nan)
for col in ['age','pmi_min','ph']+axes:
 s=d.drop_duplicates('id')[col];d[col+'_z']=(d[col]-s.mean())/s.std()
save(d,'private/d')
sums=[];ws=[];diag=[]
for dn in 'AB':
 cases=subset(d,dn)
 for name,t in cases.items():
  g=t.groupby('region').size();u=t.drop_duplicates('id')
  sums.append([dn,name,len(t),len(u),sum(t.id.value_counts()>=2),len(g),g.min(),g.max(),u.age.median(),u.nft_sum.median(),u.plaque_mean.median(),(u.Braak==6).sum()])
  assert g.min()>=10 and len(u)>=30 and sum(t.id.value_counts()>=2)>=20
  if name=='M1':
   for reg,n in g.items():ws.append([dn,reg,n,n/len(t),1/len(g),float(reg in core)/3])
  if name=='M3':
   base=cases['M1'].drop_duplicates('id')
   for col in ['age','pmi_min','ph','nft_sum','plaque_mean','CDR','Braak','sex']:
    y=(base.sex=='female').astype(float) if col=='sex' else base[col]
    inc=y[base.id.isin(u.id)].dropna();out=y[~base.id.isin(u.id)].dropna()
    diag.append([dn,col if col!='sex' else 'female',len(inc),len(out),inc.mean(),out.mean(),(inc.mean()-out.mean())/np.sqrt((inc.var()+out.var())/2)])
save(pd.DataFrame(sums,columns='design model rows donors repeated regions min max age_med nft_med plaque_med BraakVI'.split()),'results/row_sets')
save(pd.DataFrame(diag,columns='design covariate N_core N_excluded mean_core mean_excluded SMD'.split()),'results/selection')
save(pd.DataFrame(ws,columns='design region n wA wB wC'.split()),'results/weights')
p=src('results/MSBB_probe_map');p=p[p.platform=='GPL96'];assert p.probe.is_unique
m=src('results/panel3914');assert m.gene.tolist()==pd.read_table('../sea/source_data/V5_gene_manifest.tsv',keep_default_na=False).gene.tolist()
m['n_probes']=m.gene.map(p.gene.value_counts()).fillna(0).astype(int)
save(m,'results/genes');gl=m[m.n_probes>0].gene.tolist()
assert len(gl)==3104;gi={g:i for i,g in enumerate(gl)};pi=dict(zip(p.probe,p.gene))
y=np.zeros((len(d),len(gl)));k=0
with gzip.open(root/'geo-files/GSE84422-GPL96_series_matrix.txt.gz','rt') as h:
 for l in h:
  if l.startswith('!series_matrix_table_begin'):break
 ids=next(csv.reader([next(h)],delimiter='\t'))[1:];order=pd.Index(ids).get_indexer(d.gsm);assert min(order)>=0
 for l in h:
  if l.startswith('!'):break
  pr,vs=l.split('\t',1);pr=pr.strip('"')
  if pr in pi:
   y[:,gi[pi[pr]]]+=np.fromstring(vs,sep='\t')[order];k+=1
assert k==len(p)
y/=m[m.n_probes>0].n_probes.values
assert np.isfinite(y).all() and (np.ptp(y,axis=0)>0).all()
np.save('private/y',y)
print('PASS',y.shape,k);print(read('results/row_sets').to_string(index=False))
