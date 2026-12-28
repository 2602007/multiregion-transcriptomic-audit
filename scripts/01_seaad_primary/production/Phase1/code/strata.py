from analysis import *
def extra():
 from prepare import layout,design,D,B,N,regions,derived,core,cells
 d,raw,ix=layout()
 f=raw[raw[B].isin(regions)&raw.cell.isin(cells)].groupby(['cell',B,D])[[N,'total_counts']].sum().reset_index()
 g=derived('global_scores')
 agg=[];tails=[]
 for (c,r),u in f.groupby(['cell',B]):
  v=d[(d.cell==c)&(d[B]==r)]
  agg.append([c,r,g[D].nunique(),raw.loc[raw[B]==r,D].nunique(),len(u),len(v),len(u)-len(v),v.total_counts.median()])
 put(pd.DataFrame(agg,columns='cell region cohort_n any_library class_library eligible removed median_depth'.split()),'availability')
 for c in cells:
  u=d[d.cell==c];ids=u[D].unique()
  keep=u[u[B].isin(core)].groupby(D).size().loc[lambda x:x==3].index
  h=g[g[D].isin(ids)]
  for ax in ['CPS_Global_ABeta','CPS_Global_pTau']:
   for pattern,m in [('quintile',pd.qcut(h[ax],5,labels=False,duplicates='drop')),('upper_decile',(h[ax]>=h[ax].quantile(.9)).astype(int))]:
    for j,r in h.groupby(m):
     k=int(r[D].isin(keep).sum())
     tails.append([c,ax,pattern,j,len(r),k,len(r)-k])
 put(pd.DataFrame(tails,columns='cell axis binning level M1 M3 omitted'.split()),'pathology_overlap')
 x=table('random_balance')
 nums=[]
 for (c,ax),v in x.groupby(['cell','axis']):
  u=v[v.draw==0].iloc[0];r=v[v.draw!=0]
  assert len(r)==100 and (r.n==u.n).all()
  for col in ['smd','sd','upper','top','rows_core','rows_full']:
   nums.append([c,ax,col,u[col],*np.quantile(r[col],[.025,.5,.975]),(1+(r[col]<=u[col]).sum())/101])
 put(pd.DataFrame(nums,columns='cell axis measure actual q025 median q975 lower_tail'.split()),'balance_summary')
 z=table('deep')
 for k,b,p in [('core_source','M2','M1'),('restricted_source','M3','M4'),('core_donors','M3','M2'),('all_donors','M4','M1')]:
  z[k+'_ratio']=abs(z[b+'_beta']/z[p+'_beta'])
  z[k+'_SE']=z[b+'_se']/z[p+'_se']
 cols=[k for k in z.columns if k.endswith('_ratio') or k.endswith('_SE')]
 put(z.groupby(['family','cell','axis'])[cols].median().reset_index(),'decomposition')
