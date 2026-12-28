"""Independent arithmetic from the frozen aggregate records. No model fit or random draws."""
import sys
import pandas as pd
import numpy as np
from scipy import stats
def read(n):return pd.read_table('results/'+n+'.tsv',keep_default_na=False,na_values=['NA'],float_precision='round_trip')
def msbb():
 weights=read('weights');g=read('thresholds');bs=read('bootstrap_summary')
 total=0
 for k,n,ld,rd,ns,down,up,any_,valid in [('A',199,10,18,44,4,3,7,391),('B',437,0,70,214,28,82,109,389)]:
  d=read('MSBB_'+k+'_estimates')
  l=read('MSBB_'+k+'_diagnostics')
  cols=['gene','axis']
  assert len(d)==6208 and d[cols].equals(l[cols]) and not d.duplicated(cols).any()
  for a in ['M1','M2','M3','M4','C_B']:
   np.testing.assert_allclose(stats.false_discovery_control(d[a+'_p']),d[a+'_q'],atol=1e-12)
  w=weights[weights.design==k].set_index('region')
  u=read('MSBB_'+k+'_slopes').pivot(index=cols,columns='region',values='beta').loc[pd.MultiIndex.from_frame(d[cols]),w.index].values
  for a in 'ABC':np.testing.assert_allclose(u@w['w'+a],d[a],atol=1e-11)
  sel=d.M1_q<.05;cut=d.M1_p[sel].max()
  assert sel.sum()==n and (l.n_lodo[sel]==(87 if k=='A' else 107)).all()
  total+=int(l.n_lodo[sel].sum())
  s=sel&(l.max_P<=cut)&(l.flip==False)
  assert s.sum()==ns and np.array_equal(s[sel],l.strict[sel])
  low=d[['M3','M4']].abs().min(axis=1)/d.M1.abs()
  high=d[['M3','M4']].abs().max(axis=1)/d.M1.abs()
  assert ((l.min_ratio[sel]<.7).sum(),(low[sel]<.7).sum())==(ld,rd)
  assert ((low[s]<.7).sum(),(high[s]>1.3).sum(),((low[s]<.7)|(high[s]>1.3)).sum())==(down,up,any_)
  assert ((abs(d.B[s]/d.A[s])-1).abs()>.3).sum()==0
  if k=='B':
   h=abs(d.C[s]/d.B[s])
   assert ((h<.7).sum(),(h>1.3).sum(),(d.C_B_p[s]<.05).sum(),(d.C_B_q[s]<.05).sum())==(6,64,32,0)
  for j in g[g.design==k].itertuples():
   mask=sel if j.stage=='M1' else s
   if j.axis!='both':mask=mask&(d.axis==j.axis)
   assert (mask.sum(),(l.min_ratio[mask]<j.threshold).sum(),(low[mask]<j.threshold).sum())==(j.N,j.LODO,j.union)
  for j in bs[bs.design==k].itertuples():
   x=read('bootstrap_'+k+'_'+j.axis);z=x[x.status=='ok']
   assert len(x)==399 and len(z)==j.valid==valid
   np.testing.assert_allclose(np.percentile((z.region-z.lodo)/z.tests,[2.5,50,97.5]),[j.low,j.median,j.high],atol=1e-12)
  print('PASS MSBB',k,'M1',n,ld,rd,'strict',ns,'down/up/union',down,up,any_,'valid bootstrap',valid)
 assert total==64072 and len(g)==60
 print('PASS MSBB 64072 deletions by collapsed records, 60 thresholds and 6 bootstrap ranges')
def madrc():
 r=read('MADRC_libraries');x=read('MADRC_scipy');m=read('MADRC_members')
 assert r.gsm.nunique()==len(r)==146 and len(m)==m.file.nunique()==438 and m.bytes.sum()==10921607975
 assert m.file.str.split('_').str[0].value_counts().eq(3).all() and set(m.file.str.split('_').str[0])==set(r.gsm)
 pd.testing.assert_frame_equal(r[x.columns],x)
 assert r.linked.sum()==145 and set(r.gsm[~r.linked])=={'GSM8295050'}
 t=read('MADRC_3914')
 assert r.exact.eq(3914).all() and t.gene.nunique()==3914 and (t.positive_libraries==145).sum()==3903
 assert t.UMI.sum()==r.loc[r.linked,'panel_UMI'].sum()
 z=read('MADRC_stages')
 a=z[['complete','incomplete']]
 assert z.stage[:2].tolist()==['0','I']
 table=[a.iloc[:2].sum().tolist(),a.iloc[2:].sum().tolist()]
 assert table==[[0,4],[22,6]]
 for f in read('MADRC_fisher').itertuples():
  v=[[f.low_full,f.low_other],[f.other_full,f.other_incomplete]]
  assert abs(stats.fisher_exact(v).pvalue-f.fisher_two)<1e-13
 print('PASS MADRC saved C/SciPy records 146/146, 438 members, 145 linked, 3914 genes, 0/22 vs 4/10')
if __name__=='__main__':{'madrc':madrc,'msbb':msbb}[sys.argv[1]]()
