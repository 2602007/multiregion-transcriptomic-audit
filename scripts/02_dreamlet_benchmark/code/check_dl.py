from pathlib import Path as P
import pandas as pd,numpy as np
from scipy.stats import spearmanr
def load(f):return pd.read_table(str(f)+'.tsv',keep_default_na=False,na_values=['NA'],float_precision='round_trip')
k=['cell','gene','axis']
d=load('results/Dreamlet_estimates').set_index(k+['model'],verify_integrity=True)
x=load('../sea/results/comparisons').set_index(k,verify_integrity=True)
m=load('../sea/source_data/V5_deep').query("family=='main'").set_index(k).loc[x.index]
s=load('results/Dreamlet_summary')
assert len(s)==180 and len(d)==194570
D={}
for j in ['M1','M2','M3','M4','B']:
 z=d.xs(j,level='model').loc[x.index]
 D[j]=z.beta.where(z.valid)
 a=x[['beta','se','p']] if j=='B' else m[[j+'_'+c for c in ['beta','se','p']]].rename(columns=lambda l:l[3:])
 for row in s[s.model==j].itertuples():
  ok=(x.strict|(row.stage=='discoveries'))&((row.cell=='all')|(x.index.get_level_values('cell')==row.cell))&((row.axis=='both')|(x.index.get_level_values('axis')==row.axis))
  i=ok&z.valid&a.notna().all(axis=1)
  assert i.sum()==row.joint and sum(ok&~z.valid)==row.dreamlet_failed and ok.sum()==row.total
  p=a.p[i]<=x.cutoff[i];q=z.p[i]<=x.cutoff[i]
  assert sum(p&~q)==row.nb_only and sum(q&~p)==row.dl_only and (a.beta[i]*z.beta[i]<0).sum()==row.sign_flips
  np.testing.assert_allclose([spearmanr(a.beta[i],z.beta[i]).statistic,np.median(abs(z.beta[i]-a.beta[i])),np.median(z.se[i]/a.se[i])],[row.rho,row.median_abs_delta,row.median_SE_ratio],atol=1e-9)
h=pd.DataFrame(D).loc[x.strict];r=x[x.strict]
j=h[['M1','M3','M4']].notna().all(axis=1)&r[['M1_beta','M3_beta','M4_beta']].notna().all(axis=1)&h.M1.ne(0)
g=h[['M3','M4']].abs().min(axis=1)<.7*h.M1.abs()
v=r[['M3_beta','M4_beta']].abs().min(axis=1)<.7*r.M1_beta.abs()
rat=abs(h.B/h.M1);br=abs(r.beta/r.M1_beta);e=np.isfinite(rat)&np.isfinite(br)
assert load('results/Dreamlet_decisions').values.tolist()[0]==[len(h),j.sum(),(v&j).sum(),(g&j).sum(),(g&v&j).sum(),e.sum(),(br[e]<.7).sum(),(br[e]>1.3).sum(),(rat[e]<.7).sum(),(rat[e]>1.3).sum()]
print('PASS | independently matched estimates and re-tabulated 180 strata and strict decisions')
