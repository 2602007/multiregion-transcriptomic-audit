import pandas as pd,numpy as np
from scipy.stats import norm
from pathlib import Path
R=Path('results')
a=pd.read_table(R/'estimates.tsv',keep_default_na=False,na_values=['NA'],float_precision='round_trip')
v=pd.read_table(R/'regional_cov.tsv',index_col=0,float_precision='round_trip').reindex(a.idx)
a['se17']=a.se
a['se']=np.sqrt(v.values.mean(axis=1))
assert (a.se-a.se17).abs().max()<1e-6
a['p']=2*norm.sf(abs(a.beta/a.se));a['low']=a.beta-norm.ppf(.975)*a.se;a['high']=a.beta+norm.ppf(.975)*a.se
a['inflation']=a.se/a.M1_se
a['precision_p']=2*norm.sf(abs(a.M1_beta/a.se))
for name,cond in dict(lost=a.p>a.cutoff,precision_loss=a.precision_p>a.cutoff).items():a[name]=cond.where(a.status==0)
a.to_csv(R/'estimates.tsv',sep='\t',index=False,na_rep='NA',float_format='%.16g')
