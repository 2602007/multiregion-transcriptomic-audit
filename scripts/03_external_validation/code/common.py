import os,csv,hashlib,gzip,json
import pandas as pd,numpy as np
from pathlib import Path as P
from scipy import stats
root=P('../admission')
core=['Dorsolateral Prefrontal Cortex','Middle Temporal Gyrus','Hippocampus']
four=core+['Parahippocampal Gyrus']
axes=['nft_sum','plaque_mean']
def src(n):return pd.read_table(root/(n+'.tsv'),keep_default_na=False)
def read(n):return pd.read_table(n+'.tsv',keep_default_na=False,na_values=['NA'],float_precision='round_trip')
def save(t,n):t.to_csv(n+'.tsv',sep='\t',index=False,na_rep='NA')
def sha(p):
 with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def bh(p):return stats.false_discovery_control(np.where(np.isfinite(p),p,1.))
def subset(d,design):
 a=d[d.region.isin(four)] if design=='A' else d
 b=a[a.region.isin(core)]; n=b.id.value_counts(); good=n[n==3].index
 return {'M1':a,'M2':b,'M3':b[b.id.isin(good)],'M4':a[a.id.isin(good)],'M1c':a[a.id.isin(n.index)]}
