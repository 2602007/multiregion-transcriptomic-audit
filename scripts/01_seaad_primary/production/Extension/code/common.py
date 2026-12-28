from pathlib import Path as P
import numpy as np,pandas as pd,hashlib
from scipy.stats import norm,beta
A=P('../v0.6_pre_submission')
C=P('../v0.6_final')
D=C/'source_data';F=C/'results';O=P('results')
Z=norm.ppf(.975)
cells=['Ast','Exc','Inh','Oli','Opc']
axes=['CPS_Global_ABeta','CPS_Global_pTau']
reg=['AnG','DFC','HIP','LEC','MEC','MTG']; core=['DFC','MEC','MTG']
def read(p,**kw):return pd.read_csv(p,sep='\t',keep_default_na=False,na_values=['NA'],float_precision='round_trip',**kw)
def save(df,name):df.to_csv(O/(name+'.tsv'),sep='\t',index=False,na_rep='NA',float_format='%.16g')
def ci(k,n):return (beta.ppf(.025,k,n-k+1) if k else 0,beta.ppf(.975,k+1,n-k) if k<n else 1)
def lock():
 assert hashlib.sha256(P('protocol.md').read_bytes()).hexdigest()==P('logs/protocol.sha256').read_text().split()[0]
lock()
