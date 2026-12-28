"""Validate the de-identified design and eligible gene-by-row count interface, without fitting."""
import pandas as pd, numpy as np
from pathlib import Path
def table(p):return pd.read_table(p+'.tsv',keep_default_na=False,float_precision='round_trip')
g=table('../ref/gene_filter');spec=table('results/design')
assert len(spec)==50 and g.gene.nunique()==3914
for cell in spec.cell.unique():
 d=table('inputs/'+cell); y=table('inputs/'+cell+'_Y').set_index('gene')
 assert not d.duplicated(['id','region']).any() and d.key.is_unique and y.index.is_unique
 assert list(y.columns)==list(d.key) and set(y.index)==set(g.loc[(g.cell==cell)&(g.eligible==True),'gene'])
 v=y.values
 assert np.isfinite(v).all() and (v>=0).all() and (np.floor(v)==v).all()
 assert (d.nuc>=50).all() and (v.sum(axis=0)<=d.lib).all()
 assert (y.median(axis=1)>=5).all() and ((y.T.groupby(d.id.to_numpy()).sum()>0).mean()>=.2).all()
 print('PASS',cell,len(y),len(d))
