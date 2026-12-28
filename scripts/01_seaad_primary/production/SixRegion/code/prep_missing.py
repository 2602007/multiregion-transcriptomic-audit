from data import *
c=read('../v0.6_pre_submission/results/coverage.tsv')
x=pd.DataFrame({k:~c[[k+'_'+u for u in ['DFC','MEC','MTG']]].eq('use').all(axis=1) for k in cs}).astype(int)
m=(x.T@x).rename_axis('pattern')
assert (m==read(D/'missing_patterns.tsv').set_index('pattern')).all().all()
assert (x.sum(axis=1)==len(cs)).sum()==rd('P0_overlap').common.iat[0]
assert (x.sum(axis=1)==0).sum()==rd('P0_mask_balance').n.iat[0]
print('Coverage cross-product verified')
