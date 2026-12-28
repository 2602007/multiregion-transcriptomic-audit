"""Cross-check the final physically readable library set against published QC keys."""
from common import *
from exclusions import load_exclusions
lib=read('results/MADRC_libraries')
ind=read('results/MADRC_scipy')
pd.testing.assert_frame_equal(ind,lib[ind.columns],check_dtype=False)
assert len(lib)==146 and lib.gsm.is_unique and lib.linked.sum()==145
assert set(lib.loc[~lib.linked,'gsm'])=={'GSM8295050'}
meta=src('private/GSE268599_linkage')
keys=read('private/MADRC_keys').set_index('Donor.ID')
a=lib.merge(meta[['gsm','Donor.ID','Braak','region','clean']],on=['gsm','region'],validate='1:1')
assert len(a)==146 and a.clean.equals(a.linked)
u=a[a.linked].copy()
assert not u.duplicated(['Donor.ID','region']).any()
assert u['Donor.ID'].map(keys.stage).astype(str).equals(u.Braak.astype(str))
cols=['EC','BA20','BA46','V2','V1']
p=pd.crosstab(u['Donor.ID'],u.region).loc[keys.index,cols]
assert p.shape==(32,5) and p.to_numpy().sum()==145
assert p.le(1).all().all()
v=read('results/MADRC_coverage').set_index('label').loc[keys.label]
assert (keys.stage.values==v.stage.values).all()
np.testing.assert_array_equal(p.values,v[cols].values)
np.testing.assert_array_equal(p.T.dot(p).values,read('results/MADRC_pairs').set_index('region').loc[cols,cols].values)
full=p.all(axis=1)
np.testing.assert_array_equal(full.values,v.complete.values)
assert full.sum()==22 and p.iloc[:,:3].all(axis=1).equals(p.EC.astype(bool))
assert not p.loc[keys.stage.isin(['0','I']),'EC'].any()
for k in read('results/MADRC_fisher').itertuples():
 ids=keys.index if k.subset=='primary' else keys.index.difference(load_exclusions(keys.index))
 x=keys.loc[ids].stage.isin(['0','I']);z=full.loc[ids]
 mat=np.array([[sum(x&z),sum(x&~z)],[sum(~x&z),sum(~x&~z)]])
 assert mat.flatten().tolist()==[k.low_full,k.low_other,k.other_full,k.other_incomplete]
 assert abs(stats.fisher_exact(mat).pvalue-k.fisher_two)<1e-13
print('PASS | 160/160 donor-region indicators and all 25 pairwise coverage counts agree with the physical linked library set. All 32 complete-case flags and both Fisher tests verified.')
last=a[a.gsm.eq('GSM8295156')].iloc[0]
assert last.linked and last.region=='BA46' and not full.loc[last['Donor.ID']]
assert p.at[last['Donor.ID'],'EC']==0
without=pd.crosstab(u.loc[u.gsm!='GSM8295156','Donor.ID'],u.loc[u.gsm!='GSM8295156','region']).loc[keys.index,cols]
assert without.BA46.sum()==27 and p.BA46.sum()==28 and without.all(axis=1).equals(full)
print('PASS | GSM8295156 restored BA46 coverage 27 to 28; 22/32 five-region donors unchanged. GSM8295050 excluded only from linkage.')
by=[]
for reg in cols:
 x=lib.loc[lib.region==reg];y=x[x.linked]
 by.append([reg,len(x),len(y),len(x)-len(y),x.barcodes.sum(),x.nnz.sum(),y.library_UMI.sum(),y.panel_UMI.sum()])
out=pd.DataFrame(by,columns='region libraries linked quarantined barcodes_all entries_all counts_linked panel_counts_linked'.split())
assert out.linked.tolist()==[23,31,28,32,31]
save(out,'results/MADRC_region_QC')
print(out.to_string(index=False))
