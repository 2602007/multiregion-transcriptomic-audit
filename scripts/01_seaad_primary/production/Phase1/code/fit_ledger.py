from analysis import *
a=table('stage_A')
t=a.query("model=='M1' and q<.05").copy()
f=t.groupby('family').agg(genes=('gene','nunique'),pairs=('gene','size'),deletions=('n','sum')).reset_index()
f['draws_core']=f.pairs*100;f['draws_full']=f.pairs*100
f['unique_dual']=t.drop_duplicates(['gene','cell']).groupby('family').size().values
f['total_resamples']=f.deletions+f.draws_core+f.draws_full
print(f.to_string(index=False))
put(f,'fit_ledger')
v=table('gene_filter').groupby('cell').agg(universe=('gene','size'),eligible=('eligible','sum'),donors=('donors','max'),rows=('rows','max')).reset_index()
put(v,'class_filter')
print(a.status.value_counts())
if P('results/GA_subset.tsv').exists():
 g=table('GA_subset')
 g['both']=g.abs_db.notna()
 h=g.groupby('stratum').agg(attempts=('gene','size'),both=('both','sum'),ga_valid=('status_GA',lambda x:(x=='OK').sum()),fast_valid=('status_fast',lambda x:(x=='OK').sum()),max_db=('abs_db','max'),max_relative_SE=('rel_SE','max'),flips=('flip','sum')).reset_index()
 put(h,'GA_agreement')
 print(h.to_string(index=False))
