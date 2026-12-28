from common import *
from exclusions import load_exclusions
from scipy.stats.contingency import odds_ratio
book=next((root/'papers').glob('41593*.xlsx'))
don=pd.read_excel(book);qc=pd.read_excel(book,sheet_name=1)
rec=next(s for s in json.load(open(root/'private/series.json'))['records'] if s['accession']=='GSE268599')
g=pd.DataFrame([dict(gsm=s['accession'],lib=s['supplementary_files'][0].split('/')[-1].split('_')[1],**{t['tag']:t['value'] for t in s['characteristics']}) for s in rec['samples']])
x=g.merge(qc,left_on='lib',right_on='SampleName',validate='1:1').merge(don,on='Donor.ID',validate='m:1')
assert len(x)==146 and x.region.eq(x.tissue).all()
x['valid']=x.Sex_x.str.upper().str[0].eq(x.Sex_y)&x.age.eq(x.Age.astype(str))
assert list(x[~x.valid].gsm)==['GSM8295050']
t=x[x.valid]
assert t.groupby('isolate')['Donor.ID'].nunique().eq(1).all() and t.groupby('Donor.ID').isolate.nunique().eq(1).all()
cols=['EC','BA20','BA46','V2','V1']
a=pd.crosstab(t['Donor.ID'],t.region)[cols];assert a.max().max()==1
a['stage']=don.set_index('Donor.ID').Braak.astype(str);a['complete']=a[cols].all(axis=1)
a['early']=a.stage.isin(['0','I']);assert (a.EC==a[cols[:3]].all(axis=1)).all()
a['rank']=a.stage.map({'0':0,'I':1,'II':2,'III':3,'IV':4,'V':5,'VI':6});assert not a['rank'].isna().any()
a=a.sort_values(['rank','complete','EC','V1'],ascending=[True,False,True,True])
a['label']=['D%02d'%j for j in range(1,33)]
save(a.reset_index(),'private/MADRC_keys');save(a[['label','stage']+cols+['complete']],'results/MADRC_coverage')
save(a[cols].T.dot(a[cols]).rename_axis('region').reset_index(),'results/MADRC_pairs')
b=pd.crosstab(a.stage,a.complete).reindex(['0','I','II','III','IV','V','VI'],fill_value=0)
b.columns=['incomplete','complete'];b['all']=b.sum(axis=1)
save(b.reset_index(),'results/MADRC_stages')
rr=[]
for nm,u in [('primary',a),('exclude_both',a.drop(load_exclusions(a.index)))]:
 arr=np.array([[sum((u.early==p)&(u.complete==k)) for k in [True,False]] for p in [True,False]])
 odds=odds_ratio(arr);ci=odds.confidence_interval()
 pv=stats.fisher_exact(arr,alternative='two-sided').pvalue;ps=stats.fisher_exact(arr,alternative='less').pvalue
 low=u.early.sum();co=u.complete.sum();z=stats.hypergeom(len(u),low,co);probs=z.pmf(np.arange(low+1))
 assert abs(pv-sum(probs[probs<=probs[0]+1e-14]))<1.e-12 and abs(ps-probs[0])<1e-12
 rr.append([nm,len(u),u[cols].sum().sum(),*arr.flatten(),low/len(u),co*low/len(u),odds.statistic,ci.low,ci.high,pv,ps,probs[0]])
df=pd.DataFrame(rr,columns='subset donors rows low_full low_other other_full other_incomplete low_fraction expected_low_full odds lower upper fisher_two fisher_one hypergeom'.split())
save(df,'results/MADRC_fisher')
print(df.to_string(index=False));print(b)
