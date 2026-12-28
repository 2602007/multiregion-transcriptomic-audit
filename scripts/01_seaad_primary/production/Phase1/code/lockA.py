from scan import *
import gzip
assert P('results/ga_gate.txt').read_text().strip()=='PASS'
d,z,ix=layout();s=design(d)
base=pd.read_table('../Phase0/results/archetype_frame.tsv')
rows=[];checks=[]
for g,c in zip(a.gene,a.gene_column):
 y=cache(g,c,z,ix)
 checks.append([g,c,str(src(c)),hashlib.sha256(src(c).read_bytes()).hexdigest()])
 for cl in cells:
  keep=(s.cell==cl).to_numpy();v=y[keep]
  npos=(np.bincount(s.id[keep],weights=v)>0).sum()
  n=s.id[keep].nunique()
  rows.append([g,cl,n,npos,len(v),np.median(v),np.sum(v>0),npos>=.2*n and np.median(v)>=5])
put(pd.DataFrame(checks,columns=['gene','column','source','sha256']),'gene_manifest')
u=pd.DataFrame(rows,columns='gene cell donors positive_donors rows median_umi positive_rows eligible'.split())
put(u,'gene_filter')
f=pd.concat([pd.read_table(p,keep_default_na=False,na_values=['NA']) for p in sorted(P('logs/A').glob('*.tsv'))],ignore_index=True)
k=['gene','cell','axis','model']
assert not f.duplicated(k).any() and len(f)==u.eligible.sum()*8 and f.groupby(['gene','cell']).size().eq(8).all()
f=f.merge(u.query('eligible')[['gene','cell','median_umi']],on=['gene','cell'],validate='m:1')
assert len(f)==u.eligible.sum()*8
f['family']=np.where(f.cell=='MicroPVM','MicroPVM','main')
f['case']=f.gene.isin(base.gene)
def bh(x):
 v=x.fillna(1).to_numpy();ii=v.argsort();z=np.empty_like(v);z[ii]=np.minimum.accumulate((v[ii]*len(v)/np.arange(1,len(v)+1))[::-1])[::-1]
 return pd.Series(z,index=x.index).mask(x.isna())
for col,sel in [('q',f.index),('q_no8',f.index[~f['case']])]:
 f.loc[sel,col]=f.loc[sel].groupby(['model','family']).p.transform(bh)
f['cutoff']=f.p.where(f.q<.05).groupby([f.model,f.family]).transform('max')
f['cut8']=f.p.where(f.q_no8<.05).groupby([f.model,f.family]).transform('max')
f['sig']=f.q<.05
put(f,'stage_A')
for label,cols in [('family',['family','model']),('class',['family','model','cell','axis'])]:
 agg=f.groupby(cols).agg(tests=('gene','size'),valid=('p','count'),selected=('sig','sum'),distinct_genes=('gene','nunique'),cutoff=('cutoff','first'),no8_n=('case',lambda x:int((~x).sum())),no8_sig=('q_no8',lambda x:int((x<.05).sum()))).reset_index()
 agg['failed']=agg.tests-agg.valid;agg['failure_rate']=agg.failed/agg.tests
 put(agg,'A_'+label)
print(pd.read_table(out/'A_family.tsv'))
w=f[(f.model=='M1')&f.sig].sort_values(['family','cell','axis','gene']);put(w,'selected')
p=f.query("model=='M1'").copy()
p['stratum']=np.where(p.sig,'hit',np.where(p.p<.05,'nominal','rest'))
p=p[p.status=='OK'].sample(frac=1,random_state=20261225).groupby(['cell','axis','stratum']).head(5)
p=pd.concat([p,f[f.status!='OK'].assign(stratum='failure_followup')]).drop_duplicates(['cell','gene','axis'])
put(p,'GA_draw')
