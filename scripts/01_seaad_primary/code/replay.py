"""Regenerate descriptive checks from saved fits and draws, without fitting or sampling."""
from pathlib import Path as P
import hashlib,zipfile,os,sys,re
import numpy as np,pandas as pd
from scipy.stats import norm,spearmanr


F=P('.')
P('replay').mkdir(exist_ok=True)
def sha(b):return hashlib.sha256(b).hexdigest()
def read(k,folder='supplement'):
 return pd.read_table(F/folder/(k+'.tsv'),keep_default_na=False,na_values=['NA'],float_precision='round_trip')
def src(k):return read(k,'source_data')
def res(k):return read(k,'results')
def save(a,name):a.to_csv(P('replay')/(name+'.tsv'),sep='\t',index=False)
def check(val,name):
 if not val:raise ValueError(name)
 print('OK',name)
def same(a,b):return np.allclose(a,b,atol=1.e-9,rtol=1.e-9,equal_nan=True)
h=res('comparisons').set_index('idx')
s=h[h.ld_actual==h.ld_support].copy()
check(s.index.equals(h.index[h.strict]),'strict index by all deletions supported')
A,B,C,D=[s['M'+str(i)+'_beta'].abs() for i in range(1,5)]
grid=read('threshold_grid')
for r in grid.itertuples():
 t=r.cut
 p=B<t*A;q=C<t*B;f=C<t*A;e=f|(D<t*A);m=q|(D<t*A)
 assert (f.sum(),(f&p&~q).sum(),(f&~p&q).sum(),(f&p&q).sum(),(f&~p&~q).sum(),(s.lodo_min<t).sum(),e.sum(),m.sum())==(r.M3_events,r.region_only,r.donor_only,r.both,r.neither,r.single,r.union,r.same_region)
check(True,'21 thresholds incl ordered decomposition')
f=C<.7*A;e=f|(D<.7*A);m=(C<.7*B)|(D<.7*A);k=s.complete.abs()<.7*s.core.abs()
print('counts strict regional M3 M4 same equal and regional∩same',len(s),e.sum(),f.sum(),sum(D<.7*A),m.sum(),k.sum(),(e&m).sum())
print('possible same / regional undefined',((B.isna()|C.isna()|D.isna())&~m).sum(),((C.isna()|D.isna())&~e).sum())
print('LODO min, event min',s.lodo_min.min(),s[e].lodo_min.min())
t=s[['cell','axis']].assign(strict=1,regional=e,region_matched=m,core=k)
print(t.groupby('axis').sum(numeric_only=True))
save(t.groupby(['axis','cell']).sum(numeric_only=True).reset_index(),'strata')
print('strata Inh',t[t.cell=='Inh'].groupby('axis').sum(numeric_only=True))
print('excl Inh',len(s[s.cell!='Inh']),e[s.cell!='Inh'].sum(),m[s.cell!='Inh'].sum())

v=s[s.status==0];ids=v.index
region=['AnG','DFC','HIP','LEC','MEC','MTG']
mat=res('slopes').pivot(index='idx',columns='region',values='slope').loc[ids,region].values
cov=res('regional_cov').set_index('idx').loc[ids,[a+'_'+b for a in region for b in region]].values.reshape(-1,6,6)
sd=lambda w:np.sqrt(w@cov@w)
w=np.ones(6)/6;c=np.array([0,1,0,0,1,1])/3;u=np.array([.2,.2,.2,.1,.1,.2])
b=mat@w;core=mat@c;ec=mat@u
check(same(b,v.beta)&same(sd(w),v.se)&same(core,v.eq3within),'2820 same-fit B, SE(B), C from regional covariance')
r=abs(b/v.M1_beta);print('within10 median lower higher flipped',r.between(.90,1.10).sum(),np.median(abs(r-1)),sum(r<.7),sum(r>1.3),sum(b*v.M1_beta<0))
cb=abs(core/b)<.7;delta=core-b;dm=sd(c-w);margin=np.sign(b)*(.7*b-core);me=sd(.7*w-c)
x=read('contrast_109').set_index('idx').loc[ids[cb]]
check(same(delta[cb],x.delta) and same(dm[cb],x.delta_se) and same(margin[cb],x.margin) and same(me[cb],x.margin_se),'109 C-B and oriented margins from raw covariance')
print('CI excl zero, CI certifies, one sided',sum(abs(delta[cb])>norm.ppf(.975)*dm[cb]),sum(margin[cb]>norm.ppf(.975)*me[cb]),sum(margin[cb]>norm.ppf(.95)*me[cb]))
print('EC shift, cutoff switches',np.median(abs(ec/b-1)),sum((2*norm.sf(abs(ec)/sd(u))<=v.cutoff)!=(v.p<=v.cutoff)))
subs=pd.DataFrame(dict(regional=e,core_restr=f,same=m,core_equal=k,change=(r<.70)|(r>1.30),lower=r<.70,higher=r>1.30,reweighted=cb,refit=(v.core.abs()<.7*abs(b))),index=ids)
over=(subs.astype(int).T@subs.astype(int))
print(over.to_string());save(over.reset_index(),'overlap')
l=read('lme').set_index('idx').loc[ids];p=2*norm.sf(abs(l.b/l.se));a0=v.p<=v.cutoff;a1=p<=v.cutoff
print('rho switches NB-only LME-only',spearmanr(b,l.b).statistic,sum(a0!=a1),sum(a0&~a1),sum(a1&~a0))
j=read('joint_draw_support').set_index('draw')
print('joint draws',sum(j.loc[1:,'count']>=j.loc[0,'count']),j.loc[0,['core','rows']].tolist(),j.loc[1:,['core','rows']].agg(['min','max']).values)
for key,g in read('mask_paired').groupby(['design','scheme']):
 if key[0]=='historical_common':continue
 a,b=g.events_rows,g.events_complete;u,v=g.mae_rows,g.mae_complete
 assert same(g.delta_events,b-a) and same(g.delta_mae,v-u) and len(g)==999
 print(key,'joint min, event medians, paired diff, positive, MAE medians and positive',g.joint.min(),a.median(),b.median(),(b-a).median(),sum(b>a),round(u.median(),6),round(v.median(),6),sum(v>u))

deep=src('V5_deep').query('family=="main"')
print('Discovery ld summaries',len(deep),deep.ld_actual.sum(),deep.ld_failed.sum(),(deep.ld_valid==deep.ld_actual).sum(),(deep.ld_flips==0).sum())
zz=deep.query('ld_actual==ld_valid and ld_flips==0')
lo=zz[['ld_min_b','ld_max_b']].abs().min(axis=1)/zz.M1_beta.abs()
print('complete nonflipping M1 discoveries before significance requirement',len(zz),'ratio min',lo.min(),'below70',sum(lo<.7),'strict',sum(zz.ld_support==zz.ld_actual))
print('support loss classification',deep.query('ld_actual==ld_support').lost_either.value_counts(dropna=False).to_dict())
print('C/B ratio conditional subset event non-event',sum(cb & e.loc[ids].values),sum(cb & ~e.loc[ids].values))
print('step2 counts among all formal 440 and signs',sum(f & (B<A)&(C<B)),sum(f & (s.M3_beta*s.M1_beta<0)))
print('max raw p',deep.M1_p.max(),'strict unique genes',s.gene.nunique(),'events unique genes',s[e].gene.nunique())
for key,y in read('stress').groupby('model'):
 t=(abs(y.beta-y.truth)<=norm.ppf(.975)*y.se)
 print('prospective stress',key,len(y),sum(y.status!=0),sum(t),np.mean(t),np.mean(y.beta-y.truth))
p1=pd.read_table('source_data/P1_runs.tsv.gz',na_values=['NA'])
print('simulation records',p1.shape)
lay=read('simulation_layers')
out=[]
for idx,gg in p1.groupby('sid'):
 if gg.sequal.eq(-1).all():continue
 ok=gg.sequal.eq(0);sel=(gg.s1==0)&(2*norm.sf(abs(gg.b1/gg.e1))<=float(h.cutoff.iat[0]))
 for nm,mm in [('all',ok),('M1',ok&sel),('strict',ok&sel&gg.strict.eq(1))]:
  y=gg[mm];r=lay[(lay.sid==idx)&(lay.stage==nm)].iloc[0]
  cov=abs(y.beq-y.truth)<=norm.ppf(.975)*y.eeq
  rej=abs(y.beq)>norm.ppf(.975)*y.eeq
  assert len(y)==r.valid and cov.sum()==r.covered and rej.sum()==r.rejects and same((y.beq-y.truth).mean(),r.bias) and same(np.sqrt(np.mean((y.beq-y.truth)**2)),r.rmse)
  out.append([idx,nm,len(y),cov.sum(),rej.sum(),cov.mean(),rej.mean(),r.bias,r.rmse])
save(pd.DataFrame(out,columns='sid layer valid covered reject coverage reject_rate bias rmse'.split()),'coverage')
print('layers checked',len(out))
for sid in [21,22,45,46,47]:
 print('three layers',sid,[f'{r[3]}/{r[2]} {r[5]:.4f}' for r in out if r[0]==sid])
filt=src('V5_backlink_pairs')
for ax,hh in filt.groupby('axis'):
 y=hh[hh.kept_strong].copy();multip=y.groupby('gene').gene.transform('size');reps=(60/multip).astype(int)
 gene=y.groupby('gene')[['M1_beta','log2FC_raw']].median()
 rho=[spearmanr(y.M1_beta,y.log2FC_raw).statistic,spearmanr(np.repeat(y.M1_beta,reps),np.repeat(y.log2FC_raw,reps)).statistic,spearmanr(gene.M1_beta,gene.log2FC_raw).statistic]
 draws=read('protein_draws').query('axis==@ax and rule=="gene_Q"')
 check(draws.genes.eq(len(gene)).all(),ax+' whole-gene sample n')
 print(ax,len(y),len(gene),rho)
 for i,method in enumerate(['pair','equal','median']):
  q=read('protein_summary').query('axis==@ax and rule=="gene_Q" and metric==@method').iloc[0]
  assert same(rho[i],q.observed) and same(np.percentile(draws[method],[2.5,50,97.5]),[q.low,q['median'],q.high])
  boot=src('P0_backlink_boot').query('axis==@ax and stage=="strict"')
  b0=src('P0_backlink').query('axis==@ax and stage=="strict" and rule=="expanded" and metric==@method').iloc[0]
  assert same(np.percentile(boot[method],[2.5,97.5]),[b0.cluster025,b0.cluster975])
  print(method,'range',q.low,q.high,'delta',b0.delta,'CI',b0.cluster025,b0.cluster975)
 print('median identical slot count',draws.identical_slots.median())
print('supplement counts',len(read('R_checks')),len(read('REML_verification')))
assert len(p1)==176800 and len(out)==150
raw=pd.read_table("supplement/mask_NB2_fits.tsv.gz",float_precision="round_trip")
assert len(raw)==99*(1+4*999)
ref=raw[raw.draw==0].set_index('slot').beta.sort_index()
for sch in ['random','burden']:
 sub=raw[(raw.scheme==sch)&(raw.draw>0)]
 m,n=[sub[sub.method==z].pivot(index='draw',columns='slot',values='beta') for z in ['avail','full']]
 ok=m.notna()&n.notna()&ref.notna()
 tar=read('mask_nb').query("scheme==@sch").set_index("draw").sort_index()
 assert same(ok.sum(axis=1),tar.joint)
 for tab,label in [(m,'rows'),(n,'complete')]:
  assert same(((tab.abs()<ref.abs()*.7)&ok).sum(axis=1),tar['events_'+label])
  assert same((tab-ref).where(ok).abs().mean(axis=1),tar['mae_'+label])
check(True,'frozen NB2 mask records reproduce all 1,998 paired event and MAE rows')
print("REPLAY PASS | no fitting or random draws")
balance=src("P0_balance").groupby('draw')[['core','rows']].sum()
assert balance.shape==(1000,2) and same(balance,j.loc[balance.index,['core','rows']])
print('PASS | all 1,000 joint row-count pairs reconstituted from class records')
