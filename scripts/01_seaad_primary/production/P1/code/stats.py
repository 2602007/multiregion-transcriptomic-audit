from pathlib import Path as P
import numpy as np,pandas as pd,sys
from scipy.stats import beta,t,norm
Q=P('private');R=P('results')
def read(name):return pd.read_table(R/(name+'.tsv'),keep_default_na=False,na_values=['NA'])
def put(df,name):df.to_csv(R/(name+'.tsv'),index=False,sep='\t',float_format='%.14g',na_rep='NA')
names='sid rep n nc rows smd truth core_true other_true sigma phi umi quality s1 b1 e1 strict deletions fail_del s2 b2 e2 s3 b3 e3 s4 b4 e4 sequal beq eeq'.split()
p0=.0058092069405098
def ci(k,n):
 if n==0:return [np.nan]*2
 return [0 if not k else beta.ppf(.025,k,n-k+1),1 if k==n else beta.ppf(.975,k+1,n-k)]
def ratio(k,n):return k/n if n else np.nan
def load(g):
 b=[]
 for q in g.itertuples():
  h=np.vstack([np.load(Q/f'block_{q.sid:03}_{i:04}.npy') for i in range(0,q.reps,100)])
  assert (h[:,1]==np.arange(q.reps)).all() and (h[:,0]==q.sid).all()
  b.append(h)
 f=pd.DataFrame(np.vstack(b),columns=names)
 for c in 'sid rep n nc rows s1 s2 s3 s4 sequal deletions'.split():f[c]=f[c].astype(int)
 return f
def thresholds(z,n):
 z=np.sort(np.abs(z[np.isfinite(z)]))
 def empirical(alpha):return z[min(len(z),int(np.ceil((1-alpha)*(len(z)+1))))-1]
 return {'Wald':[norm.isf(.025),norm.isf(p0/2)],'t':[t.isf(.025,n-5),t.isf(p0/2,n-5)],'empirical':[empirical(.05),empirical(p0)]}
def size(g,df):
 out=[];groups=[]
 for (study,c,n,m),sub in g[g.study.isin(['size','transfer'])].groupby(['study','cell','N','mask']):
  ids=dict(zip(sub.kind,sub.sid));u=df[df.sid==ids['null']];train=u[u.rep<2500];test=u[u.rep>=2500]
  crit=thresholds(train.b1/train.e1,n)
  if study=='transfer':
   alt=g[(g.study=='size')&(g.N==48)&(g['mask']==m)&(g.kind=='null')].sid.iat[0]
   bb=df[(df.sid==alt)&(df.rep<2500)]
   crit['Ast_external']=thresholds(bb.b1/bb.e1,48)['empirical']
  for method,(q,r) in crit.items():
   ev=[]
   for k,sid in ids.items():
    d=test if k=='null' else df[df.sid==sid]
    z=d[d.s1==0];st=np.abs(z.b1/z.e1);err=(z.b1-z.truth)/z.e1
    nfit=len(z);rej=sum(st>=q);hit=sum(st>=r);cov=sum(abs(err)<=q)
    out.append([study,c,n,m,method,k,sid,q,r,len(d),nfit,rej,rej/nfit,*ci(rej,nfit),hit,hit/nfit,*ci(hit,nfit),cov/nfit,*ci(cov,nfit),np.mean(z.b1-z.truth),np.sqrt(np.mean((z.b1-z.truth)**2)),np.mean(z.e1),(z.s3==0).mean()])
    if k=='null':v0=nfit/len(d);v1=rej/nfit;v2=hit/nfit
    if k=='uniform':cover=cov/nfit;powr=hit/nfit
   ok=v0>=.99 and .035<=v1<=.065 and v2<=.01 and .92<=cover<=.98
   groups.append([study,c,n,m,method,q,r,v0,v1,v2,cover,powr,ok])
 put(pd.DataFrame(out,columns='study cell n mask method signal sid critical05 critical_fixed reps valid reject05 rate05 low05 high05 hits fixed_rate low_fixed high_fixed coverage low_cov high_cov bias rmse meanSE m3valid_given_valid'.split()),'small_sample')
 put(pd.DataFrame(groups,columns='study cell n mask method crit05 critfixed estimable type1 fixed_type1 coverage power_fixed screen'.split()),'gates')
def mech(g,df):
 summ=[];bias=[];pairs=[];failed=[]
 for row in g.itertuples():
  a=df[df.sid==row.sid];v=a.s1==0;sel=v&(abs(a.b1/a.e1)>=norm.isf(p0/2));strict=a.strict==1
  att3=abs(a.b3)<.70*abs(a.b1);att4=abs(a.b4)<.70*abs(a.b1)
  alt=abs(a.b3)<.70*abs(a.b2)
  event=strict&(att3|att4);unknown=sel&((a.strict==-1)|(strict&~event&((a.s3!=0)|(a.s4!=0))))
  h=sel.sum();s=strict.sum();k=event.sum()
  assert (sel==a.strict.notna()).all()
  val=ratio(k,h)
  summ.append([row.sid,row.study,row.cell,row.mask,row.kind,row.N,len(a),a.nc.min(),a.nc.mean(),a.rows.mean(),a.smd.mean(),a.smd.std(),v.sum(),h,h/len(a),s,k,unknown.sum(),k/len(a),val,*ci(k,h),ratio(k+unknown.sum(),h),ratio(k,s),np.sqrt(val*(1-val)/h) if h else np.nan,h>=400,(strict&att3).sum(),(strict&att4).sum(),(strict&(alt|att4)).sum(),(a.strict==-1).sum(),a.deletions.sum()])
  for key in ['1','2','3','4','eq']:
   sname='sequal' if key=='eq' else 's'+key
   if (a[sname]==-1).all():continue
   b=a['b'+key];e=a['e'+key];target=a.core_true if key in ['2','3'] else a.truth
   d=b-target;ok=a[sname]==0
   bias.append([row.sid,key,ok.sum(),target.iat[0],b.mean(),d.mean(),np.sqrt((d*d).mean()),b.std(),e.mean(),(abs(d[ok]/e[ok])<=norm.isf(.025)).mean(),(abs(b[ok]/e[ok])>=norm.isf(.025)).mean(),d[sel&ok].mean()])
   for code,cnt in a[sname].value_counts().items():failed.append([row.sid,key,code,cnt])
  if row.study in ['mechanism','class','stress']:
   pairs.append(pd.DataFrame(dict(sid=row.sid,rep=a.rep,chosen=sel.astype(int),event=event.astype(int),strict=strict.astype(int))))
 put(pd.DataFrame(summ,columns='sid study cell mask kind n reps min_complete mean_complete mean_rows mean_smd sd_smd m1valid selected select_rate strict events uncertain all_rate selected_rate ci025 ci975 upper_rate strict_rate mcse precision400 M3 M4 same_union lodo_unknown deletions'.split()),'outcomes')
 put(pd.DataFrame(bias,columns='sid model valid target mean bias rmse empirical_sd mean_se coverage95 reject05 post_selection_bias'.split()),'targets')
 put(pd.DataFrame(failed,columns=['sid','model','status','n']),'fit_status')
 pp=pd.concat(pairs);group=[]
 for (study,cell,kind),f in g[g.sid<50].groupby(['study','cell','kind']):
  ids=dict(zip(f['mask'],f.sid))
  for ref in ['random','balance']:
   if ref not in ids:continue
   for m,j in ids.items():
    if m in [ref,'random']:continue
    x=pp[pp.sid==j].set_index('rep');y=pp[pp.sid==ids[ref]].set_index('rep')
    def calc(d):
     p=d.event.sum()/d.chosen.sum()
     return p,(d.event-p*d.chosen)/d.chosen.mean()
    a,da=calc(x);b,db=calc(y);se=(da-db).std()/np.sqrt(len(x))
    group.append([cell,kind,ref,m,len(x),a-b,se,a-b-1.96*se,a-b+1.96*se])
 put(pd.DataFrame(group,columns='cell kind reference contrast reps delta mcse low high'.split()),'paired')
if __name__=='__main__':
 g=read('grid')
 if '--small' in sys.argv:g=g[g.sid>=50]
 df=load(g);size(g,df)
 if '--small' not in sys.argv:
  mech(g,df)
  df.to_csv(R/'runs.tsv.gz',sep='\t',index=False,na_rep='NA',compression={'method':'gzip','compresslevel':3,'mtime':0})
  print(len(df),df.deletions.sum())

