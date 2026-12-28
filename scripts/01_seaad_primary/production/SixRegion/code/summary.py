from pathlib import Path as P
import pandas as pd,numpy as np
from scipy.stats import norm
R=P('results'); reg=['AnG','DFC','HIP','LEC','MEC','MTG']; core=['DFC','MEC','MTG']
def read(n):return pd.read_table(R/(n+'.tsv'),keep_default_na=False,na_values=['NA'])
def put(x,n):x.to_csv(R/(n+'.tsv'),sep='\t',index=False,na_rep='NA',float_format='%.15g')
a=read('estimates');w=read('slopes');r=read('R_check')
c=read('regional_cov').set_index('idx')
a['eq3within']=w[w.region.isin(core)].groupby('idx').slope.mean()
a['withinratio']=abs(a.eq3within/a.beta)
a['shift']=abs(a.beta-a.M1_beta)
a['core_ratio']=abs(a.core/a.beta)
a['varratio']=a.inflation**2
a['core_se_ratio']=a.core_se/a.M1_se
a['seq']=a.inflation/a.core_se_ratio
a['reweight']=a.withinratio.lt(.7).where(a.status==0)
a['core_att']=a.core_ratio.lt(.7).where(a.strict&(a.status==0))
put(a,'comparisons')
ok=a[a.status==0];s=a[a.strict];ss=ok[ok.strict]
q=norm.ppf(.975)
by=[];over=[];bound=[];regions=[]
bins=[-1,0,.1,.25,.5,1];sparse=['zero_none','zero_0_10','zero_10_25','zero_25_50','zero_gt50']
def sm(g):
 v=g[g.status==0];z=v.inflation
 return dict(total=len(g),valid=len(v),failed=len(g)-len(v),convergence=len(v)/len(g),**{n+x:float(y) for n in ['atten','amp','flip','lost','precision_loss','reweight'] for x,y in [('',v[n].sum()),('_rate',v[n].mean())]},se25=z.quantile(.25),se50=z.median(),se75=z.quantile(.75),se90=z.quantile(.9),seMax=z.max(),var50=v.varratio.median(),abs_shift=v['shift'].median(),se_gt125=(z>1.25).sum(),ratio50=v.ratio.median(),core_se50=v.core_se_ratio.median() if v.strict.all() else np.nan,core_att=v.core_att.sum() if v.strict.all() else np.nan)
for scope,h in [('all',a),('strict',s)]:
 for cc,u in [('all',h),*h.groupby('cell')]:
  for ax,g in [('both',u),*u.groupby('axis')]:
   keys=dict(scope=scope,cell=cc,axis=ax)
   by.append({**keys,**sm(g)})
   if scope=='strict':
    for prev in ['event','same','three']:
     t=g[g[prev]==True]
     over.append(dict(**keys,reference=prev,n=len(t),valid=t.beta.count(),atten=int(t.atten.sum()),amp=int(t.amp.sum()),flip=int(t.flip.sum()),lost=int(t.lost.sum()),reweight=int(t.reweight.sum()),core_att=int(t.core_att.sum())))
   for var,gr in [('min_n',g.min_n),('zero',pd.cut(g.max_zero,bins,labels=sparse)),('min_positive',pd.cut(g.min_nonzero,[-1,9,19,29,100],labels=['lt10','10_19','20_29','ge30'])),('median_umi',pd.cut(g.median_umi,[0,10,50,200,np.inf],labels=['le10','10_50','50_200','gt200']))]:
    for b,t in g.groupby(gr,observed=True):
     bound.append({**keys,'metric':var,'bin':b,**sm(t)})
   if ax=='both':
    for name,t in w[w.idx.isin(g.idx)].groupby('region'):
     x=t.variance_component/t.idx.map(a.se**2)
     regions.append(dict(**keys,region=name,nmin=t.n.min(),nmax=t.n.max(),positive_min=t.nonzero.min(),positive_med=t.nonzero.median(),any_zero=(t.zero>0).sum(),zero25=(t.zero>.25).sum(),median_count=t['median'].median(),slope_se=t.slope_se.median(),contribution=x.median(),contrib90=x.quantile(.9)))
for ar,n in [(by,'summary'),(bound,'boundary'),(over,'overlap'),(regions,'support')]:put(pd.DataFrame(ar),n)
put(a[a.status!=0].merge(r[['idx','Rstatus','Rbeta','Rse','Rsigma']],on='idx'),'failures')
cases=[ss.ratio.idxmin(),ss[ss.amp==True].inter_p.idxmin(),ss.inflation.idxmax()]
m=[]
for i in cases:
 x=a.loc[i]
 for label,b,se in [(v.region,v.slope,v.slope_se) for v in w[w.idx==i].itertuples()]+[('M1',x.M1_beta,x.M1_se),('Core',x.core,x.core_se),('Six',x.beta,x.se)]:
  m.append([i,x.gene,x.cell,x.axis,label,b,se,b-q*se,b+q*se])
put(pd.DataFrame(m,columns='idx gene cell axis model beta se low high'.split()),'cases')
print('cases',cases)
print(pd.DataFrame(by).query("cell=='all' and axis=='both'").T)
print(pd.DataFrame(over).head(3))

