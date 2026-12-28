from base import *
a=inp();ev=a.event.to_numpy()
nb=tab(R/'nb_equal.tsv');index=['gene','cell','axis']
ux=nb.pivot(index=index,columns='model',values='beta').reindex(pd.MultiIndex.from_frame(a[index]))
assert len(ux)==len(a)
b=ux.M2.values;c=ux.M3.values
orig=a.M2_beta.to_numpy();new=a.M3_beta.to_numpy()
s=[]
for x in ['all']+cls+axes:
 f=(a.cell==x)|(a.axis==x)|(x=='all')
 for lab,u,v in [('pooled',orig,new),('equal',b,c)]:
  ok=f&np.isfinite(u+v);hit=(abs(v)<.7*abs(u))&ok
  s.append([x,lab,sum(f),sum(ok),sum(hit),sum(hit&ev),sum(hit&(abs(u)>=.02)),sum(ok&(abs(u)>=.02)),np.nanmedian(abs(v[ok]/u[ok])),np.nanmedian(abs(u[ok])-abs(v[ok])),sum(ok&(u*v<0))])
put(pd.DataFrame(s,columns='group estimator n valid events original_overlap floor_events floor_n median_ratio median_diff flips'.split()),'equal_summary')
# Deliberately break cross-class synchronization without changing ANY class marginal distribution.
v=np.load(Q/'final.npy')
f=np.nanmin(abs(v),axis=0)<.7*abs(a.M1_beta.values[:,None])
n=np.stack([f[a.cell==x].sum(0)[1:] for x in cls])
bal=tab(R/'balance.tsv');z=bal[bal.draw!=0].groupby('draw').mean(numeric_only=True)
u=pd.DataFrame(n.T,columns=cls);u['total']=n.sum(0);u['draw']=z.index;u['mean_T_SMD']=z.T_smd.values;u['mean_SA']=z.SA.values
put(u,'dependence')
rng=np.random.default_rng(6122609)
out=[]
for j in range(1000):
 p=n if j==0 else np.stack([rng.permutation(x) for x in n])
 y=p.sum(0)
 out.append([j,y.mean(),y.std(ddof=1),np.median(y),np.quantile(y,.975),y.max(),(y>=467).sum()])
put(pd.DataFrame(out,columns='rep mean sd median q975 max ge'.split()),'desync')
# Conditional reference Monte Carlo interval, not a donor sampling CI.
r=tab(R/'joint.tsv')
q=r[(r.cut==.7)&(r.group=='all')].copy()
from subprocess import check_output
ci=check_output(['Rscript','--vanilla','-e','for (k in c('+','.join(map(str,q['ge']))+'))cat(binom.test(k,999)$conf.int,"\\n")'],text=True)
q[['mc025','mc975']]=np.array([list(map(float,line.split())) for line in ci.strip().splitlines()])
put(q,'montecarlo')
