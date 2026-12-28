from base import *
import itertools as it
a=inp();l,m,z=data();Y=counts(a);pool,km=masks(l);rng=np.random.default_rng(610933)
# Standard errors and intervals conditional on frozen list; one donor draw used for all classes.
boot=np.vstack([np.ones(84),rng.multinomial(84,[1/84]*84,size=999)])
def beta(d,y,w,ax,equal=False):
 x=design(d,ax);v=np.zeros(x.shape[1]);v[1]=1.
 if equal:
  dummy=pd.get_dummies(d.region,drop_first=True,dtype=float).values
  x=np.c_[x,dummy*d[ax].values[:,None]];v=np.r_[v,np.repeat(1/(1+dummy.shape[1]),dummy.shape[1])]
 # Compute row contrasts by weighted normal equations, fail closed on rank deficiency.
 G=(x[:,:,None]*x[:,None,:]).reshape(len(x),-1)
 gram=(w@G).reshape(len(w),len(v),len(v))
 ok=np.linalg.eigvalsh(gram)[:,0]>1e-8
 out=np.full((len(w),y.shape[1]),np.nan)
 u=np.linalg.solve(gram[ok],np.broadcast_to(v,(ok.sum(),len(v)))[:,:,None])[:,:,0]
 out[ok]=((u@x.T)*w[ok])@y
 return out
def ratio(x,y):return np.abs(x)/np.maximum(np.abs(y),1e-10)
def atten(x,y):return ratio(x,y)<.7
def pct(x):return list(np.nanquantile(x,[.025,.5,.975]))
def smd(v,mask):
 x=v[mask];y=v[~mask];return (x.mean()-y.mean())/np.sqrt((x.var()+y.var())/2) if min(len(x),len(y))>1 else np.nan
# Joint omission balance
balance=[];qc=[];avail=[];over=[];donor=[]
for b,k in enumerate(km):
 drop=(pool&~k);over.append([b,drop.all(1).sum(),drop.any(1).sum(),(drop[:,2]&drop[:,4]).sum()])
for i,c in enumerate(cls):
 d=l[l.cell==c];ids=d.id.values;iscore=d.region.isin(core).values
 keep=km[:,:,i];miss=pool[:,i]&~keep[0]
 for b,h in enumerate(keep):
  f=m.loc[h];g=m.loc[pool[:,i]&~h];use=h[ids]
  def sd(t):return (f[t].mean()-g[t].mean())/np.sqrt((f[t].var()+g[t].var())/2)
  balance.append([c,b,h.sum(),use.sum(),sum(use&iscore),sd(axes[0]),sd(axes[1]),f[axes[1]].std(),(f[axes[1]]>=m.loc[pool[:,i],axes[1]].quantile(.9)).sum(),f.SA.sum(),f.ph.mean(),d.multi.values[use].mean(),d.ht.values[use].mean(),*[(use&(d.region.values==r)).sum() for r in regions]])
 for lab,h in [('in',keep[0]),('out',miss)]:
  f=m.loc[h];g=d.loc[h[ids]]
  for col in ['age','sex','ph','pmi','SA']+axes:qc.append([c,lab,'donor',col,len(f),f[col].mean(),f[col].std(),f[col].median()])
  for val,n in f.LATE.value_counts(dropna=False).items():qc.append([c,lab,'LATE',str(val),n,np.nan,np.nan,np.nan])
  for col in ['multi','ht','lib','nuc','pc1','pc2','pc3']:qc.append([c,lab,'row',col,len(g),g[col].mean(),g[col].std(),g[col].median()])
 for r in regions:
  j=z[(z.cell==c)&(z[B]==r)].groupby(D).agg({N:'sum','total_counts':'sum'})
  for u,key in enumerate(m[D]):
   status='no_class' if key not in j.index else ('low_n' if j.loc[key,N]<50 else ('empty' if j.loc[key,'total_counts']==0 else 'use'))
   if status=='no_class' and not ((z[B]==r)&(z[D]==key)).any():status='no_region'
   avail.append([u,c,r,status])
put(pd.DataFrame(balance,columns='cell draw n rows core A_smd T_smd T_sd top SA ph multi ht'.split()+regions),'balance')
put(pd.DataFrame(qc,columns='cell retained unit variable n mean sd median'.split()),'quality')
put(pd.DataFrame(over,columns='draw common any Inh_Opc'.split()),'overlap')
av=pd.DataFrame(avail,columns=['id','cell','region','state'])
av['rank']=av.id.map(m[axes[1]].rank(method='first').astype(int))
# Anonymous ranks only, no linkage key or pathology values distributed
put(av.pivot(index='rank',columns=['cell','region'],values='state').pipe(lambda x:x.set_axis(['_'.join(j) for j in x.columns],axis=1)).reset_index(),'coverage')
put(av.groupby(['cell','region','state']).size().reset_index(name='n'),'coverage_counts')

# Define common complete 5-class core. Transfer ALL observed donor-by-class-by-region missing blocks.
complete=np.flatnonzero(km[0].all(1));actual=np.zeros((84,5,3),bool)
for i,c in enumerate(cls):
 for j,r in enumerate(core):actual[l[(l.cell==c)&(l.region==r)].id,i,j]=1
bad=np.flatnonzero(~actual.all((1,2)))
assert len(complete)+len(bad)==84
def pseudo(scheme):
 mask=np.ones((1000,84,5,3),bool)
 for b in range(1,1000):
  if scheme=='random':tar=rng.choice(complete,len(bad),replace=False)
  else:
   # weighted sampling without replacement, higher pTau more likely to be incomplete
   t=m.loc[complete,axes[1]].values;w=np.exp(1.45*t);tar=rng.choice(complete,len(bad),p=w/w.sum(),replace=False)
  mask[b,tar]=actual[bad[rng.permutation(len(bad))]]
 return mask
hide={k:pseudo(k) for k in ['random','burden']}
np.savez_compressed(Q/'hidden',**hide)
single=[];standard=[];pairs=[];sens=[];hidebal=[]
draws={};totals={}
def count(label,ix,x,ok):
 if label not in draws:draws[label]=np.zeros((len(x),4))
 ref=a.event.values[ix]
 draws[label]+=np.stack([(x&ok).sum(1),ok.sum(1),(x&ok&ref).sum(1),np.broadcast_to(ref,x.shape).sum(1)],axis=1)
for (c,ax),sub in a.groupby(['cell','axis']):
 ix=sub.index;i=cls.index(c)
 d=l[l.cell==c];id=d.id.to_numpy();y=np.log((Y[d.ix][:,ix]+.5)/d.lib.values[:,None]*1e6)
 co=d.region.isin(core).values;h=km[0,id,i]
 def b(rows,w=boot,equal=False):
  return beta(d[rows],y[rows],w[:,id[rows]],ax,equal)
 one=np.ones(len(id),bool);w=km[:,:,i].astype(float)
 f0=b(one);c0=b(co);f1=b(h);c1=b(co&h)
 fc=b(one,w);cc=b(co,w)
 for name,old,oldc,new,newc in [('boot',f0,c0,f1,c1),('joint',f0[:1],c0[:1],fc,cc)]:
  ok=np.isfinite(old+oldc+new+newc)
  count(name+'_original',ix,atten(new,old)|atten(newc,old),ok)
  count(name+'_same',ix,atten(new,old)|atten(newc,oldc),ok)
  count(name+'_fixed_sign_floor',ix,(np.minimum(new*np.sign(old),newc*np.sign(old))<.7*abs(old))&(abs(old)>=.02),ok)
 # fix equal slopes, then intersect pathology ranges before fitting either surface
 lo=d.loc[h,ax].min();hi=d.loc[h,ax].max();sup=d[ax].between(lo,hi).values
 for label,obs in [('equal',co),('support',co&sup)]:
  u=b(obs,equal=True);v=b(obs&h,equal=True)
  ok=np.isfinite(u+v)
  count('boot_'+label,ix,atten(v,u),ok)
  diff=np.sign(u[0])*(u-v)
  for j,k in enumerate(ix):
   standard.append([k,label,d[obs].id.nunique(),d[obs&h].id.nunique(),lo,hi,u[0,j],v[0,j],diff[0,j],*pct(diff[1:,j]),ok[1:,j].sum()])
 # donor-weighted bootstrap for the statistic itself, using the same sampled subjects across classes
 for j,k in enumerate(ix):
  pairs.append([k,f0[0,j],c0[0,j],c1[0,j],f1[0,j],*pct((np.abs(f0)-np.minimum(np.abs(f1),np.abs(c1)))[1:,j])])
 r=co&np.isin(id,complete)
 target=b(r,boot[:1]);rr=np.array([core.index(u) for u in d.region[r]])
 for name,M in hide.items():
  u=M[:,id[r],i,rr];v=M[:,id[r],i,:].all(2)
  om=beta(d[r],y[r],u.astype(float),ax)
  cm=beta(d[r],y[r],v.astype(float),ax)
  for lab,theta in [('available',om),('complete',cm)]:
   key='hide_'+name+'_'+lab
   good=np.isfinite(theta+target)
   count(key,ix,atten(theta,target),good)
   totals.setdefault(key,np.zeros((len(om),2)))
   totals[key]+=np.c_[np.nansum(abs(theta-target),axis=1),np.nansum((theta-target)*np.sign(target),axis=1)]
  if ax==axes[1]:
   zt=m.loc[complete,ax].values;kk=M[:,complete,i,:].all(2);out=~kk
   assert len(np.unique(u.sum(1)[1:]))==1 and len(np.unique(v.sum(1)[1:]))==1
   ma=(kk@zt)/kk.sum(1);mb=(out[1:]@zt)/out[1:].sum(1)
   sm=(ma[1:]-mb)/np.sqrt((((kk[1:]@zt**2)-kk[1:].sum(1)*ma[1:]**2)/(kk[1:].sum(1)-1)+((out[1:]@zt**2)-out[1:].sum(1)*mb**2)/(out[1:].sum(1)-1))/2)
   hidebal.append([name,c,len(complete),int(kk[1].sum()),int(u[1].sum()),*pct(sm)])
 print(c,ax,flush=True)
def keys(rows,cols):
 f=pd.DataFrame(rows,columns=['ix']+cols.split());return f.join(a[['gene','cell','axis','event']],on='ix').drop(columns='ix')
put(keys(standard,'estimand n0 n1 lower upper from_beta to_beta aligned_diff q025 median q975 valid'),'standardized')
put(keys(pairs,'M1 M2 M3 M4 difference025 difference50 difference975'),'logCPM')
put(pd.DataFrame(hidebal,columns='scheme cell n complete rows smd025 smd50 smd975'.split()),'mask_balance')
tmp=[]
for label,v in draws.items():
 x=pd.DataFrame(v,columns='events valid overlap old_events'.split()).astype(int);x['draw']=x.index;x['model']=label
 if label in totals:
  x['MAE']=totals[label][:,0]/x.valid;x['signed_bias']=totals[label][:,1]/x.valid
 tmp.append(x)
put(pd.concat(tmp),'linear_draws')

