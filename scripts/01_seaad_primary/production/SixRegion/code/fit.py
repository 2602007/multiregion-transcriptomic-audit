from pathlib import Path as P
import sys,ctypes as ct,hashlib,numpy as np,pandas as pd
from scipy.stats import norm
sys.path.insert(0,'../v0.6_pre_submission/code')
import base as B
A=P('../v0.6_pre_submission');H=P('../v0.5_methods_audit/Phase1');R=P('results');Q=P('private')
def put(d,f):d.to_csv(f,sep='\t',index=False,na_rep='NA',float_format='%.16g')
read=B.tab
K=['gene','cell','axis']
reg=B.regions
def quad(n):
 x,w=np.polynomial.hermite_e.hermegauss(n)
 return np.r_[x,np.log(w)+x*x*.5]
nodes=np.r_[quad(17),quad(25)]
fn=ct.CDLL(str(Q/'six.dylib')).six
fn.argtypes=[ct.c_int]*2+[ct.c_void_p]*7;fn.restype=ct.c_int
def run():
 l,_,_=B.data()
 d=read(H/'results/deep.tsv').query('family=="main"').reset_index(drop=True)
 assert len(d)==4525 and not d.duplicated(K).any() and (d.M1_q<.05).all()
 d['idx']=d.index;d['strict']=d.ld_support==d.ld_actual
 assert d.strict.sum()==2821
 e=read(A/'results/effect.tsv')
 d=d.merge(e[K+['event','same_regions','lodo_min']],on=K,how='left',validate='1:1')
 assert (d.event.notna()==d.strict).all()
 d['same']=d.same_regions.lt(.7).where(d.strict)
 eq=read(A/'results/nb_equal.tsv')
 for k,label in zip(['M2','M3'],['core','complete']):
  x=eq[eq.model==k];assert x.status.eq('OK').all()
  d=d.merge(x[K+['beta','se']].rename(columns={'beta':label,'se':label+'_se'}),how='left',on=K,validate='1:1')
 d['three']=d.complete.abs().lt(.7*d.core.abs()).where(d.strict)
 assert [d[k].sum() for k in ['event','same','three']]==[467,195,168]
 gm=read(H/'results/gene_manifest.tsv').set_index('gene').column.to_dict()
 assert len(gm)==3914
 data=[];rows=[];covs=[];checks=[]
 for c in B.cls:
  h=read(A/'private'/f'{c}.tsv')
  orig=l[l.cell==c];assert np.array_equal(h[['id','region']].values,orig[['id','region']].values)
  for u in ['lib','age','sex','pmi','multi']+B.axes:np.testing.assert_allclose(h[u],orig[u],atol=1e-12)
  g=d[d.cell==c];ii=h.id.to_numpy(dtype='int64',copy=True);j=np.array([reg.index(k) for k in h.region])
  assert not h.duplicated(['id','region']).any() and np.diff(ii).min()>=0 and ii.max()<84 and np.bincount(j).min()>=10 and len(np.unique(ii))>=50 and len(h)<=520
  off=np.ascontiguousarray(np.log(h.lib));y=np.stack([np.load(H/'inputs/cache'/(gm[k]+'.npy'))[orig.ix] for k in g.gene]).astype(float)
  assert (y>=0).all() and np.equal(y,np.round(y)).all() and np.array_equal(np.median(y,axis=1),g.median_umi)
  ix=e[e.cell==c].index
  assert (g[g.strict][K].values==e.loc[ix,K].values).all()
  assert np.array_equal(y[g.strict],h[['g'+str(i) for i in ix]].values.T)
  put(pd.concat([h.iloc[:,:16],pd.DataFrame(y.T,columns=['y'+str(v) for v in g.idx])],axis=1),Q/(c+'.tsv'))
  for ax in B.axes:
   X=np.ascontiguousarray(np.c_[B.design(h,ax),np.eye(6)[j,1:]*h[ax].values[:,None]])
   p=X.shape[1];assert np.linalg.matrix_rank(X)==p==16
   L=np.zeros((6,p+2));L[:,1]=1;L[1:,p-5:p]=np.eye(5)
   for i,q in enumerate(g.itertuples()):
    if q.axis!=ax:continue
    Y=np.ascontiguousarray(y[i]);res=np.zeros(6+p+2+(p+2)**2)
    par=np.array([q.M1_beta,q.M1_phi,q.M1_sigma])
    status=fn(*X.shape,*[v.ctypes.data for v in [X,ii,off,Y,nodes,res,par]])
    b=np.full(6,np.nan);V=np.full((6,6),np.nan)
    if not status:
     b=L@res[6:6+p+2];I=res[6+p+2:].reshape(p+2,p+2)
     if np.linalg.eigvalsh(I).min()<=0:status=10
     else:
      V=L@np.linalg.inv(I)@L.T
      if abs(np.sqrt(V.mean())-res[1])>1e-5:status=11
    if status:res[:6]=np.nan;b[:]=np.nan;V[:]=np.nan
    data.append([q.idx,status,*res[:6]])
    covs.append([q.idx,*V.ravel()])
    for z,r in enumerate(reg):
     u=Y[j==z];rows.append([q.idx,r,len(u),sum(u>0),np.mean(u==0),np.median(u),u.sum(),np.std(h[ax][j==z],ddof=1),b[z],np.sqrt(V[z,z]),V[z].sum()/36])
  print(c,len(data),flush=True)
  checks.append([c,len(h),h.id.nunique(),len(g),len(ix),y.size])
 put(pd.DataFrame(checks,columns='cell rows donors hits strict count_values'.split()),R/'input_checks.tsv')
 put(pd.DataFrame(covs,columns=['idx']+[r+'_'+s for r in reg for s in reg]),R/'regional_cov.tsv')
 t=pd.DataFrame(data,columns='idx status beta se phi sigma gradient retry'.split())
 w=pd.DataFrame(rows,columns='idx region n nonzero zero median total pathology_sd slope slope_se variance_component'.split())
 a=d[K+'idx median_umi strict cutoff M1_beta M1_se M1_p M1_q M2_beta M3_beta M4_beta ld_actual ld_support lodo_min event same three core core_se complete complete_se inter_p inter_p_q'.split()].merge(t,on='idx',validate='1:1')
 a['p']=2*norm.sf(abs(a.beta/a.se));a['low']=a.beta-norm.ppf(.975)*a.se;a['high']=a.beta+norm.ppf(.975)*a.se
 a['ratio']=abs(a.beta/a.M1_beta);a['inflation']=a.se/a.M1_se
 a['min_n']=a.idx.map(w.groupby('idx').n.min());a['min_nonzero']=a.idx.map(w.groupby('idx').nonzero.min());a['max_zero']=a.idx.map(w.groupby('idx').zero.max())
 a['precision_p']=2*norm.sf(abs(a.M1_beta/a.se))
 for name,cond in dict(atten=a.ratio<.7,amp=a.ratio>1.3,flip=a.beta*a.M1_beta<0,lost=a.p>a.cutoff,precision_loss=a.precision_p>a.cutoff).items():a[name]=cond.where(a.status==0)
 put(a,R/'estimates.tsv');put(w,R/'slopes.tsv')
 print(a.status.value_counts(),a[['ratio','inflation','max_zero','min_nonzero']].describe())
if __name__=='__main__':run()
