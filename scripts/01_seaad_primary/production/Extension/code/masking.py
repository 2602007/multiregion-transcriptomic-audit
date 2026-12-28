from nb import *
from scipy.stats import rankdata
def paired(x,y,f):
 ok=np.isfinite(x+y+f)
 def stats(b):
  dif=b-f
  return [((np.abs(b)<.7*np.abs(f))&ok).sum(1),np.where(ok,np.abs(dif),0.).sum(1),np.where(ok,dif,0.).sum(1),np.where(ok,dif**2,0.).sum(1)]
 return np.column_stack([ok.sum(1),np.isfinite(x).sum(1),np.isfinite(y).sum(1),*stats(x),*stats(y)])
def finish(v,tag,scheme):
 t=pd.DataFrame(v,columns=['joint','valid_rows','valid_complete']+[k+'_'+a for a in ['rows','complete'] for k in ['events','mae','signed','rmse']])
 for a in ['rows','complete']:
  for k in ['mae','signed','rmse']:
   t[k+'_'+a]/=t.joint
  t['rmse_'+a]=np.sqrt(t['rmse_'+a])
 for k in ['events','mae','rmse','signed']:t['delta_'+k]=t[k+'_complete']-t[k+'_rows']
 return t.assign(design=tag,scheme=scheme,draw=np.arange(1,len(t)+1))
def linear():
 views={}
 for cell,d,ids,j,m,q in setup_core():
  for ax in axes:
   slots=q.index[(q.cell==cell)&(q.axis==ax)]
   if not len(slots):continue
   panel=q.loc[slots].panel.values
   y=np.log((d[['g'+str(i) for i in slots]].values+.5)/d.lib.to_numpy()[:,None]*1e6)
   x=newX(d,j,ax);L=np.r_[0,1,np.zeros(6),1/3,1/3]
   assert x.shape[1]==len(L)
   f=L@np.linalg.lstsq(x,y,rcond=None)[0]
   X2=(x[:,:,None]*x[:,None,:]).reshape(len(x),-1)
   def get(w):
    w=w[1:].astype(float)
    A=(w@X2).reshape(len(w),10,10)
    assert (np.linalg.eigvalsh(A)[:,0]>1e-9).all()
    cc=np.linalg.solve(A,np.tile(L,(len(w),1))[:,:,None])[:,:,0]
    return ((cc@x.T)*w)@y
   for scheme in ['random','burden']:
    a=get(m[scheme,'avail']);b=get(m[scheme,'full'])
    for idx,tag in [(np.ones(len(f),bool),'OLS_all'),(panel,'OLS_panel')]:
     v=paired(a[:,idx],b[:,idx],f[idx])
     views[tag,scheme]=views.get((tag,scheme),0)+v
 v=pd.concat([finish(u,*k) for k,u in views.items()])
 save(v,'mask_linear')
def combine():
 df=read(O/'mask_NB2_fits.tsv.gz')
 assert len(df)==99*(1+999*4)
 ref=df[df.draw==0].sort_values('slot')
 assert ref.slot.is_unique
 r=ref.beta.values;views=[]
 for scheme in ['random','burden']:
  a,b=[df[(df.scheme==scheme)&(df.draw>0)&(df.method==k)].pivot(index='draw',columns='slot',values='beta').values for k in ['avail','full']]
  views.append(finish(paired(a,b,r),'NB2_panel',scheme))
 save(df.groupby(['scheme','method','status']).size().reset_index(name='fits'),'nb_mask_status')
 save(pd.concat(views),'mask_nb')
 v=pd.concat([*views,read(O/'mask_linear.tsv')],ignore_index=True)
 hist=read(D/'P0_linear_draws.tsv').query('draw>0')
 tab=[]
 for scheme in ['random','burden']:
  A,B=[hist[hist.model=='hide_'+scheme+'_'+k].set_index('draw').sort_index() for k in ['available','complete']]
  assert (A.valid==2821).all() and (B.valid==2821).all()
  tab.append(pd.DataFrame(dict(design='historical_common',scheme=scheme,draw=A.index,joint=A.valid,events_rows=A.events,events_complete=B.events,delta_events=B.events-A.events,mae_rows=A.MAE,mae_complete=B.MAE,delta_mae=B.MAE-A.MAE)))
 v=pd.concat([v,*tab],ignore_index=True)
 save(v,'mask_paired')
 s=[]
 for (model,scheme),t in v.groupby(['design','scheme']):
  assert len(t)==999
  for k in ['events','mae','signed','rmse']:
   y=t['delta_'+k]
   if not y.notna().all():continue
   a,b=t[k+'_rows'],t[k+'_complete']
   s.append([model,scheme,k,t.joint.min(),t.joint.median(),t.joint.max(),a.median(),b.median(),a.mean(),b.mean(),y.mean(),*np.quantile(y,[.025,.5,.975]),(y>0).sum(),(y<0).sum(),(y==0).sum()])
 save(pd.DataFrame(s,columns='design scheme metric joint_min joint_median joint_max median_rows median_complete mean_rows mean_complete mean_delta q025 median_delta q975 positive negative tie'.split()),'mask_summary')
if __name__=='__main__':
 import sys
 if 'combine' in sys.argv:combine()
 else:linear()
