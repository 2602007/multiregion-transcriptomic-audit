from base import *
import itertools as it
A=inp(); labels=['gene','cell','axis','event','panel']
def joint():
 blocks=[];vrec=[]
 for start,end in [(0,101),(101,400),(400,700),(700,1000)]:
  w=np.load(Q/f'joint_{start}_{end}.npy')
  rr=tab(R/f'refit_{start}.tsv')
  rs=rr[rr.role=='rescue'];va=rr[rr.role=='verify']
  assert len(rs)==(w[:,:,int(start==0):,1]>0).sum()
  assert np.isnan(w[rs.j,rs.idx,rs.draw-start,0]).all()
  w[rs.j,rs.idx,rs.draw-start,0]=rs.reference
  vrec.append([start,end-1,len(va),va.reference.notna().sum(),abs(va.cpp-va.reference).max(),len(rs),rs.reference.notna().sum()])
  blocks.append(w[:,:,:,0])
 put(pd.DataFrame(vrec,columns='start end verify valid max_abs_diff rescue recovered'.split()),'engine')
 b=np.concatenate(blocks,axis=2)
 for i,m in enumerate(['M4','M3']):
  print(m,'finite',np.isfinite(b[i,:,0]).sum(),'max_diff',np.nanmax(abs(b[i,:,0]-A[m+'_beta'])))
  b[i,:,0]=A[m+'_beta']
 np.save(Q/'final',b)
 full,co=abs(b);v1=abs(A.M1_beta.values[:,None]);v2=abs(A.M2_beta.values[:,None])
 y1=full/v1;y2=co/v1;y3=co/v2
 names=['original','same_regions','M3_M1','M4_M1','M3_M2']
 xs=[np.fmin(y1,y2),np.fmin(y1,y3),y2,y1,y3]
 oks=[np.isfinite(y1+y2),np.isfinite(y1+y3),np.isfinite(y2),np.isfinite(y1),np.isfinite(y3)]
 out=[];s=[];obs=A[labels].copy();obs['lodo_min']=A[['ld_min_b','ld_max_b']].abs().min(axis=1)/A.M1_beta.abs()
 obs['M2_M1']=(v2/v1).ravel()
 obs['abs_reduction']=(v1-np.fmin(full,co))[:,0]
 for name,x,ok in zip(names,xs,oks):
  obs[name]=x[:,0]
  cuts=[.5,.6,.65,.7,.75,.8] if name=='original' else [.7]
  for c in cuts:
   groups={'all':np.ones(len(A),bool),'all_draw_valid':ok.all(1)}
   if c==.7:
    groups.update({k:A.cell==k for k in cls})
    groups.update({k:A.axis==k for k in axes})
    groups['without_Inh']=A.cell!='Inh'
   for g,f in groups.items():
    ev=x[f]<c; n=ev.sum(0);unknown=(~ok[f]&~ev).sum(0);upper=n+unknown
    ext=(n[1:]>=n[0]).sum()
    lo=(n[1:]>=upper[0]).sum();hi=(upper[1:]>=n[0]).sum()
    s.append([name,c,g,f.sum(),n[0],upper[0],*np.quantile(n[1:],[0,.025,.5,.975,1]),ext,(ext+1)/1000,lo,hi,unknown[1:].max()])
    if g=='all' and c==.7:
     out.extend([[name,j,n[j],upper[j],ok[:,j].sum(),np.nanmedian(x[:,j])] for j in range(1000)])
 put(obs,'effect')
 put(pd.DataFrame(out,columns='test draw count upper evaluable median_ratio'.split()),'joint_draws')
 s=pd.DataFrame(s,columns='test cut group n observed obs_upper min q025 median q975 max ge plus_one ge_lower ge_upper max_unknown'.split())
 put(s,'joint')
 print(s[(s['group']=='all')&(s.cut==.7)].to_string(index=False))
def extra():
 l,meta,z=data();p,k=masks(l);rows=[];q=[]
 f=pd.concat([tab(R/'nb_panel.tsv'),tab(R/'technical.tsv'),tab(R/'rin_fit.tsv')])
 for name,x in f.groupby('scenario'):
  if name.startswith('core_no_'):
   v=x.pivot(index=['gene','cell','axis'],columns='model',values='beta')
   v['M1']=A.set_index(['gene','cell','axis']).M1_beta
  else:v=x.pivot(index=['gene','cell','axis'],columns='model',values='beta')
  ev=A.set_index(['gene','cell','axis']).event.reindex(v.index)
  for group in ['both','pTau','ABeta']:
   gg=v.index.get_level_values('axis').str.endswith(group) if group!='both' else np.ones(len(v),bool)
   for ref,num in [('M1',['M3','M4']),('M2',['M3']),('M1',['M4'])]:
    if ref not in v or not set(num)<=set(v.columns):continue
    ok=v[[ref]+num].notna().all(1)&gg
    h=v[num].abs().min(axis=1)/v[ref].abs();count=h<.70
    rows.append([name,group,'_'.join(num)+'_vs_'+ref,gg.sum(),sum(ok),sum(count&ok),sum(ev&ok),sum(count&ok&ev),sum(count&ok&~ev),h[ok].median(),(v[ref].abs()-v[num].abs().min(axis=1))[ok].median()])
 put(pd.DataFrame(rows,columns='scenario axis test n complete events baseline_events intersection other median_ratio median_diff'.split()),'panel_summary')
 # all one-region substitutions, eligibility first; descriptive logCPM only below threshold
 y=counts(A)
 for c in cls:
  d=l[l.cell==c]
  for rm,add in it.product(core,[r for r in regions if r not in core]):
   cc=(set(core)-{rm})|{add};u=d[d.region.isin(cc)]
   g=u.groupby('id').size();v=u[u.id.isin(g[g==3].index)]
   for ax in axes:
    sub=A.index[(A.cell==c)&(A.axis==ax)]
    def estimate(t):
     X=design(t,ax);assert np.linalg.matrix_rank(X)==X.shape[1]
     return np.linalg.lstsq(X,np.log((y[t.ix][:,sub]+.5)*1e6/t.lib.values[:,None]),rcond=None)[0][1]
    a=estimate(u);b=estimate(v)
    q.append([c,rm,add,ax,u.id.nunique(),v.id.nunique(),v.id.nunique()>=50,len(a),sum(abs(b)<.7*abs(a)),np.median(abs(a)-abs(b))])
 put(pd.DataFrame(q,columns='cell dropped added axis available complete eligible n events median_diff'.split()),'core_swap')
if __name__=='__main__':
 import sys
 if 'joint' in sys.argv:joint()
 if 'extra' in sys.argv:extra()
