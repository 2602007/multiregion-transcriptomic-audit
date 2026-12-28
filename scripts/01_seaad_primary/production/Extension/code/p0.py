from common import *
key=['gene','cell','axis']
a=read(F/'comparisons.tsv');s=a[a.strict].copy();x=s[s.status==0].copy()
assert len(s)==2821 and len(x)==2820 and read(D/'V5_gene_manifest.tsv').gene.nunique()==3914
def sims():
 runs=read(D/'P1_runs.tsv.gz')
 info=read(D/'P1_grid.tsv').set_index('sid')
 out=[]
 for i,g in runs.groupby('sid'):
  meta=info.loc[i];sel=(g.s1==0)&(np.abs(g.b1/g.e1)>=norm.isf(a.cutoff.iat[0]/2));strict=g.strict==1
  assert (sel==g.strict.notna()).all() and not (strict&~sel).any()
  for stage,m in [('all',np.ones(len(g),bool)),('M1',sel),('strict',strict)]:
   h=g[m&(g.sequal==0)]
   n=len(h)
   if not n:
    out.append([i,meta.study,meta.cell,meta['mask'],meta.kind,stage,m.sum(),0,'not_run' if g.sequal.eq(-1).all() else 'empty',*([np.nan]*15)])
    continue
   delta=h.beq-h.truth;cov=(abs(delta)<=Z*h.eeq).sum();rej=(abs(h.beq)>Z*h.eeq).sum()
   out.append([i,meta.study,meta.cell,meta['mask'],meta.kind,stage,m.sum(),n,'fit',h.truth.iat[0],cov,cov/n,*ci(cov,n),delta.mean(),np.sqrt(np.mean(delta**2)),rej,rej/n,*ci(rej,n),h.eeq.mean(),delta.std()/np.sqrt(n),sum(h.sequal!=0),m.sum()-n])
 t=pd.DataFrame(out,columns='sid study cell assignment kind stage attempts valid state target covered coverage lo hi bias rmse rejects reject_probability reject_lo reject_hi mean_se bias_mcse unused failed'.split()).drop(columns='unused')
 save(t,'simulation_layers')
def chain():
 s['first']=abs(s.M2_beta/s.M1_beta);s['second']=abs(s.M3_beta/s.M2_beta);s['direct']=abs(s.M3_beta/s.M1_beta)
 ok=s[['first','second','direct']].notna().all(axis=1)
 assert np.allclose((s['first']*s.second)[ok],s.direct[ok])
 tbl=[]
 for v in np.arange(60,81)/100:
  m=s.direct<v;lo=s['first']<v;ll=s.second<v;f=m&ok
  label=np.select([~ok,lo&ll,lo,ll],['unknown','both','region_only','donor_only'],'neither')
  tbl.append([v,m.sum(),sum(f),sum(m&~ok),*[sum(m&(label==tag)) for tag in ['region_only','donor_only','both','neither']],sum((s['first']<1)&(s.second<1)&f),sum(s.lodo_min<v),sum(m|(abs(s.M4_beta/s.M1_beta)<v)),sum(ll|(abs(s.M4_beta/s.M1_beta)<v))])
  if v==.70:
   out=s[m].copy();out['path']=label[m];out['identity_error']=out['first']*out.second-out.direct
   save(out[key+['idx','M1_beta','M2_beta','M3_beta','first','second','direct','path','identity_error']],'chain_440')
 save(pd.DataFrame(tbl,columns='cut M3_events evaluable unknown region_only donor_only both neither both_reduce single union same_region'.split()),'threshold_grid')
def contrasts():
 V=read(F/'regional_cov.tsv').set_index('idx').loc[x.idx,[r+'_'+c for r in reg for c in reg]].values.reshape(-1,6,6)
 b=read(F/'slopes.tsv').pivot(index='idx',columns='region',values='slope').loc[x.idx,reg].values
 u=np.ones(6)/6;h=np.array([0,1,0,0,1,1])/3;q=np.array([.2,.2,.2,.1,.1,.2])
 def se(w):return np.sqrt(np.einsum('i,nij,j->n',w,V,w))
 B=b@u;C=b@h;E=b@q
 assert np.allclose(B,x.beta) and np.allclose(C,x.eq3within)
 g=x[key+['idx','event','same','three','M1_beta']].copy()
 for lab,val,sv in [('six',B,se(u)),('core',C,se(h)),('five',E,se(q)),('delta',C-B,se(h-u)),('margin',np.sign(B)*(.7*B-C),se(.7*u-h)),('five_minus_six',E-B,se(q-u))]:
  g[lab]=val;g[lab+'_se']=sv;g[lab+'_L']=val-Z*sv;g[lab+'_U']=val+Z*sv;g[lab+'_p']=2*norm.sf(abs(val/sv))
 g['margin_p_one']=norm.sf(g.margin/g.margin_se)
 g['core_six_ratio']=abs(C/B);g['core_five_ratio']=abs(C/E)
 g['five_six_ratio']=abs(E/B)
 g['switch']=(g.five_p>x.cutoff)!=(g.six_p>x.cutoff)
 g['same_sign']=B*C>0
 save(g,'contrast_universe')
 sel=g[g.core_six_ratio<.7];assert len(sel)==109 and sel.same_sign.all()
 save(sel,'contrast_109')
 ret=[]
 for lab,v in [('six',B),('five',E)]:
  r=abs(v/g.M1_beta)
  ret.append([lab,len(r),sum(r<.7),sum(r>1.3),sum(v*g.M1_beta<0),sum(g[lab+'_p']>x.cutoff),sum(abs(C/v)<.7),sum((abs(C/v)<.7)&(g.event==True)),np.median(g[lab+'_se']/x.M1_se),sum((g[lab+'_p']>x.cutoff)!=(g.six_p>x.cutoff)),np.median(abs(v/B-1)),sum(abs(v/B-1)>.1)])
 save(pd.DataFrame(ret,columns='target n atten amp flip lost core_atten core_atten_old median_SEratio switches median_change above10'.split()),'weights')
def support():
 bal=read(A/'results/balance.tsv')
 rows=[]
 for k in ['all']+cells:
  g=bal if k=='all' else bal[bal.cell==k]
  t=g.groupby('draw')[['n','core','rows']].sum()
  for name in t.columns:
   y=t[name].iloc[1:];v=t[name].iloc[0]
   rows.append([k,name,v,y.min(),*np.percentile(y,[2.5,50,97.5]),y.max(),sum(y==v),v-y.median(),v-y.max()])
  if k=='all':
   j=read(D/'P0_joint_draws.tsv').query("test=='original'").set_index('draw')
   save(t.join(j[['count','upper','evaluable']]).reset_index(),'joint_draw_support')
 save(pd.DataFrame(rows,columns='cell measure observed min q025 median q975 max matched gap_median gap_max'.split()),'support')
if __name__=='__main__':
 chain();contrasts();support();sims()
 print('P0 sources complete')
