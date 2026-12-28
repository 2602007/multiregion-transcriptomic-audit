from common import *
un=[];allsets={};con=[];bo=[];details=[];reach=[]
for dn in 'AB':
 r=read('results/MSBB_'+dn+'_estimates');s=read('results/MSBB_'+dn+'_diagnostics')
 assert r.gene.equals(s.gene) and r.axis.equals(s.axis)
 y=r.merge(s.drop(columns='M1_q'),on=['gene','axis'],validate='one_to_one')
 tmax=y.loc[y.M1_tq<.05,'M1_t'].max()
 assert (y.M1_tq.lt(.05)<=y.M1_q.lt(.05)).all()
 batches=[]
 for ax in axes:
  de=pd.read_table('private/LODO_'+dn+'_'+ax+'.tsv.gz',keep_default_na=False,float_precision='round_trip')
  n=de.omitted.nunique();de['tp']=2*stats.t.sf(abs(de.beta/de.se),n-4)
  a=y[(y.axis==ax)&(y.M1_tq<.05)].set_index('gene')
  good=a.index.isin(de.groupby('gene').tp.max().loc[lambda s:s<=tmax].index)&~a.flip.astype(bool)
  u=y[(y.axis==ax)&(y.M1_q<.05)]
  rd=de.join(u.set_index('gene').M1,on='gene');dd=rd[abs(rd.beta/rd.M1)<.7]
  reach.append([dn,ax,len(u),len(dd),dd.omitted.nunique(),dd.gene.nunique(),len(a),a.restriction.sum(),(a.min_ratio<.7).sum(),good.sum(),a.restriction[good].sum(),(a.min_ratio[good]<.7).sum()])
  v=read('results/bootstrap_'+dn+'_'+ax)
  assert len(v)==399 and set(v.seed)==set(range(65001,65400))
  assert (v[v.status=='ok'].tests==len(u)).all();batches.append(v)
 for ax,v in zip(axes+['both'],batches+[None]):
  if ax=='both':
   a,b=batches
   assert a.seed.equals(b.seed) and a.status.equals(b.status) and a.core_n.equals(b.core_n)
   v=a.copy()
   v[['tests','lodo','region']]+=b[['tests','lodo','region']]
   v['diff']=(v.region-v.lodo)/v.tests
   save(v,'results/bootstrap_'+dn+'_both')
  valid=v[v.status=='ok'];np.testing.assert_allclose(valid['diff'],(valid.region-valid.lodo)/valid.tests)
  g=y if ax=='both' else y[y.axis==ax]
  t=g[g.M1_q<.05]
  bo.append([dn,ax,len(t),len(v),len(valid),len(v)-len(valid),t.restriction.mean()-(t.min_ratio<.7).mean(),*np.quantile(valid['diff'],[.025,.5,.975]),sum(valid['diff']>0)])
  for tag,j in [('M1',t),('strict',t[t.strict.eq(True)])]:
   e=j[j.restriction];lo=j[j.min_ratio<.7]
   un.append([dn,ax,tag,len(j),j.gene.nunique(),len(e),e.gene.nunique(),len(lo),lo.gene.nunique(),(j.B_se>abs(j.M1)/stats.norm.isf(j.cutoff/2)).sum(),(j.B_p>j.cutoff).sum(),abs(j.B/j.M1).min(),abs(j.B/j.M1).max(),abs(j.B/j.A).min(),abs(j.B/j.A).max()])
   if ax=='both':
    for k,vv in [('panel',j),('events',e)]:allsets[dn,tag,k]=set(zip(vv.gene,vv.axis))
    z=j[['gene','axis','M1','M2','M3','M4','A','B','min_ratio','max_P','strict','restriction','matched','B_A','B_A_se','B_A_p','B_A_q','ratio_M3_M1','ratio_M4_M1','ratio_B_M1']].copy()
    if tag=='M1':save(z,'results/Discoveries_'+dn)
   for tg in ['M1','M2','M3','M4','Int']:
    con.append([dn,ax,tag,tg,int((j[tg+'_lambda']==0).sum()),len(j)])
for tag in ['M1','strict']:
 for lab in ['panel','events']:
  a=allsets['A',tag,lab];b=allsets['B',tag,lab]
  details.append([tag,lab,len(a),len(b),len(a&b),len(a|b)])
for n,z,h in [('overlap',details,'stage group DesignA DesignB shared union'),('gene_counts',un,'design axis stage N genes events event_genes LODO LODO_genes se_only_loss B_loss min_B_M1 max_B_M1 min_B_A max_B_A'),('boundary',con,'design axis stage model zero N'),('bootstrap_summary',bo,'design axis N planned valid insufficient_support observed low median high positive'),('t_reference',reach,'design axis N deletion_events influential_donors affected_pairs t_M1 t_region t_LODO t_strict t_strict_region t_strict_LODO')]:
 save(pd.DataFrame(z,columns=h.split()),'results/'+n)
print(read('results/bootstrap_summary').to_string(index=False));print(read('results/overlap').to_string(index=False))
