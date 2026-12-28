from common import *
rows=[];dec=[];gates=[];decomp=[];wout=[];inf=[];cal=[];fits=[];checks=[]
for dn in 'AB':
 r=read('results/MSBB_'+dn+'_estimates');assert not r.isna().any().any()
 q=read('results/MSBB_'+dn+'_slopes');w=read('results/weights').query('design==@dn').set_index('region')
 tv=abs(w.wA-w.wB).sum()/2
 Q=q.pivot(index=['gene','axis'],columns='region',values='beta').loc[pd.MultiIndex.from_frame(r[['gene','axis']]),w.index].values
 for a in 'ABC':np.testing.assert_allclose(Q@w['w'+a].values,r[a],atol=1e-11)
 assert (abs(r.B_A)<=tv*np.ptp(Q,axis=1)+1e-12).all()
 for key in ['M1','M2','M3','M4','M1c','Int','adj','adjM3','adjM4','adjInt']:
  for ax,part in r.groupby('axis'):
   fits.append([dn,ax,key,len(part),int(part[key+'_lambda'].isna().sum()),int(part[key+'_lambda'].eq(0).sum())])
 cut=r.loc[r.M1_q<.05,'M1_p'].max()
 tab=[]
 for ax in axes:
  l=pd.read_table('private/LODO_'+dn+'_'+ax+'.tsv.gz',keep_default_na=False,float_precision='round_trip')
  target=r[(r.axis==ax)&(r.M1_q<.05)].set_index('gene')
  L=l.join(target[['M1','M1_p']],on='gene');L['ratio']=abs(L.beta/L.M1);L['change']=np.sign(L.beta)!=np.sign(L.M1)
  assert len(L)==(87 if dn=='A' else 107)*len(target) and not L.duplicated(['gene','omitted']).any() and not L.isna().any().any()
  p=L.groupby('gene').agg(n_lodo=('beta','size'),min_ratio=('ratio','min'),max_P=('p','max'),flip=('change','max'),var0=('variance_ratio',lambda z:int(z.eq(0).sum())))
  p['strict']=(p.max_P<=cut)&~p.flip;p['axis']=ax
  tab.append(p.reset_index())
  influence=L.assign(passP=L.p<=cut,atten=L.ratio<.7).groupby('omitted').agg(n_removed=('n_removed','first'),atten=('atten','sum'),min_ratio=('ratio','min'),P_pass=('passP','sum')).reset_index()
  save(influence,'private/influence_'+dn+'_'+ax)
  inf.append([dn,ax,len(L),L.variance_ratio.eq(0).sum(),influence.n_removed.min(),influence.n_removed.max(),influence.atten.max(),(influence.atten>0).sum()])
  for i in list(L.nsmallest(2,'ratio').index)+list(L.sample(6,random_state=514).index):
   z=L.loc[i];checks.append([dn,ax,z.gene,z.omitted,z.beta,z.se])
 d=r.merge(pd.concat(tab),on=['axis','gene'],how='left',validate='one_to_one')
 d['cutoff']=cut
 for num,den in [('M2','M1'),('M3','M1'),('M4','M1'),('M3','M2'),('M1c','M1'),('M2','M1c'),('A','M1'),('B','A'),('B','M1'),('C','B'),('adjM3','adj'),('adjM4','adj'),('adjB','adj')]:
  d['ratio_'+num+'_'+den]=abs(d[num]/d[den])
 d['restriction']=(d.ratio_M3_M1<.7)|(d.ratio_M4_M1<.7)
 d['matched']=(d.ratio_M3_M2<.7)|(d.ratio_M4_M1<.7)
 d['adj_event']=(d.ratio_adjM3_adj<.7)|(d.ratio_adjM4_adj<.7)
 save(d[['gene','axis','M1_q','cutoff','n_lodo','min_ratio','max_P','flip','strict','var0','restriction','matched','adj_event']+[s for s in d if s.startswith('ratio_')]],'results/MSBB_'+dn+'_diagnostics')
 for ax in ['both']+axes:
  g=d if ax=='both' else d[d.axis==ax]
  for stage,u in [('all',g),('M1',g[g.M1_q<.05]),('strict',g[g.strict.eq(True)])]:
   N=len(u);assert N
   for a,b in [('M1','A'),('A','B'),('M1','B'),('M1','M2'),('M1','M3'),('M1','M4'),('B','C')]:
    ra=abs(u[b]/u[a]);delta=abs(u[b]-u[a])
    for mode,suf,t in [('fixed','_p',cut),('ownBH','_q',.05)]:
     h=(u[a+suf]<=t) if mode=='fixed' else (u[a+suf]<t)
     m=(u[b+suf]<=t) if mode=='fixed' else (u[b+suf]<t)
     dec.append([dn,ax,stage,a,b,mode,N,t,h.sum(),m.sum(),(h&~m).sum(),(~h&m).sum(),(h!=m).sum(),(ra<.7).sum(),(ra>1.3).sum(),(u[b]*u[a]<0).sum(),delta.median(),delta.quantile(.9),abs(ra-1).median()])
   wout.append([dn,ax,stage,N,tv,abs(u.B_A).median(),abs(u.B_A).quantile(.9),u.B_A_se.median(),(u.B_A_p<.05).sum(),(u.B_A_q<.05).sum(),(u.C_B_q<.05).sum(),(u.B_se/u.M1_se).median(),abs(u.A-u.M1).median(),abs(u.B-u.M1).median()])
   for path,z1,z2,z3 in [('restriction',u.M1,u.M2,u.M3),('weight',u.M1,u.A,u.B)]:
    low=abs(z3/z1)<.7; high=abs(z3/z1)>1.3
    for kind,hit,one,two,direction in [('down',low,abs(z2/z1)<.7,abs(z3/z2)<.7,(abs(z2)<abs(z1))&(abs(z3)<abs(z2))),('up',high,abs(z2/z1)>1.3,abs(z3/z2)>1.3,(abs(z2)>abs(z1))&(abs(z3)>abs(z2)))]:
     decomp.append([dn,ax,stage,path,kind,N,hit.sum(),(hit&one&~two).sum(),(hit&~one&two).sum(),(hit&one&two).sum(),(hit&~one&~two).sum(),(hit&direction).sum()])
   cal.append([dn,ax,stage,N,(u.M1_tq<.05).sum(),(u.adj_q<.05).sum(),u.adj_event.sum(),(u.restriction!=u.adj_event).sum(),((u.ratio_adjB_adj<.7)|(u.ratio_adjB_adj>1.3)).sum(),(u.ratio_M1c_M1<.7).sum(),(u.ratio_M2_M1c<.7).sum(),(u.ratio_M2_M1<.7).sum()])
   if stage=='all':continue
   assert u.min_ratio.notna().all()
   for t in [.60,.65,.70,.75,.80]:
    lo=u.min_ratio<t;m2=u.ratio_M2_M1<t;m3=u.ratio_M3_M1<t;m4=u.ratio_M4_M1<t;match=u.ratio_M3_M2<t
    reg=m3|m4;eq=match|m4
    gates.append([dn,ax,stage,t,N,lo.sum(),reg.sum(),eq.sum(),(reg.sum()-lo.sum())/N])
    if t==.7:
     loss=(u.M3_q>=.05)|(u.M4_q>=.05);fixed=(u.M3_p>cut)|(u.M4_p>cut)
     rows.append([dn,ax,stage,N,cut,u.min_ratio.min(),lo.sum(),m2.sum(),m3.sum(),m4.sum(),(m3&m4).sum(),reg.sum(),match.sum(),(match&m4).sum(),eq.sum(),(reg&eq).sum(),(reg&~lo).sum(),(~reg&lo).sum(),(reg&lo).sum(),(reg.sum()-lo.sum())/N,loss.sum(),(loss&~fixed).sum(),(loss&fixed).sum(),fixed.sum(),(reg&((u.ratio_B_M1<.7)|(u.ratio_B_M1>1.3))).sum()])
for name,ob,lbl in [
 ('restriction',rows,'design axis stage N raw_cut LODO_min LODO M2 M3 M4 intersect union M3_M2 same_intersect same_union shared region_only LODO_only both delta BH_loss BH_only BH_and_fixed fixed_loss overlap_B'),
 ('decisions',dec,'design axis stage ref target mode N cutoff ref_support target_support lost gained changed down up sign median_abs_diff p90_abs_diff median_relative_magnitude_change'),
 ('weights_summary',wout,'design axis stage N TVD median_AB p90_AB median_AB_SE AB_CI_excludes0 AB_BH CB_BH median_se_ratio median_M1A median_M1B'),
 ('thresholds',gates,'design axis stage threshold N LODO union same_union delta'),
 ('pathways',decomp,'design axis stage path direction N events first_only second_only both neither same_direction'),
 ('sensitivity',cal,'design axis stage N t_hits adjusted_hits adjusted_events switched_events adjusted_B_shift M1c_vs_M1 M2_vs_M1c M2_vs_M1'),
 ('lodo_summary',inf,'design axis fits zero_variance min_rows_removed max_rows_removed max_events_one_donor donors_with_event'),
 ('fit_status',fits,'design axis model attempted failed variance_at_zero'),
 ('../private/check_lodo',checks,'design axis gene omitted beta se')]:
 save(pd.DataFrame(ob,columns=lbl.split()),'results/'+name)
