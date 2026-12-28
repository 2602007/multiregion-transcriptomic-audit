from analysis import *
from hashlib import sha256
def check_more():
 pre=rd('phase1_precheck_ga80.tsv')
 init=rd('../Phase0/results/benchmark_detail.tsv').query("GA_status=='score'")
 b=init.merge(pre,on=key,validate='1:1')
 assert len(b)==80 and (b.beta==b.fast_beta).all()
 assert b.cell.value_counts().to_dict()=={'Exc':56,'Inh':24}
 y=table('ga80_attempts').query("valid=='OK'").merge(pre,left_on='j',right_on='test')
 assert abs(y.beta-y.fast_beta).max()<1e-4 and (y.beta*y.fast_beta>0).all()
 for r in table('prior_sources').itertuples():
  assert sha256(P(r.path).read_bytes()).hexdigest()==r.sha256
 assert table('endpoint_audit').eligible.sum()==0
 print('PASS prior evidence hashes, initial keys, all converged starts')
 s=table('smith_rows');pages={}
 assert not s.duplicated(['ensembl','cell','axis']).any()
 for a in s.itertuples():
  k,j=a.locator.split(' p')[1].split(':L')
  if k not in pages:pages[k]=P('inputs/refs/pages/%03d.txt'%int(k)).read_text().splitlines()
  line=pages[k][int(j)-1].split()
  assert line[0]==a.ensembl and line[5]==a.gene and float(line[2])==a.printed_logFC and float(line[6])==a.printed_padj
 assert (s.variance_rank>3).all() and (s.printed_logFC.abs()>=.25).all() and (s.printed_padj<=.05).all()
 print('PASS Smith PDF page, Ensembl, symbol, effect, displayed adjusted P for',len(s),'selected rows')
def check_final():
 check_more()
 b=table('deep');h=table('reference_members')
 for row in table('reference_profiles').itertuples():
  if row.subset not in ('member','nonmember'):continue
  x=b[(b.family==row.family)&(b.gene.isin(set(h[h.set==row.set].gene))==(row.subset=='member'))]
  assert len(x)==row.n and x.ld_all_pass.sum()==row.strict
  for k in ('M3','M4'):
   assert getattr(row,k+'_survive')==sum((x[k+'_q']<.05)&(x[k+'_beta']*x.M1_beta>0))
   assert getattr(row,k+'_tail_nominal')==sum(x[k.lower()+'_tail']<=.05)
  assert row.dual_atten==sum(abs(x.dual_beta)<.7*abs(x.M1_beta))
 r=table('random_balance')
 assert (r.groupby(['cell','axis']).size()==101).all() and r.groupby(['cell','axis']).n.nunique().eq(1).all()
 for v in table('synchronized_tail').itertuples():
  z=table('synchronized_draws').query('family==@v.family')
  assert len(z)==100 and abs(v.empirical_tail-(1+sum(z.strict_any_vs_M1>=v.observed))/101)<1e-10
 print('PASS reference survival, draw sizes, synchronized empirical test')
 q=table('cross_omics').query("cell=='ALL'")
 for v in table('backlink_matched').itertuples():
  t=q[(q.axis==v.axis)&(q.RNA==v.RNA)].set_index('stage')
  assert v.n_to==t.at[v.stage,'n']
  assert np.isclose(v.delta,t.at[v.stage,v.metric]-t.at['M1',v.metric],equal_nan=True)
 print('PASS matched backlink changes')
 for v in table('event_summary').itertuples():
  z=b[b.family==v.family]
  if v.axis!='both':z=z[z.axis==v.axis]
  i=z[z.ld_support>=(z.ld_actual if v.LODO=='strict' else 80)]
  loss=(i.M3_q>=.05)|(i.M4_q>=.05)|(i.M3_beta*i.M1_beta<=0)|(i.M4_beta*i.M1_beta<=0)
  atten=(i.M3_beta.abs()<.7*i.M1_beta.abs())|(i.M4_beta.abs()<.7*i.M1_beta.abs())
  j=i[{'atten_either':atten,'lost_either':loss,'loss_or_atten':loss|atten}[v.event]]
  u=j.dropna(subset=['m3_tail','m4_tail'])
  assert len(z)==v.M1 and len(i)==v.passed and len(j)==v.joint and len(u)==v.both_valid
  assert v.nominal==sum(u[['m3_tail','m4_tail']].min(axis=1)<=.05) and v.BH==sum(u[['m3_tail_q','m4_tail_q']].min(axis=1)<.05)
 for v in table('threshold_sensitivity').itertuples():
  assert v.BH_loss==v.sign_loss+v.same_fails_both+v.same_only_tighter_BH
  assert v.attenuation==v.BH_loss_and_atten+v.BH_pass_but_atten
 print('PASS alternate denominators, severe attenuation, nominal vs adjusted, cutoff decomposition')
 for x in rd('Claim_sources.tsv').itertuples():
  for f in (x.result,x.upstream,x.producer):assert P(f).exists(),f
 print('PASS all listed claim sources and producers resolve')
