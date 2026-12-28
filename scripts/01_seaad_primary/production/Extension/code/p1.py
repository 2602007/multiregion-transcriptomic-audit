from common import *
from scipy.stats import spearmanr
def stress():
 df=read(O/'stress.tsv');v=[]
 for model,g in df.groupby('model'):
  y=g[g.status==0];d=y.beta-y.truth;ok=abs(d)<=Z*y.se;cov=ok.sum();n=len(y);N=len(g)
  s=abs(y.beta)>Z*y.se
  v.append([model,N,n,N-n,(N-n)/N,*ci(N-n,N),cov,cov/n,*ci(cov,n),cov/N,d.mean(),np.sqrt(np.mean(d*d)),y.se.mean(),y.beta.std(),s.mean(),g.smd_tau.median(),g.smd_pH.median()])
 save(pd.DataFrame(v,columns='model attempts valid failed failure failureL failureU covered coverage L U coverage_total bias rmse se_mean empirical_sd reject tau_smd pH_smd'.split()),'stress_summary')
 g=df.assign(hit=abs(df.beta-df.truth)<=Z*df.se).query('status==0').pivot(index='rep',columns='model',values='hit').dropna().astype(int)
 out=g.adjust_pH-g.omit_pH
 save(pd.DataFrame([dict(n=len(g),gain=(out==1).sum(),loss=(out==-1).sum(),diff=out.mean(),mcse=out.sem())]),'stress_paired')
def bench():
 h=read(F/'comparisons.tsv');l=read(O/'lme.tsv').rename(columns={'se':'lme_se','b':'lme_beta'})
 a=h.merge(l,on='idx',validate='1:1')
 a['lme_p']=2*norm.sf(abs(a.lme_beta/a.lme_se))
 a['difference']=a.lme_beta-a.beta;a['se_ratio']=a.lme_se/a.se
 for k,p,be in [('nb','p','beta'),('lme','lme_p','lme_beta')]:
  a[k+'_pass']=(a[p]<=a.cutoff).where(a[p].notna())
  r=abs(a[be]/a.M1_beta)
  a[k+'_class']=np.select([r.isna(),r.lt(.70),r.gt(1.30)],['unavailable','lower','higher'],'middle')
 a['switch']=a.nb_pass.ne(a.lme_pass).where(a.beta.notna()&a.lme_beta.notna())
 save(a['idx gene cell axis strict M1_beta M1_se cutoff status beta se p lme_beta lme_se lme_p difference se_ratio boundary sd optimizer nb_pass lme_pass nb_class lme_class switch'.split()],'benchmark')
 rows=[]
 for name,t in [('all',a),('strict',a[a.strict])]:
  for cell,u in [('all',t),*t.groupby('cell')]:
   for ax,z in [('both',u),*u.groupby('axis')]:
    gg=z.dropna(subset=['beta','lme_beta'])
    for flag,g in [('converged',gg),('interior',gg[gg.boundary==False])]:
     yes=g.p<=g.cutoff;ll=g.lme_p<=g.cutoff
     rows.append([name,cell,ax,flag,len(z),z.beta.isna().sum(),z.lme_beta.isna().sum(),z.boundary.sum(),len(g),np.median(g.difference),np.median(abs(g.difference)),np.quantile(abs(g.difference),.9),np.sqrt(np.mean(g.difference**2)),g.se_ratio.median(),spearmanr(g.beta,g.lme_beta).statistic,sum(g.beta*g.lme_beta<0),sum(yes&ll),sum(yes&~ll),sum(~yes&ll),sum(~yes&~ll),sum(g.nb_class!=g.lme_class),sum(g.nb_class=='lower'),sum(g.lme_class=='lower'),sum(g.nb_class=='higher'),sum(g.lme_class=='higher')])
 save(pd.DataFrame(rows,columns='scope cell axis fits total nb_fail lme_fail boundary joint median_diff median_abs p90_abs rms median_seratio spearman sign_flip both nb_only lme_only neither class_switch nb_atten lme_atten nb_amp lme_amp'.split()),'benchmark_summary')
def rcheck():
 r=read(O/'R_checks.tsv')
 m=read(O/'mask_NB2_fits.tsv.gz').rename(columns={'slot':'index'})
 t=read(O/'stress.tsv').rename(columns={'rep':'index','model':'type'})
 df=pd.concat([r[r.type=='mask'].merge(m,on=['index','scheme','method','draw'],validate='1:1'),r[r.type!='mask'].merge(t,on=['index','type'],validate='1:1')])
 assert len(df)==len(r)
 df['dif_beta']=abs(df.beta-df.R_beta);df['dif_se']=abs(df.se-df.R_se)
 save(df,'solver_check')
 print(df.groupby('type')[['dif_beta','dif_se']].max())
if __name__=='__main__':stress();bench();rcheck()
