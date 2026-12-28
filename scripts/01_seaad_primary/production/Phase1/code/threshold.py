from analysis import *
def audit():
 x=table('deep')
 rows=[]
 for f,g in x.groupby('family'):
  for label,w in [('all_M1',g),('strict',g[g.ld_all_pass==1]),('high',g[g.ld_atleast80==1])]:
   for m,b in [('M2','M1'),('M3','M1'),('M4','M1'),('M3','M2'),('M3','M4')]:
    t=w[w[m+'_p'].notna()&w[b+'_p'].notna()]
    bm=t[m+'_beta'];bb=t[b+'_beta']
    ceiling=t.cutoff
    same=bm*bb>0
    pass1=same&(t[m+'_p']<=ceiling)
    pass2=same&(t[m+'_q']<.05)
    atten=abs(bm)<.7*abs(bb)
    # exact diagnostic partition. Tightening is only counted for same-sign estimates that still pass the old cutoff.
    row=[f,label,b,m,len(w),len(t),sum(~pass2),sum(~same),sum(same&~pass1&~pass2),sum(~pass2&pass1),sum(atten),sum((~pass2)&atten),sum(pass2&atten),sum(~pass1),sum((~pass1)&~atten&same&(t[m+'_se']>t[b+'_se'])),(abs(bm/bb)).median(),(t[m+'_se']/t[b+'_se']).median()]
    assert row[6]==sum(row[7:10])
    rows.append(row)
 put(pd.DataFrame(rows,columns='family subset baseline target selected valid BH_loss sign_loss same_fails_both same_only_tighter_BH attenuation BH_loss_and_atten BH_pass_but_atten frozen_loss frozen_loss_stable_effect_higher_SE median_ratio median_SE_ratio'.split()),'threshold_sensitivity')
