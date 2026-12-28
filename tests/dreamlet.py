import pandas as pd,numpy as np
def rd(s):return pd.read_table('results/Dreamlet_'+s+'.tsv')
d=rd('strict');s=rd('fit_QC')
assert len(s)==50 and s.valid.sum()==194570 and s.failed.sum()==0
assert len(d)==2821 and d.joint_shift.sum()==d.joint_restriction.sum()==2820
x=d[d.joint_restriction]
assert (x.nb_event.sum(),x.dl_event.sum(),(x.nb_event&x.dl_event).sum())==(467,440,369)
assert ((x[['DL_M3','DL_M4']].abs().max(axis=1)>1.3*x.DL_M1.abs()).sum())==3
x=d[d.joint_shift]
a=abs(x.beta/x.M1_beta-1)>.30;b=abs(x.DL_B/x.DL_M1-1)>.30
assert (a.sum(),b.sum(),(a&b).sum())==(23,130,21)
print('PASS 50 strata, 194570 estimates / 369 shared restriction events / 21 shared B changes')
