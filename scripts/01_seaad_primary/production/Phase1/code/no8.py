from bridge import *
u=pd.read_table('results/stage_A.tsv')
q=u[(u.model=='M1')&(u.q_no8<.05)&~(u.q<.05)]
put(q,'new_no8')
if len(q):
 d,z,ix=layout()
 invoke(d,design(d),z,ix,q,['code/no8.R'])
