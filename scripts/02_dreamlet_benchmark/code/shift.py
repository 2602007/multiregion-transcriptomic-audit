"""Descriptive follow-up after observing differences in B/M1 cutoffs. No model fitting."""
import pandas as pd,numpy as np
k=['cell','gene','axis']
read=lambda f:pd.read_table(f+'.tsv',keep_default_na=False,na_values=['NA'],float_precision='round_trip')
v=read('../sea/results/comparisons').query('strict and status==0').set_index(k)
for label,j in [('DL_M1',1),('DL_B',9)]:
 u=pd.concat(read('fits/%02d'%(j+10*i+l)) for i in range(5) for l in range(2)).set_index(k,verify_integrity=True)
 v[label]=u.beta.where(u.valid)
 v[label+'_p']=u.p.where(u.valid)
v=v.dropna(subset=['DL_M1','DL_B']); assert (v.DL_M1!=0).all() and (v.M1_beta!=0).all()
v['r_N']=abs(v.beta/v.M1_beta); v['r_D']=abs(v.DL_B/v.DL_M1)
v['factor_B']=abs(v.DL_B/v.beta);v['factor_M1']=abs(v.DL_M1/v.M1_beta)
assert np.allclose(v.r_D/v.r_N,v.factor_B/v.factor_M1)
def f(r):return np.select([r<.70,r>1.30],['lower','higher'],'within')
v['NB2']=f(v.r_N); v['DL']=f(v.r_D)
v['M1_support']=v.DL_M1_p<=v.cutoff
v['M1_abs']=abs(v.DL_M1)
v['smaller_den']=v.factor_M1<1
v['larger_num']=v.factor_B>1
v['both_changes']=v.larger_num&v.smaller_den
v['below_0_01']=v.M1_abs<.01
v['flip_cross_M1']=v.DL_M1*v.M1_beta<0
v['flip_within_DL']=v.DL_M1*v.DL_B<0
v['group']=v.NB2+'_'+v.DL
v=v.reset_index()
v=v[k+['group','M1_beta','DL_M1','beta','DL_B','DL_M1_p','M1_support','r_N','r_D','factor_B','factor_M1','M1_abs','smaller_den','larger_num','both_changes','below_0_01','median_umi','flip_cross_M1','flip_within_DL']]
v.to_csv('results/Dreamlet_shift_details.tsv',index=False,sep='\t')
g=[]
for label,w in [('all',v)]+list(v.groupby('group'))+[('higher_DL_only / '+s,x) for s,x in v[v.group=='within_higher'].groupby('cell')]+[('higher_DL_only / '+s,x) for s,x in v[v.group=='within_higher'].groupby('axis')]:
 g.append(dict(group=label,n=len(w),**{j:int(w[j].sum()) for j in ['M1_support','smaller_den','larger_num','both_changes','below_0_01','flip_cross_M1','flip_within_DL']},**{j+'_med':w[j].median() for j in ['r_N','r_D','factor_B','factor_M1','M1_abs','median_umi']},M1_abs_min=w.M1_abs.min()))
a=pd.DataFrame(g)
a.to_csv('results/Dreamlet_shift_summary.tsv',index=False,sep='\t')
print(a.round(4).to_string(index=False))
