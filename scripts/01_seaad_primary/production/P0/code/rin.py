from base import *
l,m,z=data();pool,keep=masks(l);v=pd.read_excel(next(P('../../N01/local').glob('*072524.xlsx')),usecols=[D,'RIN'])
rin=m[[D]].merge(v,on=D,how='left',validate='1:1').RIN.astype(float)
assert len(rin)==84 and rin.notna().all()
np.savetxt(Q/'rin.tsv',rin.values)
o=[]
for i,c in enumerate(cls):
 k=keep[0,:,i];a=rin[k];b=rin[pool[:,i]&~k]
 o.append([c,len(a),len(b),a.mean(),b.mean(),a.std(),b.std(),(a.mean()-b.mean())/np.sqrt((a.var()+b.var())/2)])
put(pd.DataFrame(o,columns='cell kept lost mean_kept mean_lost sd_kept sd_lost smd'.split()),'rin')
