from sim import *
setup()
D=Q/'check';D.mkdir(exist_ok=True)
cases=[]
def save(row,r,keys,loo=False,ext=False):
 info,model,a,core,complete=make(row,r)
 sid=row[0];orig=np.load(Q/f'block_{sid:03}_{r//100*100:04}.npy')[r%100]
 for key in keys:
  mask={'1':a,'2':core,'3':complete&core,'4':complete,'eq':a}[key]
  x,i,o,y,j=model(mask,key=='eq')
  dat=pd.DataFrame(np.c_[i,j,o,y,x])
  tag=f'{sid}_{r}_{key}'
  dat.to_csv(D/(tag+'.tsv'),sep='\t',index=False,header=False)
  k={'1':13,'2':19,'3':22,'4':25,'eq':28}[key]
  cases.append([tag,sid,r,key,*orig[k:k+3],int(loo),orig[16],int(ext and key!="eq")])
for row in grid().itertuples(index=False,name=None):
 sid=row[0]
 if not (Q/f'block_{sid:03}_0000.npy').exists():continue
 save(row,7,['1','2','3','4']+(['eq'] if sid<50 else []),ext=sid in [0,1,2,5,13,17,21,25,40,42,44,48,49,50,56,62,64,65,67,68,74,75,78,80])
 save(row,41,['1'])
 if sid in [1,13,21,64,67,70,75,79]:
  for flag in [0,1]:
   for start in range(0,1000,100):
    if not (Q/f'block_{sid:03}_{start:04}.npy').exists():break
    t=np.load(Q/f'block_{sid:03}_{start:04}.npy')
    z=t[(t[:,16]==flag)&~np.isin(t[:,1],[7,41])]
    if len(z):
     save(row,int(z[0,1]),['1'],True);break
pd.DataFrame(cases,columns='tag sid rep model status beta se loo passed external'.split()).to_csv(D/'index.tsv',sep='\t',index=False,na_rep='NA')
print(len(cases))

