from nb import *
bad=read(O/'mask_NB2_fits.tsv.gz').query('status!=0').iloc[0]
for cl,d,ids,j,m,q in setup_core():
 if q.loc[bad.slot,'cell']!=cl:continue
 g=d.copy()
 g['r']=j+1;g['y']=g['g'+str(bad.slot)]
 g=g[m[bad.scheme,bad.method][bad.draw]]
 g[['id','age','sex','pmi','multi','lib','y','r',*axes]].to_csv('private/fail_raw.tsv',sep='\t',index=False)
 P('private/fail_axis.txt').write_text(q.loc[bad.slot,'axis']+'\n')
 print(bad.draw,bad.slot,cl,q.loc[bad.slot,'gene'],q.loc[bad.slot,'axis'])
