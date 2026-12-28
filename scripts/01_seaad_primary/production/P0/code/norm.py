from base import *
l,_,_=data()
gm=tab(T/'results/gene_manifest.tsv')
assert len(gm)==3914
y=counts(gm)
for c in cls:
 d=l[l.cell==c];z=y[d.ix]
 # Median across genes of sample / positive-count geometric mean, excluding zero counts.
 v=np.where(z>0,z,np.nan);ok=np.isfinite(v).mean(0)>=.8
 u=np.log(v[:,ok]);sf=np.exp(np.nanmedian(u-np.nanmean(u,axis=0),axis=1));sf*=np.median(d.lib)/np.median(sf)
 pd.DataFrame({'alt':sf}).to_csv(Q/f'{c}_norm.tsv',sep='\t',index=False)
 print(c,ok.sum(),np.corrcoef(np.log(sf),np.log(d.lib))[0,1])
