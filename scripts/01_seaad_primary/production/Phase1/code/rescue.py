from prepare import *
q=P('../Phase0')
z0=pd.read_table(q/'results/benchmark_detail.tsv')
f=z0[z0.GA_status=='score']
assert len(f)==80
d,z,ix=layout()
m={}
a=pd.read_table(q/'results/benchmark_draw.tsv')
for g in a.gene.unique():
 p=q/'inputs/counts'/(g+'.parquet')
 y=read(p);assert y.sample_id.equals(z.sample_id)
 m[g]=np.bincount(ix,weights=y.summed_counts)[1:].astype('int64')
sp.run(['Rscript','--vanilla','code/rescue.R'],input=pd.concat([design(d),pd.DataFrame(m)],axis=1).to_csv(sep='\t',index=False),text=True,check=True)
