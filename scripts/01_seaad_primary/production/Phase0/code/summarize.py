from prepare import *
import math
def readres(name):return pd.read_table(out/(name+'.tsv'))
def summary():
 a=pd.concat([readres(f'batch_{i:03d}') for i in [1,26,51,76]])
 key=['cell','gene','order','axis']
 f=readres('fast_001_100')
 assert len(a)==len(f)==1200
 a=a.rename(columns={k:'pilot_'+k for k in ['k','fast_status','fast_grad','fast_conv','fast_beta','fast_SE','fast_sec','wall_sec']})
 t=a.drop(columns=['abs_db','rel_SE']).merge(f,on=key,validate='1:1')
 assert len(t)==1200
 t['paired']=t.status.eq('OK')&t.GA_status.eq('OK')
 t['abs_db']=(t.beta-t.GA_beta).abs();t['rel_SE']=(t.SE/t.GA_SE-1).abs()
 t['flip']=(t.beta*t.GA_beta<0)&t.paired
 put(t.sort_values(key),'benchmark_detail')
 rows=[]
 for (c,e),r in [((c,'both'),s) for c,s in t.groupby('cell')]+[(('ALL','both'),t)]+list(t.groupby(['cell','axis']))+[(('ALL',e),s) for e,s in t.groupby('axis')]:
  p=r[r.paired]
  rows.append(dict(cell=c,axis=e,genes_within_class=r[['gene','cell']].drop_duplicates().shape[0],fits=len(r),nlminb_pass=(r.pilot_fast_status=='OK').sum(),BFGS_conv=r.conv.sum(),BFGS_pass=(r.status=='OK').sum(),GA_conv=r.GA_conv.sum(),GA_pass=(r.GA_status=='OK').sum(),paired=len(p),db_median=p.abs_db.median(),db_p95=p.abs_db.quantile(.95),db_max=p.abs_db.max(),SE_rel_median=p.rel_SE.median(),SE_rel_p95=p.rel_SE.quantile(.95),SE_rel_max=p.rel_SE.max(),flips=p.flip.sum(),fast_mean=r.seconds.mean(),GA_mean=r.GA_sec.mean(),fast_median=r.seconds.median(),GA_median=r.GA_sec.median(),fast_wall=f.wall_sec.iloc[0],GA_worker_sum=r.GA_sec.sum(),fast_worker_sum=r.seconds.sum(),speed_ratio=r.GA_sec.mean()/r.seconds.mean(),unique_genes=r.gene.nunique()))
 put(pd.DataFrame(rows),'benchmark_summary')
 put(pd.concat([t.groupby(['cell',k],dropna=False).size().reset_index(name='n').rename(columns={k:'status'}).assign(engine=k) for k in ['pilot_fast_status','status','GA_status']]),'failures')
 # Fitted, measurable throughput under 4 workers. GA time charged as 1/4 of summed task duration. 
 return t
def budget(t):
 x=readres('universe');ctl=readres('coverage').query("model=='M1'").set_index('cell')
 f=float(t.wall_sec.iloc[0])/len(t)
 # Average GA service time divided by 4; allow for observed competing work in this benchmark.
 ref=t.GA_sec.mean()/4
 rates=[]
 paths=[P('inputs/counts')/(g+'.parquet') for g in readres('sample_files').gene_column]
 span=max(p.stat().st_mtime for p in paths)-min(p.stat().st_mtime for p in paths)
 b=sum(p.stat().st_size for p in paths)
 dq=readres('DG_check').iloc[0]
 rates.append(dict(files=len(paths),seconds_first_last=span,bytes=b,bytes_per_second=b/span,bridge_pending=3914-130-6,bridge_pilot_mean_bytes=np.mean([p.stat().st_size for p in paths[:130]]),h5_pending_bytes=int(dq.all_files_bytes-dq.bytes)))
 rate=pd.DataFrame(rates);put(rate,'transfer')
 mb=rate.iloc[0]; h5=mb.h5_pending_bytes/mb.bytes_per_second/3600
 br=mb.bridge_pending*mb.bridge_pilot_mean_bytes/mb.bytes_per_second/3600
 rec=[]
 for col in ['bridge','all']:
  for n in [4,5,6]:
   y=x.set_index('cell').loc[cells[:n],col+'_est']
   for frac in [.01,.05,.1]:
    pairs=int(y.sum())*2
    active=int(np.ceil(pairs*frac))
    lodo=math.ceil((y*ctl.loc[y.index].donors).sum()/y.sum()*active)
    for reps in [50,100]:
     # 1 interaction model (cost allowance 2x), dual model (1x), curvature (1x), 2 matched models per draw.
     A=4*pairs; B=lodo+2*reps*active+4*active
     # Representative subset: 5 per cell x axis x 3 M1 strata, four designs for each.
     verify=5*n*2*3*4
     hours=(A*f+B*f+verify*ref)/3600
     io=br if col=='bridge' else h5
     rec.append(dict(universe=col,classes=n,pairs=pairs,M1_rate_scenario=frac,M1_selected=active,draws=reps,LODO_actual_expected=lodo,A_fits=A,B_fast_equivalents=B,GA_fits=verify,fast_wall_per_fit=f,GA_summed_per_four=ref,A_h=A*f/3600,B_h=B*f/3600,GA_h=verify*ref/3600,compute_h=hours,download_scenario_h=io,baseline_h=hours+io,buffered_h=1.5*hours+io,stress_h=2*(hours+io)))
 put(pd.DataFrame(rec),'budget')
if __name__=='__main__':budget(summary())
