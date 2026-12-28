from get import *
import re
base=P('../Phase0');a=pd.read_table(base/'results/draw_order.tsv',keep_default_na=False)
path=P('inputs/genes');path.mkdir(exist_ok=True)
url='https://sea-ad-single-cell-profiling.s3.us-west-2.amazonaws.com/Multiregion_2026/viewer/SEAAD_multiregion/counts_by_gene/gene='
def src(c):
 assert '/' not in c and '..' not in c
 for p in [loc/'counts_by_gene'/('gene='+c)/'data.parquet',base/'inputs/counts'/(c+'.parquet')]:
  if p.exists():return p
 return path/(c+'.parquet')
def one(c):
 p=src(c)
 if p.exists():return 1
 q=p.with_suffix('.part');h=p.with_suffix('.hdr')
 for j in range(5):
  cmd=['curl','-sf','--connect-timeout','18','--max-time','140','-C','-','-D',str(h),'-o',str(q),url+urllib.parse.quote(c,safe='')+'/data.parquet']
  r=sp.run(cmd)
  if q.exists() and h.exists():
   b=q.read_bytes();et=re.findall('(?im)^etag: *"([^"]+)"',h.read_text())
   if et and hashlib.md5(b).hexdigest()==et[-1] and b[:4]==b[-4:]==b'PAR1':
    q.rename(p);h.unlink();return 1
   if r.returncode==0 or r.returncode==33:q.unlink()
  time.sleep(1+j*3)
 print('missing',c,flush=True);return 0
if __name__=='__main__':
 for iteration in range(3):
  missing=[c for c in a.gene_column if not src(c).exists()]
  print(time.ctime(),len(missing),'pending',flush=True)
  if not missing:break
  with cf.ThreadPoolExecutor(24) as pool:
   total=0
   for f in cf.as_completed([pool.submit(one,c) for c in missing]):
    total+=f.result()
    if total%50==0:print(time.ctime(),total,'done',flush=True)
 assert all(src(c).exists() for c in a.gene_column)
 print(time.ctime(),'complete',flush=True)
