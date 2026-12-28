from pathlib import Path as P
import numpy as np,pandas as pd,duckdb,sys,hashlib,subprocess as sp,os,concurrent.futures as cf,time,urllib.parse
os.umask(0o077)
root=P('../../..'); loc=root/'N01/local'; out=P('results')
def frame():
 x=pd.read_table(root/'tables/S8_common_unique.tsv.gz',keep_default_na=False).query("region=='allregions' and RNA_axis=='nrad' and protein_test=='D2.04' and cell in ['Exc','Inh','Ast','Oli','Mic','Opc']")
 assert len(x)==13267 and x.gene.nunique()==3915 and not x.duplicated(['gene','cell']).any()
 gm=duckdb.read_parquet(str(loc/'metadata/gene_map.parquet')).df()
 assert gm.gene_symbol.is_unique and gm.gene_column.is_unique and len(gm)==36601
 order=np.random.default_rng(20261225).permutation(sorted(set(x.gene)&set(gm.gene_symbol)))
 ordered=pd.DataFrame({'gene':order,'rank':np.arange(1,len(order)+1)})
 return x,gm,ordered.merge(gm[['gene_symbol','gene_column']],left_on='gene',right_on='gene_symbol',validate='1:1')
def fetch(col):
 dest=P('inputs/counts')/(col+'.parquet'); old=loc/'counts_by_gene'/('gene='+col)/'data.parquet'
 if old.exists() or dest.exists():return True
 url='https://sea-ad-single-cell-profiling.s3.us-west-2.amazonaws.com/Multiregion_2026/viewer/SEAAD_multiregion/counts_by_gene/gene='+urllib.parse.quote(col,safe='')+'/data.parquet'
 tmp=dest.with_suffix('.part');h=dest.with_suffix('.hdr')
 cmd=['curl','-sfS','--connect-timeout','16','--max-time','100','--retry','1','-D',str(h),'-o',str(tmp),url]
 r=sp.run(cmd)
 if r.returncode:return False
 et=[s.split(':',1)[1].strip().strip('"') for s in h.read_text().splitlines() if s.lower().startswith('etag:')]
 b=tmp.read_bytes()
 if not et or hashlib.md5(b).hexdigest()!=et[-1] or b[:4]!=b[-4:] or b[:4]!=b'PAR1':return False
 dest.write_bytes(b);h.unlink();tmp.unlink()
 return True
if __name__=='__main__':
 _,_,a=frame();a.to_csv('results/draw_order.tsv',sep='\t',index=False)
 dest=P('inputs/counts');dest.mkdir(exist_ok=True)
 n=int(sys.argv[1]);assert 0<n<=len(a);print(len(a),n,flush=True)
 with cf.ThreadPoolExecutor(10) as pool:
  for i,r in enumerate(pool.map(fetch,a.gene_column[:n]),1):print(i,r,time.strftime('%T'),flush=True)
