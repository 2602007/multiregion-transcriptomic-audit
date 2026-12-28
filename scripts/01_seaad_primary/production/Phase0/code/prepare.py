from get import *
D='Donor ID';B='Brain Region';N='Number of nuclei';K=[D,B,'cell'];axes=['CPS_Global_ABeta','CPS_Global_pTau']
regions=['AnG','DFC','HIP','LEC','MEC','MTG'];core=['DFC','MEC','MTG'];cells=['Exc','Inh','Ast','Oli','Opc','MicroPVM']
def put(x,name):x.to_csv(out/(name+'.tsv'),sep='\t',index=False,na_rep='NA')
def read(path):
 return duckdb.read_parquet(str(path),file_row_number=True,hive_partitioning=False).order('file_row_number').df().drop(columns='file_row_number')
def derived(n):return read(loc/'derived'/(n+'.parquet'))
def layout():
 z=derived('supertype_counts')
 assert len(z)==117743 and z.sample_id.is_unique
 z.loc[z.Subclass=='OPC','cell']='Opc'
 z.loc[(z.Subclass=='Immune')&z.Supertype.str.startswith('Micro-PVM_'),'cell']='MicroPVM'
 z['multi_counts']=z.total_counts*(z.library_prep=='10xMultiome;GEX')
 d=z[z.cell.isin(cells)].groupby(K,sort=True)[[N,'total_counts','multi_counts']].sum().reset_index()
 d['multi']=d.multi_counts/d.total_counts
 ref=derived('design_only');r=ref.merge(d,on=K,validate='1:1')
 assert len(r)==len(ref) and all((r[k+'_x']==r[k+'_y']).all() for k in [N,'total_counts']) and np.allclose(r['library_fraction_10xMultiome;GEX'],r.multi)
 d=d[d[B].isin(regions)&(d[N]>=50)&(d.total_counts>0)].reset_index(drop=True)
 ix=z.merge(d[K].assign(idx=np.arange(1,len(d)+1)),on=K,how='left',sort=False,validate='m:1')
 assert ix.sample_id.equals(z.sample_id)
 return d,z,ix.idx.fillna(0).astype(int).to_numpy()
def design(d):
 s=derived('global_scores')[[D]+axes]; assert len(s)==84 and s[D].is_unique
 s[axes]=(s[axes]-s[axes].mean())/s[axes].std(ddof=1)
 v=derived('donor_covariates')[[D,'donor_sex','donor_age_value','PMI']]
 a=d.merge(v,on=D,validate='m:1').merge(s,on=D,validate='m:1')
 assert a[K].equals(d[K]) and not a.isna().any().any()
 a['id']=pd.factorize(a[D])[0]+1
 return a.rename(columns={B:'region','donor_age_value':'age','donor_sex':'sex','PMI':'pmi','total_counts':'lib'})[['id','cell','region','lib','age','pmi','sex','multi']+axes]
def coverage(d,x,gm):
 rows=[]
 for c in cells:
  f=d[d.cell==c];sub=f[f[B].isin(core)];complete=sub.groupby(D).size().loc[lambda x:x==3].index
  src=x[x.cell==('Mic' if c=='MicroPVM' else c)]
  for k,a in enumerate([f,sub,sub[sub[D].isin(complete)],f[f[D].isin(complete)]],1):
   rows.append([c,'M'+str(k),a[D].nunique(),len(a),a[B].nunique(),(a.groupby(D).size()>=2).sum(),a.groupby(B).size().min(),len(src),src.gene.isin(gm.gene_symbol).sum()])
 put(pd.DataFrame(rows,columns='cell model donors rows regions repeated min_per_region S8_same_class S8_symbol_match'.split()),'coverage')
def counts(g,col,z,idx):
 path=loc/'counts_by_gene'/('gene='+col)/'data.parquet'
 if not path.exists():path=P('inputs/counts')/(col+'.parquet')
 q=read(path)
 assert q.sample_id.equals(z.sample_id) and len(q)==len(z) and not q.isna().any().any()
 y=q.summed_counts.to_numpy()
 assert (y>=0).all() and (y==np.floor(y)).all() and (y<=z.total_counts).all()
 if g in z:assert np.array_equal(y,z[g])
 return np.bincount(idx,weights=y)[1:].astype('int64'),hashlib.sha256(path.read_bytes()).hexdigest()
def run(n,b,bench):
 x,gm,a=frame();d,z,idx=layout();design(d); coverage(d,x,gm)
 if n==0:return
 co=pd.read_table(out/'complement_order.tsv',keep_default_na=False)
 allg=pd.concat([a[['gene_symbol','gene_column','rank']].iloc[:n].assign(stratum='bridge'),co[['gene_symbol','gene_column','rank']].iloc[:b].assign(stratum='other')])
 assert len(allg)==n+b
 count={};sha=[]
 for g,col,rank,st in allg.itertuples(index=False,name=None):
  count[g],sig=counts(g,col,z,idx);sha.append([g,col,rank,st,sig])
 put(pd.DataFrame(sha,columns=['gene','gene_column','rank','stratum','sha256']),'sample_files')
 m=pd.DataFrame(count);results=[];draw=[]
 for c in cells:
  rows=d.cell==c;y=m.loc[rows];g=y.groupby(d.loc[rows,D]).sum()
  u=pd.DataFrame({'gene':y.columns,'cell':c,'positive_donors':(g>0).sum().values,'positive_rows':(y>0).sum().values,'median_umi':y.median().values,'donors':len(g),'rows':len(y)})
  u['pass']=(u.positive_donors>=np.ceil(.2*len(g)))&(u.median_umi>=5)
  u['S8_same_class']=u.gene.isin(x.loc[x.cell==('Mic' if c=='MicroPVM' else c),'gene']) if c!='MicroPVM' else False
  u['stratum']=np.where(u.gene.isin(a.gene),'bridge','other')
  take=u[u['pass']&(u.stratum=='bridge')].head(100)
  results.append(u);print(c,len(take),u.groupby('stratum')['pass'].sum().to_dict(),file=sys.stderr)
  draw.extend([[c,i+1,g] for i,g in enumerate(take.gene)])
 put(pd.concat(results),'filter_sample')
 if bench:
  assert len(draw)>=6*int(os.environ.get("HI","100"))
  put(pd.DataFrame(draw,columns=['cell','order','gene']),'benchmark_draw')
  w=design(d);y=m[list(dict.fromkeys(r[2] for r in draw))]
  sp.run(['Rscript','--vanilla',os.environ.get("RFILE","code/bench.R")],input=pd.concat([w,y],axis=1).to_csv(sep='\t',index=False),text=True,check=True)
if __name__=='__main__':
 if '--bench' in sys.argv and 'RFILE' not in os.environ:
  lo=int(os.getenv('LO','1'))
  assert lo in (1,26,51,76)
  if (out/f'batch_{lo:03}.tsv').exists():sys.exit(0)
  lock=P('inputs')/('running'+str(lo))
  try:lock.mkdir()
  except FileExistsError:sys.exit(1)
  try:run(int(sys.argv[1]),int(sys.argv[2]),True)
  finally:lock.rmdir()
 else:run(int(sys.argv[1]),int(sys.argv[2]),'--bench' in sys.argv)

