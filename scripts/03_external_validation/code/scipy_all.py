from common import *
from scipy.io import mmread
import sys
# A separate streamed counter, using the Phase 0 linkage and SciPy COO reader.
base=root/'geo-files';panel=read('results/genes').gene
inds=src('private/GSE268599_linkage').sort_values('gsm')
blocks=[];records=[]
cache=P('private/qc146');cache.mkdir(exist_ok=True)
for s in inds.itertuples():
 stem=s.gsm+'_'+s.SampleName+'_'
 paths=[base/(stem+k) for k in ['matrix.mtx.gz','features.tsv.gz','barcodes.tsv.gz']]
 if not all(p.is_file() for p in paths):
  if '--stage' in sys.argv:continue
  raise FileNotFoundError(stem)
 key=cache/('ref_'+s.gsm+'.npz')
 digest=''.join(sha(p) for p in paths)
 if not key.exists() or '--fresh' in sys.argv:
  features=pd.read_csv(paths[1],sep='\t',header=None,keep_default_na=False)
  ids=pd.read_csv(paths[2],sep='\t',header=None,keep_default_na=False)[0]
  z=features[1].value_counts().loc[panel]
  assert (z==1).all() and ids.is_unique
  ix=features.reset_index().drop_duplicates(1).set_index(1).loc[panel,'index'].to_numpy()
  with gzip.open(paths[0],'rb') as f:m=mmread(f,spmatrix=True)
  assert m.shape==(len(features),len(ids)) and m.data.min()>=0
  total=np.bincount(m.row,weights=m.data,minlength=m.shape[0]).astype(np.int64)
  a=np.array([*m.shape,m.nnz,(np.bincount(m.col,minlength=m.shape[1])==0).sum(),m.data.sum(),total[ix].sum(),(total[ix]>0).sum()])
  del m
  np.savez(key,digest=digest,panel=total[ix],a=a,rows_hash=hashlib.sha256(total.astype('<i8').tobytes()).hexdigest())
 with np.load(key) as z:
  assert digest==str(z['digest'])
  if s.gsm!='GSM8295050':blocks.append(z['panel'])
  records.append([s.gsm,*z['a'],str(z['rows_hash'])])
 print(s.gsm, len(records),flush=True)
if '--stage' in sys.argv:print('SciPy stage',len(records));sys.exit()
v=pd.DataFrame(records,columns='gsm features barcodes nnz empty library_UMI panel_UMI positive row_totals_sha256'.split())
u=read('results/MADRC_libraries')
assert len(u)==len(v)==146
pd.testing.assert_frame_equal(v,u[v.columns],check_dtype=False)
z=np.stack(blocks);a=read('results/MADRC_3914').set_index('gene').loc[panel]
assert len(z)==145
np.testing.assert_array_equal(z.sum(axis=0),a.UMI)
np.testing.assert_array_equal((z>0).sum(axis=0),a.positive_libraries)
save(v,'results/MADRC_scipy')
print('PASS | independent SciPy raw matrix parsing 146/146; exact matches for dimensions, nnz, empty columns, counts, panel counts, positive genes and SHA-256 of all feature totals (signed int64 LE); 3914 gene totals and support verified over 145 linked matrices.')
