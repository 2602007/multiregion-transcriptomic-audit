from common import *
from scipy.io import mmread
import collections
r=read('results/MADRC_libraries');inv=read('results/MADRC_members')
x=src('private/GSE268599_linkage')
assert set(x.gsm)==set(r.gsm) and len(r)==146 and len(inv)==inv.file.nunique()==438
assert set(r[~r.linked].gsm)=={'GSM8295050'}
s=read('results/MADRC_3914')
assert len(s)==3914 and s.linked_matrices.eq(145).all()
assert r[r.linked].panel_UMI.sum()==s.UMI.sum() and r[r.linked].positive.sum()==s.positive_libraries.sum()
assert r.region.tolist()==x.set_index('gsm').loc[r.gsm].region.tolist()
selected=set(r.groupby('region').first().gsm)|{'GSM8295156','GSM8295157','GSM8295158','GSM8295050'}
z=0
for sample in r.itertuples():
 g=sample.gsm; pre=g+'_'+x.set_index('gsm').at[g,'SampleName']+'_'
 p=root/'geo-files'
 feat=gzip.decompress((p/(pre+'features.tsv.gz')).read_bytes())
 assert hashlib.sha256(feat).hexdigest()==sample.feature_SHA256
 if g in selected:
  symbols=set(s.gene)
  f=[w.split('\t')[1] for w in feat.decode().splitlines()];row=np.array([k in symbols for k in f])
  assert row.sum()==3914 and set(f)&symbols==symbols
  bar=gzip.decompress((p/(pre+'barcodes.tsv.gz')).read_bytes()).splitlines()
  with gzip.open(p/(pre+'matrix.mtx.gz'),'rb') as h:m=mmread(h,spmatrix=True)
  assert m.nnz==sample.nnz and len(set(bar))==len(bar)==sample.barcodes and m.shape==(len(f),len(bar))
  assert m.data.min()>=0 and m.sum()==sample.library_UMI
  assert int(m.data[row[m.row]].sum())==sample.panel_UMI
  print('SciPy |',g,sample.region,m.shape,m.nnz,flush=True);z+=1
assert z==len(selected)
print('PASS | All 438 members, 146/146 complete matrices, 145 matched; count totals and independent SciPy checks',z)
