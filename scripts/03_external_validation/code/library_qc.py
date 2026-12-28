from common import *
import subprocess,io,collections,sys
folder=root/'geo-files'
expected=pd.read_table(folder/'GSE268599_filelist.txt',keep_default_na=False)
expected=dict(zip(expected.Name,expected.Size))
links=json.load(open(root/'private/series.json'))['records']
samples=next(z for z in links if z['accession']=='GSE268599')['samples']
assert len(samples)==146
gl=read('results/genes').gene.tolist()
missing=[];inv=[];summary=[];totals=[];symbols=[];cache={}
for s in sorted(samples,key=lambda z:z['accession']):
 g=s['accession']
 region=dict((q['tag'],q['value']) for q in s['characteristics'])['tissue']
 lib=s['supplementary_files'][0].split('/')[-1].split('_')[1]
 pre=g+'_'+lib+'_'
 members=[pre+t for t in ['features.tsv.gz','barcodes.tsv.gz','matrix.mtx.gz']]
 assert set(members)=={P(l).name for l in s['supplementary_files']}
 paths=[folder/k for k in members]
 for p in paths:
  if not p.exists():missing.append([g,region,p.name,expected[p.name]])
  else:
   assert p.stat().st_size==expected[p.name]
   inv.append([p.name,p.stat().st_size,sha(p)])
 if not all(p.exists() for p in paths):continue
 feat,bar,mt=paths
 ff=gzip.decompress(feat.read_bytes());bb=gzip.decompress(bar.read_bytes()).splitlines();assert len(set(bb))==len(bb)
 hashf=hashlib.sha256(ff).hexdigest()
 if hashf not in cache:
  ft=[i.split('\t') for i in ff.decode().splitlines()];assert len(set(r[0] for r in ft))==len(ft)
  ct=collections.Counter(q[1] for q in ft);assert all(ct[k]==1 for k in gl)
  keys={r[1]:i for i,r in enumerate(ft)}
  cache[hashf]=len(ft),np.array([keys[k] for k in gl])
 nf,ix=cache[hashf]
 data=np.fromstring(subprocess.check_output(['private/mtx',str(mt),'0']).decode(),sep=' ',dtype=np.int64)
 n,m,nnz,empty=data[:4]
 assert n==nf==len(data)-4 and m==len(bb) and nnz>0
 counts=data[4:][ix]
 flag=g!='GSM8295050'
 summary.append([g,region,flag,n,m,nnz,empty,len(ix),int((counts>0).sum()),counts.sum(),data[4:].sum(),hashf,hashlib.sha256(data[4:].astype('<i8').tobytes()).hexdigest()])
 if flag:totals.append(counts)
 print(g,m,nnz,flush=True)
df=pd.DataFrame(summary,columns='gsm region linked features barcodes nnz empty exact positive panel_UMI library_UMI feature_SHA256 row_totals_sha256'.split())
save(df,'results/MADRC_libraries');save(pd.DataFrame(missing,columns=['gsm','region','file','bytes']),'results/MADRC_pending')
save(pd.DataFrame(inv,columns=['file','bytes','sha256']),'results/MADRC_members')
z=np.stack(totals)
save(pd.DataFrame(dict(gene=gl,linked_matrices=len(z),positive_libraries=(z>0).sum(axis=0),UMI=z.sum(axis=0))),'results/MADRC_3914')
assert len(inv)+len(missing)==438 and z.sum()==df[df.linked].panel_UMI.sum()
print('PASS' if not missing else 'PARTIAL','| members',len(inv),'complete library triplets',len(df),'linked',len(z),'features digests',len(cache),'panel genes always positive',sum((z>0).all(axis=0)),'empty columns',df['empty'].sum())
