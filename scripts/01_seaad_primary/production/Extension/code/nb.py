from common import *
import ctypes as ct
def nodes(n):
 v,w=np.polynomial.hermite_e.hermegauss(n)
 return np.r_[v,np.log(w)+v*v/2]
nd=np.r_[nodes(17),nodes(25)]
fn=ct.CDLL(str(P('private/nb.dylib').resolve())).six
fn.argtypes=[ct.c_int]*3+[ct.c_void_p]*7;fn.restype=ct.c_int
def fit(X,I,off,y,nr,par):
 n,p=X.shape;assert p+2<=20 and n<=520 and I.dtype==np.int64 and off.dtype==y.dtype==X.dtype==par.dtype==np.float64
 res=np.zeros(6+p+2+(p+2)**2)
 status=fn(n,p,nr,*[v.ctypes.data for v in (X,I,off,y,nd,res,par)])
 if status:return status,np.nan,np.nan
 return status,res[0],res[1]
def matrix(j,nr,z,age,sex,pmi,multi,extra=None):
 R=np.eye(nr)[j,1:]
 tech=multi-(np.bincount(j,weights=multi)/np.bincount(j))[j]
 x=np.c_[np.ones(len(j)),z,(age-88)/8,sex,(pmi-7)/4,R,tech]
 if extra is not None:x=np.c_[x,extra]
 return np.ascontiguousarray(np.c_[x,z[:,None]*R],dtype='float64')
def setup_core():
 q=read(A/'results/locked.tsv')
 data={};raw=np.load(A/'private/hidden.npz');mask={k:raw[k] for k in raw.files}
 ids=set(range(84))
 for cl in cells:
  d=read(A/'private'/f'{cl}.tsv')
  d=d[d.region.isin(core)].sort_values(['id','region'])
  ids &=set(d.groupby('id').size().loc[lambda n:n==3].index)
  data[cl]=d
 assert len(ids)==72
 for ic,cl in enumerate(cells):
  d=data[cl];d=d[d.id.isin(ids)]
  ii=d.id.to_numpy(np.int64);j=np.array([core.index(s) for s in d.region]);assert np.array_equal(j,np.tile(range(3),72))
  m={}
  for k,h in mask.items():
   m[k,'avail']=h[:,ii,ic,j]
   m[k,'full']=h[:,ii,ic,:].all(2)
  yield cl,d,ii.copy(order='C'),j,m,q
def newX(d,j,axis):
 return matrix(j,3,d[axis].values,d.age.values,d.sex.values,d.pmi.values,d.multi.values)
