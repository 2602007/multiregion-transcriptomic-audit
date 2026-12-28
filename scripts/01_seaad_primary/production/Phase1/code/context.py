from analysis import *
import hashlib
src=P('../../v0.3/sources')
meta=[]
def load(n):
 p=src/(n+'.tsv')
 x=rd(p)
 meta.append([n,len(x),str(p),hashlib.sha256(p.read_bytes()).hexdigest()])
 return x
x=load('Fig4_eligibility16');z=load('Fig5_bridge8')
assert len(x)==16 and x.eligible.eq('NO').all() and len(z)==8 and z.strict_triad.eq(0).all()
put(pd.DataFrame([['protein_pathology',len(x),sum(x.eligible=='YES')],['strict_triad',len(z),z.strict_triad.sum()]],columns=['endpoint','n','eligible']),'endpoint_audit')
put(x[['gene','cell','endpoint','prior_SEA_RNA_view','eligible','axis_gate','reason']],'endpoint_details')
r=load('FigS2c_source')
put(r[['cell','rule','n_eligible','n_retained','zero_protein','spearman','n_sign','opposite','observed_pct','reference_pct','delta_pp']],'rule_audit')
for file,tab in [('FigS2b_source','coverage_audit'),('FigS3_source','cohort_audit'),('Fig5_background','bulk_audit')]:put(load(file),tab)
put(pd.DataFrame(meta,columns=['source','n','path','sha256']),'prior_sources')
