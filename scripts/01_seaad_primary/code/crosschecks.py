"""Two post hoc tabulations. Python standard library only. No model or resampling."""
from pathlib import Path as P
import csv,math,sys
def rows(file):
    with open(file,encoding="utf-8") as h: return list(csv.DictReader(h,delimiter="\t"))
def index(rr):
    d={(x['gene'],x['cell'],x['axis']):x for x in rr}
    assert len(d)==len(rr)
    return d
def num(v):
    return float(v) if v not in ('','NA','NaN','nan') else float('nan')
def check():
    q=index([x for x in rows("source_data/V5_deep.tsv") if x['family']=='main'])
    r=index(rows("results/comparisons.tsv"))
    assert r.keys()==q.keys()
    t=float(dict((x['rule'],x['value']) for x in rows('source_data/Design.tsv'))['threshold'])
    flags=[]
    for k,x in q.items():
        y=r[k]
        a,c,d=map(lambda m:abs(num(x[m+'_beta'])),['M1','M3','M4'])
        assert a>0
        for m in ['M1','M3','M4']:
            b,h=[num(z[m+'_beta']) for z in (x,y)]
            assert (math.isnan(b) and math.isnan(h)) or math.isclose(b,h,rel_tol=1e-8)
        ld=int(x['ld_actual'])==int(x['ld_valid']) and int(x['ld_flips'])==0
        strict=int(x['ld_actual'])==int(x['ld_support'])
        assert strict==(y['strict']=='True')
        u,v=num(x['ld_min_b']),num(x['ld_max_b'])
        if ld: assert u*v>0 and math.isfinite(u+v)
        joint=ld and math.isfinite(c+d)
        single=joint and min(abs(u),abs(v))<t*a
        m3,m4=c<t*a,d<t*a
        valid=strict and int(y['status'])==0
        ratio=abs(num(y['beta']))/a if valid else float("nan")
        lower,higher=ratio<t,ratio>1.30
        flags.append(dict(idx=y['idx'],relaxed=joint,single=single,regional_relaxed=joint and (m3 or m4),
            both_relaxed=single and (m3 or m4),strict=strict,M3=strict and m3,M4=strict and m4,
            intersect=strict and m3 and m4,union=strict and (m3 or m4),
            unresolved=strict and not(m3 or m4) and not math.isfinite(c+d),
            validB=valid,shift=lower or higher,union_valid=valid and (m3 or m4),
            overlap=(lower or higher) and (m3 or m4),overlap_down=lower and (m3 or m4),overlap_up=higher and (m3 or m4)))
    return flags,{s:sum(a[s] for a in flags) for s in flags[0] if s!='idx'}
if __name__=="__main__":
    flags,x=check()
    path=P('supplement/posthoc.tsv')
    if '--write' in sys.argv:
        for name,rr in [(path,[x]),(path.with_name('posthoc_flags.tsv'),flags)]:
            with name.open("w") as out:
                w=csv.DictWriter(out,delimiter="\t",fieldnames=rr[0].keys(),lineterminator="\n")
                w.writeheader()
                w.writerows(rr)
    assert rows(path)==[{k:str(v) for k,v in x.items()}]
    assert rows(path.with_name('posthoc_flags.tsv'))==[{k:str(v) for k,v in a.items()} for a in flags]
    print("Post hoc checks PASS",x)
