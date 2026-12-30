#!/usr/bin/env python3
"""Offline arithmetic audit for the accompanying zipped Source Data. Python 3.9+."""
import csv, io, math, sys, statistics as st, zipfile
from pathlib import Path
import argparse
import hashlib

def check(ok, name):
    if not ok:
        raise ValueError(name)

def near(a,b):
    check(math.isclose(float(a),float(b),rel_tol=2e-9,abs_tol=2e-11),f'{a} differs from {b}')

def expect(label,actual,expected):
    check(actual==expected,f'{label}: {actual} != {expected}')
    print('PASS',label,actual)

def num(rows,condition=lambda r: True):
    return sum(int(r.get('n',1)) for r in rows if condition(r))

def qtile(values,p):
    x=sorted(values)
    i=(len(x)-1)*p
    a=int(i)
    return x[a]+(i-a)*(x[min(a+1,len(x)-1)]-x[a])

def parse(filename):
    data={}
    with zipfile.ZipFile(filename) as z:
        check(z.testzip() is None,'archive CRC')
        check(len(set(z.namelist()))==len(z.namelist()),'duplicate filenames')
        index=z.read('README.txt').decode().split('File stem\tBlock\tData rows\n')[1]
        inventory={(f,k):int(n) for f,k,n in csv.reader(io.StringIO(index),delimiter='\t')}
        for file in z.namelist():
            if file=='README.txt':
                continue
            for section in z.read(file).decode().strip().split('\n\n'):
                title,body=section.split('\n',1)
                key=(Path(file).stem,title[1:-1])
                check(key not in data,'duplicate block')
                rows=list(csv.DictReader(io.StringIO(body),delimiter='\t'))
                check(all(None not in r and None not in r.values() for r in rows),str(key))
                data[key]=rows
    check({k:len(v) for k,v in data.items()}==inventory,'block inventory')
    print('PASS source inventory',len(data),'blocks',sum(map(len,data.values())),'rows')
    return data


def lock_checks(d):
    # Reconstruct the two paths directly from absolute ratios to the common reference.
    rows=d['TableS5','M3 attenuation ratios']
    check(len(rows)==440 and all(0<=float(r['abs_M3_M1'])<.7 for r in rows),'M3 event set')
    for j,mid in enumerate(('M2','M4')):
        seen=[0]*5
        for r in rows:
            a,b=float(r['abs_'+mid+'_M1']),float(r['abs_M3_M1'])
            check(a>0 and math.isfinite(a),'positive step reference')
            seen[{(True,False):0,(False,True):1,(True,True):2,(False,False):3}[a<.70,b<.70*a]]+=1
            seen[4]+=b<a<1
        expect('M3 path via '+mid,seen,([39,152,4,245,419],[97,34,7,302,422])[j])
        t=d['TableS5','block 1'][j]
        expected=[str(x) for x in seen[:3]]+[f'{seen[3]} ({100*seen[3]/len(rows):.2f}%)',f'{seen[4]}/{len(rows)}']
        check(mid in t['Order'] and list(t.values())[1:]==expected,'Table S5 order '+mid)
    named=[tuple(x.values()) for x in d['Table3a','Strict exclusions']]
    expect('M3 and B exclusion keys',named,[('M3','MT-CO3','Ast','pTau'),('B','GRM3','Exc','pTau')])
    contrasts=d['Fig5','strict MSBB contrasts']
    def fmt(x):return f'{100*x:.2f}%'
    def ratio(n,m):return f'{n}/{m:,}'
    def crosses(x):return x<.70 or x>1.30
    def distance(w,u):return sum(abs(a-b) for a,b in zip(w,u))*.5
    for j,k in enumerate(['SEA','A','B']):
        if k=='SEA':
            a=d['Fig1','a']
            tvs=[]
            for c in sorted({r['cell'] for r in a}):
                ns=[int(r['eligible']) for r in a if r['cell']==c]
                check(len(ns)==6,'six regions')
                tvs.append(distance([n/sum(ns) for n in ns],[1/6]*6))
            ab=fmt(min(tvs))[:-1]+'–'+fmt(max(tvs))
            bc=fmt(1-3/6)
            g=d['Fig4','strict contrast diagnostics']
            f=[abs(float(r['B_M1'])/float(r['A_M1'])) for r in g]
        else:
            weights=[r for r in d['Table4','MSBB weights'] if r['design']==k]
            n=len(weights)
            count=sum(int(r['n']) for r in weights)
            check((n,count)==((4,230) if k=='A' else (17,951)),'MSBB row support')
            wa,wb,wc=[[float(r[h]) for r in weights]for h in ('wA','wB','wC')]
            for h,r in enumerate(weights):
                near(wa[h],int(r['n'])/count)
                near(wb[h],1/n)
                near(wc[h],1/3 if r['region'] in ('Dorsolateral Prefrontal Cortex','Hippocampus','Middle Temporal Gyrus') else 0)
            near(distance(wb,wc),1-3/n)
            ab,bc=fmt(distance(wa,wb)),fmt(distance(wb,wc))
            g=[r for r in contrasts if r['design']==k]
            f=[abs(float(r['B_A']))for r in g]
            for step,tv in [('A → B',ab),('B → C',bc)]:
                t=next(r for r in d['Table4','block 2'] if r['Contrast']==f'{n}-region '+step)
                check(t['TVD']==tv,'Table 4 TVD '+step)
                ms=f if step=='A → B' else [abs(float(r['C_B'])) for r in g]
                check(t['Lower (<0.70)']==ratio(sum(x<.7 for x in ms),len(ms)) and t['Higher (>1.30)']==ratio(sum(x>1.3 for x in ms),len(ms)),'Table 4 direction')
                check(t['Median shift']==fmt(st.median(abs(x-1) for x in ms)),'Table 4 median')
            for name,label in [('NTrSum','nft_sum'),('PLQ_Mn','plaque_mean'),('Pooled','both')]:
                u=[r for r in g if r['axis']==name or name=='Pooled']
                lower=sum(min(abs(float(r['M3_M1'])),abs(float(r['M4_M1'])))<.7 for r in u)
                upper=sum(max(abs(float(r['M3_M1'])),abs(float(r['M4_M1'])))>1.3 for r in u)
                t=next(r for r in d['Table4','block 1'] if r['Design & axis']==f'{n}-region · '+name)
                for field,value in [('Strict down',lower),('Strict up (post hoc)',upper)]:
                    suffix=' ('+fmt(value/len(u))+')' if name=='Pooled' else ''
                    check(t[field]==ratio(value,len(u))+suffix,'Table 4 axis '+k+' '+name+' '+field)
                h=next(r for r in d['Fig5','d'] if r['design']==k and r['axis']==label)
                base=next(r for r in d['Table4','Restriction details'] if r['design']==k and r['axis']==label and r['stage']=='M1')
                check([t[h1] for h1 in ('M1 hits','LODO','Restriction')]==[base[h1] for h1 in ('N','LODO','union')],'discovery denominators')
                near(h['observed'],(int(t['Restriction'])-int(t['LODO']))/int(t['M1 hits']))
                check(t['Diff (95% boot, pp)']==('{:+.2f} ({:+.2f} to {:+.2f})'.format(*[100*float(h[a]) for a in ('observed','low','high')])).replace('-','−'),'bootstrap text')
                print('PASS Table 4',k,name,'strict / down / up',len(u),lower,upper)
        y=[sum(map(crosses,f)),sum(crosses(1/x) for x in f),sum(crosses(abs(float(r['C_B']))) for r in g)]
        expect('A to B / B to A / B to C '+k,y,[[0,3,187],[0,0,0],[0,0,70]][j])
        check(all(1/x>1.30 for x in f if crosses(1/x)),'reverse direction')
        t=d['TableS5','block 2'][j]
        check(list(t.values())[1:]==[ratio(v,len(g)) for v in y]+[ab,bc],'Table S5 direction '+k)
        print('PASS TVD',k,ab,bc)
    gl={r['model']:float(r['beta']) for r in d['Fig4','e - GLRX3 Oli CPS_Global_pTau']}
    expect('GLRX3 changes (%)',[round(100*(abs(gl[x]/gl[y])-1),2) for x,y in [('B','A'),('A','B')]],[-26.87,36.75])
    u=d['TableS6','Lookup multiplicities']
    def total(keys,mic=None):
        return sum(int(r['genes'])*sum(int(r[k]) for k in keys) for r in u if mic is None or int(r['Mic_only'])==mic)
    ns=sum(int(r['genes']) for r in u)
    mic=sum(int(r['genes']) for r in u if r['Mic_only']=='1')
    hit=sum(int(r['genes']) for r in u if r['Mic_only']=='1' and int(r['pTau_unmatched'])+int(r['ABeta_unmatched'])>0)
    check(total(['pTau_pair','ABeta_pair'],1)==0,'Mic-only eligibility')
    expect('panel / Mic-only / Mic-only with hits',[ns,mic,hit],[3914,40,26])
    check(list(d['TableS6','Symbol eligibility'][0].values())==[str(ns+1),'PALM2',str(ns),str(mic),str(hit)],'panel symbol counts')
    for index,axes in enumerate([['pTau'],['ABeta'],['pTau','ABeta']]):
        missing=[a+'_unmatched' for a in axes]
        a,b,c=total(missing,1),total(missing,0),total([v+'_pair' for v in axes])
        expect('S6 '+str(axes),[a+b+c,a,b,c],[[3864,40,1235,2589],[661,7,178,476],[4525,47,1413,3065]][index])
        check(list(d['TableS6','block 1'][index].values())[1:]==[f'{v:,}' for v in (a+b+c,a,b,c)],'Table S6 totals')

def audit(filename, release):
    d=parse(filename)
    lock_checks(d)
    t=d['Table2','screen flow']
    expect('M1 / deletion failure / additional M3 exclusion / relaxed / strict',
           [num(t),num(t,lambda r:r['deletion_failure']=='1'),
            num(t,lambda r:r['deletion_failure']=='0' and r['invalid_M3']=='1'),
            num(t,lambda r:r['relaxed']=='1'),num(t,lambda r:r['strict']=='1')],[4525,4,2,4519,2821])
    for r in t:
        check(int(r['relaxed'])==int(all(r[x]=='0' for x in ['deletion_failure','invalid_M3','invalid_M4','flip'])),'eligibility')
    expect('relaxed deletion / restriction / both',[num(t,lambda r:r[k]=='1') for k in ['relaxed_single','relaxed_restriction']]+[num(t,lambda r:r['relaxed_single']==r['relaxed_restriction']=='1')],[9,852,5])
    x=d['Table2','strict joint classifications']
    def either(r):return '1' in (r['M3'],r['M4'])
    def dl(r):return '-1' not in (r['M3'],r['M4']) and '1' in (r['dl_M3'],r['dl_M4'])
    expect('strict / M2 / M3 / M4 / shared / union / matched / dreamlet / overlap',
           [num(x)]+[num(x,lambda r:r[k]=='1') for k in ('M2','M3','M4')]+[
           num(x,lambda r:r['M3']==r['M4']=='1'),num(x,either),
           num(x,lambda r:'1' in (r['M3_M2'],r['M4'])),num(x,dl),num(x,lambda r:either(r) and dl(r))],
           [2821,45,440,131,104,467,195,440,369])
    expect('BH lost / also fixed lost',[num(x,lambda r:r['BH_lost']=='1'),num(x,lambda r:r['BH_lost']==r['fixed_lost']=='1')],[1965,1123])
    jd=d['Fig2','b - draw 0 observed']
    obs=int(jd[0]['count'])
    extreme=sum(int(r['count'])>=obs for r in jd[1:])
    expect('observed / extreme / permutations / add-one fraction',[obs,extreme,len(jd)-1,(extreme+1)/len(jd)],[467,11,999,.012])
    grid=d['FigS5','a']
    baseline=next(r for r in grid if float(r['cut'])==.7)
    expect('step counts / single at .70 and .80',[int(baseline[k]) for k in ['region_only','donor_only','both','neither','single']]+[int(grid[-1]['single'])],[39,152,4,245,0,34])
    for r in grid:
        check(sum(int(r[k]) for k in ['region_only','donor_only','both','neither'])==int(r['M3_events']),'step decomposition')
    for block,design,expected in [('nb','NB2_panel',[999,0,11,10,969,999]),('linear','OLS_all',[999,5,246,238,996])]:
        g=[r for r in d['Fig3','a - mask_'+block] if r['design']==design and r['scheme']=='burden']
        a=[int(float(r['events_rows'])) for r in g]
        b=[int(float(r['events_complete'])) for r in g]
        diff=[j-i for i,j in zip(a,b)]
        v=[len(g),st.median(a),st.median(b),st.median(diff),sum(k>0 for k in diff)]
        if block=='nb':v.append(sum(float(r['mae_complete'])>float(r['mae_rows']) for r in g))
        expect('paired masking '+design,v,expected)
    cells=d['Fig3','joint event cells']
    for h in d['Fig3','b']+d['Fig3','c']:
        g=[r for r in cells if r['sid']==h['sid']]
        s=[r for r in g if r['selected']=='1']
        l=[r for r in s if r['strict']=='1']
        def att(r):return '1' in (r['M3_M1'],r['M4_M1'])
        def matched(r):return '1' in (r['M3_M2'],r['M4_M1'])
        actual=[num(g),num(s),num(l),num(l,att),num(l,matched),num(s,att),num(s,matched)]
        expect('Fig3 scenario '+h['sid'],actual,[int(h[k]) for k in ['reps','selected','strict_passes','events','same_union','restriction_without_LODO_filter','matched_without_LODO_filter']])
        near(num(l,att)/num(s),h['selected_rate'])
        if h['sid']=='21':expect('moderate joint / strict / restriction %',[round(100*z,2) for z in [num(l,att)/num(s),num(l,att)/num(l),num(s,att)/num(s)]],[26.32,34.84,43.53])
    def influence(i):
        g={r['rep']:r for r in d['Fig3','paired assignments'] if int(r['sid'])==i}
        p=sum(int(r['event']) for r in g.values())/sum(int(r['selected']) for r in g.values())
        rate=st.mean(int(r['selected']) for r in g.values())
        return p,{k:(int(r['event'])-p*int(r['selected']))/rate for k,r in g.items()}
    p,a=influence(17)
    q,b=influence(5)
    check(a.keys()==b.keys() and len(a)==1200,'pair keys')
    se=st.stdev(a[k]-b[k] for k in a)/math.sqrt(len(a))
    expect('paired SMD difference and interval (pp)',[round(100*(p-q+j*se),2) for j in (0,-1.96,1.96)],[3.91,-.16,7.99])
    z=st.NormalDist().inv_cdf(.975)
    sim=d['Fig4','valid simulation estimates']
    layers=d['Fig4','a and b - coverage and rejection']
    check(len(layers)==15 and len({(r['sid'],r['rep']) for r in sim})==len(sim),'simulation keys')
    for h in layers:
        g=[r for r in sim if r['sid']==h['sid'] and (h['stage']=='all' or r['selected' if h['stage']=='M1' else 'strict']=='1')]
        errors=[float(r['estimate'])-float(r['target']) for r in g]
        cov=sum(abs(e)<=z*float(r['se']) for r,e in zip(g,errors))
        reject=sum(abs(float(r['estimate']))>z*float(r['se']) for r in g)
        for val,k in [(len(g),'valid'),(cov,'covered'),(cov/len(g),'coverage'),(reject,'rejects'),(st.mean(errors),'bias'),(math.sqrt(st.mean(e*e for e in errors)),'rmse')]:
            near(val,h[k])
        if h['sid']=='45':
            expect('weak signal '+h['stage'],[cov,len(g),round(st.mean(errors),5)],{'all':[1892,2000,.00080],'M1':[172,229,.03249],'strict':[58,114,.03893]}[h['stage']])
    print('PASS all 15 coverage, bias, RMSE and rejection summaries')
    for r in d['Fig4','b - pH']:
        near(int(r['covered'])/int(r['valid']),r['coverage'])
    r=next(r for r in d['FigS1','transfer - M1 held-out null'] if r['mask']=='near')
    expect('Inh empirical M1',[int(r['hits']),int(r['valid'])],[27,2500])
    v=d['Fig4','strict contrast diagnostics']
    bm=[abs(float(r['B_M1'])) for r in v]
    cross=d['Table3b','Restriction attenuation by B versus M1']
    check(len(cross)==2 and {u['restriction'] for u in cross}=={'0','1'},'restriction categories')
    check(all(r['restriction'] in ('0','1') and math.isfinite(q) for r,q in zip(v,bm)),'Fig4 input flags')
    for flag,expected in [('1',[0,456,11,467]),('0',[5,2341,7,2353])]:
        rr=[q for r,q in zip(v,bm) if r['restriction']==flag]
        rec=next(i for i in cross if i['restriction']==flag)
        rebuilt=[sum(q<.70 for q in rr),sum(.70<=q<=1.30 for q in rr),sum(q>1.30 for q in rr),len(rr)]
        expect('Table3b restriction '+flag+' lower / within / higher / total',rebuilt,expected)
        expect('Table3b cells vs Fig4 restriction '+flag,[int(rec[k]) for k in ('B_lower','B_within','B_higher','total')],rebuilt)
    expect('Restriction overlap / B lower / B higher',[sum(int(r['restriction']) for r,q in zip(v,bm) if q<.70 or q>1.30),sum(int(r['restriction']) for r,q in zip(v,bm) if q<.70),sum(int(r['restriction']) for r,q in zip(v,bm) if q>1.30)],[11,0,11])
    v1=[r for r in v if abs(float(r['C_B']))<.7]
    expect('B/M1 valid / lower / higher / within 10% / overlap',[len(v),sum(x<.7 for x in bm),sum(x>1.3 for x in bm),sum(.9<=x<=1.1 for x in bm),sum((x<.7 or x>1.3) and int(r['restriction']) for r,x in zip(v,bm))],[2820,5,18,2291,11])
    expect('C/B lower / nominal difference / margin',[len(v1),sum(abs(float(r['z_difference']))>z for r in v1),sum(float(r['z_margin'])>z for r in v1)],[109,97,0])
    for k,expected in [('SEA',[2820,0,109,78,187]),('A',[44,0,0,0,0]),('B',[214,0,6,64,70])]:
        g=v if k=='SEA' else [r for r in d['Fig5','strict MSBB contrasts'] if r['design']==k]
        ab=[abs(float(r['B_M1'])/float(r['A_M1']) if k=='SEA' else float(r['B_A'])) for r in g]
        cb=[abs(float(r['C_B'])) for r in g]
        lo=sum(x<.7 for x in cb)
        hi=sum(x>1.3 for x in cb)
        expect('strict / A to B / C lower / higher / either '+k,[len(g),sum(x<.7 or x>1.3 for x in ab),lo,hi,lo+hi],expected)
        for t in d['Fig5','e and f - strict sets and same-region comparator']:
            if t['cohort']==k and t['comparison'] in ['A to B','B to C']:
                vals=ab if t['comparison']=='A to B' else cb
                near(st.median(abs(x-1) for x in vals),t['median_absolute_relative_change'])
                near(sum(x<.7 or x>1.3 for x in vals),t['either'])
        if k=='SEA':continue
        h=[r for r in d['FigS6','A by B support'] if r['design']==k]
        expect('fixed line A to B lost / gained '+k,[num(h,lambda r:(r['A_pass'],r['B_pass'])==p) for p in [('1','0'),('0','1')]],[2,1] if k=='A' else [12,0])
        if k=='B':
            pairs=[(abs(float(r['M3_M1'])),abs(float(r['M4_M1']))) for r in g]
            expect('MSBB restriction down / up / union / C-B nominal / BH',[sum(min(p)<.7 for p in pairs),sum(max(p)>1.3 for p in pairs),sum(min(p)<.7 or max(p)>1.3 for p in pairs),sum(int(r['nominal']) for r in g),sum(int(r['BH']) for r in g)],[28,82,109,32,0])
    for h in d['Fig5','d']:
        v=[(float(r['region'])-float(r['lodo']))/float(r['tests']) for r in d['Fig5','d - '+h['design']+' '+h['axis']] if r['status']=='ok']
        near(len(v),h['valid'])
        for p,k in zip([.025,.5,.975],['low','median','high']):near(qtile(v,p),h[k])
    for r in d['TableS2','block 2']:
        a,n=map(int,r['Complete group'].split('/'))
        b,m=map(int,r['Incomplete group'].split('/'))
        weights=[math.comb(n,k)*math.comb(m,a+b-k) for k in range(a+b+1)]
        near(round(sum(x for x in weights if x<=weights[a])/sum(weights),5),r['Two-sided Fisher P'])
    for r in d['FigS8','a to d']:
        near(float(r['after'])-float(r['before']),r['delta'])
        check(float(r['low'])<=float(r['observed'])<=float(r['high']),'matched reference')
    print('PASS six bootstrap ranges, five Fisher tests and six correlation summary comparisons')
    if release == "Source_Data_v0.6.10.zip":
        disclosure_checks(d)
    print('PASS numerical audit of supplied summaries only. No model fitting or raw-data replay.')


def disclosure_checks(d):
    """Run the extra checks only for the release that supplies these blocks."""
    rows=d['Fig5','MSBB B - strict signed contrasts']
    ref=[r for r in d['Fig5','strict MSBB contrasts'] if r['design']=='B']
    expect('MSBB B matched strict rows',(len(rows),len(ref)),(214,214))
    family=[float(t['nominal_P']) for t in d['Fig5','MSBB B - anonymous C minus B BH reference']]
    expect('MSBB B full C minus B BH family size',len(family),6208)
    check(family==sorted(family) and 0<=family[0]<=family[-1]<=1,'family P')
    adjusted={}
    best=1.
    for i in range(len(family),0,-1):
        x=family[i-1]
        best=min(best,x*len(family)/i)
        adjusted[x]=best
    for r,h in zip(rows,ref):
        v,s,p,q=map(float,(r['C_minus_B'],r['SE'],r['nominal_P'],r['BH_q']))
        check(s>0 and 0<=p<=q<=1 and r['axis']==h['axis'],'contrast metadata')
        check(r['Wald_z_exact']==r['C_minus_B']+'/'+r['SE'] and int(r['BH_family_n'])==len(family),'Wald and BH definitions')
        near(adjusted[p],q)
        near(math.erfc(abs(v/s)/math.sqrt(2)),p)
        for col,sign in [('CI95_low',-1),('CI95_high',1)]:
            near(r[col],v+sign*st.NormalDist().inv_cdf(.975)*s)
        for key,val in [('nominal',p),('BH',q)]:
            check(r[key]==h[key]==str(int(val<.05)),'P/q and flag')
    expect('MSBB B nominal / BH positives',tuple(sum(int(r[k]) for r in rows) for k in ('nominal','BH')),(32,0))
    base=d['Fig4','a - M1 coverage for the equal-region target']
    expect('M1 coverage percent and valid N',[(r['kind'],round(100*float(r['coverage95']),2),int(r['valid'])) for r in base],[('moderate',83.92,1200),('strong',58.35,6000)])
    for r in base:
        h=next(t for t in d['Fig4','a and b - coverage and rejection'] if t['sid']==r['sid'] and t['stage']=='all')
        near(float(r['covered'])/float(r['valid']),r['coverage95'])
        near(h['target'],r['target'])
        check(r['stage']=='all' and r['model']=='1' and h['valid']==r['valid'],'M1 target')
    c,=d['Fig4','e - GLRX3 Oli CPS_Global_pTau same-fit contrast']
    v,s,p=map(float,(c['beta'],c['se'],c['raw_p']))
    g={r['model']:float(r['beta']) for r in d['Fig4','e - GLRX3 Oli CPS_Global_pTau']}
    near(v,g['A']-g['B'])
    near(math.erfc(abs(v/s)/math.sqrt(2)),p)
    near(c['lower95'],v-st.NormalDist().inv_cdf(.975)*s)
    near(c['upper95'],v+st.NormalDist().inv_cdf(.975)*s)
    print('PASS GLRX3 A minus B, 95% limits and two-sided P')
    fail=d['Fig2','d - non-estimable technical checks']
    expect('Technical checks with deficient rank',[r['scenario'] for r in fail],['ph_ht','ph_ht_PC'])
    check(all((r['status'],r['n'],r['complete'],r['events'])==('rank','99','0','NA') and 'Rank-deficient' in r['reason'] for r in fail),'non-estimable designs')
    labels=[r['model'] for r in d['FigS4','a']]
    check('Core' not in labels and labels.count('Core refit')==1,'Core refit labelling')
    print('PASS S4 separate core refit and two non-estimable checks')


def identify(raw):
    """Identify the exact release by content, independent of the local filename."""
    manifest = Path(__file__).resolve().parents[1] / "manifests" / "source_data.sha256"
    digest = hashlib.sha256(raw).hexdigest()
    for line in manifest.read_text(encoding="ascii").splitlines():
        expected, name = line.split()
        if digest == expected and name in ("Source_Data_v0.6.9.zip", "Source_Data_v0.6.10.zip"):
            print("Archive", name)
            return name
    raise ValueError("Unknown SHA-256. Use the original v0.6.9 or v0.6.10 Source Data ZIP without recompression.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="Original v0.6.9 or v0.6.10 Source Data ZIP")
    args = parser.parse_args()
    try:
        raw = args.source.read_bytes()
        name = identify(raw)
        audit(io.BytesIO(raw), name)
        print("SHA-256", hashlib.sha256(raw).hexdigest())
    except (OSError, ValueError, KeyError, IndexError, StopIteration, ZeroDivisionError, zipfile.BadZipFile) as err:
        sys.exit(f"FAIL {type(err).__name__} {err}")
