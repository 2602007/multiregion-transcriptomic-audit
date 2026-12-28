import numpy as np,pandas as pd
from pathlib import Path as P
from math import ceil
out=P('results')
key=['gene','cell','axis']
fam=['main','MicroPVM']
def rd(p):return pd.read_table(p,keep_default_na=False,na_values=['NA'],float_precision='round_trip')
def table(n):return rd(out/(n+'.tsv'))
def put(x,n):x.to_csv(out/(n+'.tsv'),sep='\t',index=False,na_rep='NA')
def bh(s,size):
 u=s.dropna().sort_values()
 return (u*size/np.arange(1,len(u)+1))[::-1].cummin()[::-1].clip(upper=1).reindex(s.index)
def collect(t):
 return pd.concat([rd(p) for p in sorted(P('logs/B').glob('*_'+t+'.tsv'))],ignore_index=True)
def rates(r):
 o={'n':len(r),'genes':r.gene.nunique()}
 def add(nm,x,base=None):
  if base is None:base=pd.Series(True,index=r.index)
  o[nm]=int((x&base).sum());o[nm+'_den']=int(base.sum());o[nm+'_fraction']=o[nm]/o[nm+'_den'] if o[nm+'_den'] else np.nan
 hi=r.ld_atleast80==1;allok=r.ld_all_pass==1
 add('high',hi);add('strict',allok)
 for c in ['M3','M4']:
  add(c+'_survive',r[c+'_survive']);add(c+'_unresolved',r[c+'_status']!='OK')
  add(c+'_loss',r[c+'_lost']);add(c+'_atten',r[c+'_ratio']<.7)
  add(c+'_reverse',r[c+'_beta']*r.M1_beta<0)
  add(c+'_tail_nominal',r[c.lower()+'_tail']<=.05,r[c.lower()+'_tail'].notna())
  add(c+'_tail_BH',r[c.lower()+'_tail_q']<.05,r[c.lower()+'_tail'].notna())
 for label,ld in [('strict',allok),('high',hi)]:
  for flag in ['lost_either','lost_both','atten_either','loss_or_atten','indeterminate']:
   add(label+'_'+flag,ld&r[flag]);add(label+'_cond_'+flag,r[flag],ld)
  for c in ['M3','M4']:
   add(label+'_'+c+'_lost',ld&r[c+'_lost'])
   add(label+'_'+c+'_atten',ld&(r[c+'_ratio']<.7))
   for name,base in [('vulnerable',ld&r.loss_or_atten),('atten',ld&(r[c+'_ratio']<.7))]:
    p=c.lower()+'_tail'
    add(label+'_'+name+'_'+c+'_nominal',r[p]<=.05,base&r[p].notna())
    add(label+'_'+name+'_'+c+'_BH',r[p+'_q']<.05,base&r[p].notna())
  add(label+'_tail_any',r.extreme,ld&r.loss_or_atten&r.both_tail)
  add(label+'_tail_any_BH',r.extreme_BH,ld&r.loss_or_atten&r.both_tail)
 add('inter',r.inter_p_q<.05);add('curve',r.curve_p_q<.05)
 add('dual_BH',r.dual_p_q<.05)
 for name,flag in [('reverse',r.dual_beta*r.M1_beta<0),('small',r.dual_ratio<=.10),('atten',r.dual_ratio<.7)]:
  add('dual_'+name,flag,r.dual_p.notna())
 return o
def aggregate():
 a=table('stage_A');sel=table('selected')
 nA=a[a.model=='M1'].groupby('family').size().to_dict()
 w=sel[key+['family','median_umi','case','cutoff']]
 cols=['beta','se','p','q','q_no8','status','sigma','phi']
 for m in ['M1','M2','M3','M4']:
  w=w.merge(a[a.model==m][key+cols].rename(columns={c:m+'_'+c for c in cols}),on=key,validate='1:1')
 w=w.merge(collect('summary'),on=key,validate='1:1')
 assert len(w)==len(sel)
 for m in ['M2','M3','M4']:
  w[m+'_ratio']=abs(w[m+'_beta']/w.M1_beta)
  w[m+'_survive']=(w[m+'_q']<.05)&(w[m+'_beta']*w.M1_beta>0)
  w[m+'_lost']=(w[m+'_status']=='OK')&~w[m+'_survive']
 w['indeterminate']=(w.M3_status!='OK')|(w.M4_status!='OK')
 w['lost_either']=w.M3_lost|w.M4_lost;w['lost_both']=w.M3_lost&w.M4_lost
 w['atten_either']=(w.M3_ratio<.7)|(w.M4_ratio<.7)
 w['loss_or_atten']=w.lost_either|w.atten_either
 w['dual_ratio']=abs(w.dual_beta/w.M1_beta)
 ss=collect('slopes').merge(sel[key+['family']],on=key,validate='m:1')
 for f in fam:
  idx=w.family==f
  for c in ['inter_p','curve_p','dual_p','m3_tail','m4_tail']:
   size=nA[f] if not c.endswith('_tail') else idx.sum()
   w.loc[idx,c+'_q']=bh(w.loc[idx,c],size)
   w.loc[idx,c+'_screen_q']=bh(w.loc[idx,c],idx.sum())
  ii=ss.family==f
  ss.loc[ii,'q']=bh(ss.loc[ii,'p'],6*nA[f])
  ss.loc[ii,'screen_q']=bh(ss.loc[ii,'p'],ii.sum())
 w['both_tail']=w.m3_tail.notna()&w.m4_tail.notna()
 w['extreme']=(w.m3_tail<=.05)|(w.m4_tail<=.05)
 w['extreme_BH']=(w.m3_tail_q<.05)|(w.m4_tail_q<.05)
 for data,pref in [(ss,''),(w,'dual_')]:
  for label,sign in [('lo95',-1),('hi95',1)]:data[pref+label]=data[pref+'beta']+sign*1.959963984540054*data[pref+'se']
 put(w,'deep');put(ss,'slopes');put(collect('balance'),'random_balance')
 rows=[];fails=[]
 for f in fam:
  base=w[w.family==f]
  for c,x,r in [('ALL','both',base)]+[(i,'both',j) for i,j in base.groupby('cell')]+[('ALL',i,j) for i,j in base.groupby('axis')]+[(i,j,v) for (i,j),v in base.groupby(['cell','axis'])]:
   rows.append(dict(family=f,cell=c,axis=x,**rates(r)))
   for var in ['inter_p','curve_p','dual_p','m3_tail','m4_tail']:
    fails.append([f,c,x,var,len(r),r[var].isna().sum(),r[var].isna().mean(),(r[var+'_q']<.05).sum(),(r[var+'_screen_q']<.05).sum()])
   for name,tries,fail in [('LODO',r.ld_actual.sum(),r.ld_failed.sum()),('random_core',len(r)*100,len(r)*100-r.m3_valid.sum()),('random_full',len(r)*100,len(r)*100-r.m4_valid.sum())]:
    fails.append([f,c,x,name,tries,fail,fail/tries if tries else np.nan,None,None])
  u=base.drop_duplicates(['gene','cell'])
  fails.append([f,'ALL','both','dual_unique_fits',len(u),u.dual_p.isna().sum(),u.dual_p.isna().mean(),None,None])
 put(pd.DataFrame(rows),'core_rates')
 put(pd.DataFrame(fails,columns=['family','cell','axis','model','attempts','invalid','invalid_rate','q_sig','conditional_q_sig']),'failures')
 return a,w
def refprofile(a,w):
 refs=table('reference_members')
 rows=[]
 for nm,x in refs.groupby('set'):
  genes=set(x.gene);pairs=set(zip(x.gene,x.cell.replace({'Mic':'MicroPVM'})))
  triples=set(zip(x.gene,x.cell,x.axis))
  for f in fam:
   base=w[w.family==f];pop=a[(a.family==f)&(a.model=='M1')]
   def belongs(y):
    if nm=='Bellenguez2022_Tier1':return y.gene.isin(genes)
    return pd.Series([(g,c) in pairs if nm!='Smith2022_glia' else (g,c,ax) in triples for g,c,ax in y[key].values],index=y.index,dtype=bool)
   for name,idx,ix in [('all',base.gene.notna(),pop.gene.notna()),('member',base.gene.isin(genes),pop.gene.isin(genes)),('nonmember',~base.gene.isin(genes),~pop.gene.isin(genes)),('class_axis',belongs(base),belongs(pop))]:
    rows.append(dict(set=nm,family=f,subset=name,eligible=len(pop[ix]),eligible_genes=pop[ix].gene.nunique(),**rates(base[idx])))
 t=pd.DataFrame(rows);put(t,'reference_full')
 cols='set family subset eligible eligible_genes n genes strict high M3_survive M4_survive strict_loss_or_atten M3_tail_nominal M3_tail_nominal_den M4_tail_nominal M4_tail_nominal_den dual_atten dual_atten_den dual_reverse'.split()
 put(t[cols],'reference_profiles')
 compact=[]
 for row in t.to_dict('records'):
  for field in ['strict','high','M3_survive','M4_survive','strict_loss_or_atten','M3_tail_nominal','M4_tail_nominal','M3_tail_BH','M4_tail_BH','dual_atten','dual_reverse']:
   compact.append([row[k] for k in ['set','family','subset','eligible','n']]+[field,row[field],row[field+'_den'],row[field+'_fraction']])
 put(pd.DataFrame(compact,columns='set family subset eligible M1_selected metric events denominator fraction'.split()),'reference_rates')
 panel=table('reference_members').query("set=='worked8'")[['gene','cell']].drop_duplicates().merge(pd.DataFrame({'axis':a.axis.unique()}),how='cross')
 old=pd.read_table('../../../Paper01/v0.3/Robustness16.tsv')
 old=old.rename(columns={'endpoint':'axis'})
 panel=panel.merge(rd('../Phase0/results/archetype_frame.tsv'),on=['gene','cell'],validate='m:1')
 panel=panel.merge(old[['gene','cell','axis','q_01','q_02','coordinated_support','M3_q','M4_q']].rename(columns={'M3_q':'old_M3_q','M4_q':'old_M4_q'}),on=key,how='left')
 panel=panel.merge(a.query("model=='M1'")[key+['beta','q','status']],how='left',on=key)
 panel=panel.merge(w[key+['ld_support','M3_q','M4_q','m3_tail','m4_tail','dual_ratio']],how='left',on=key)
 put(panel,'worked_cases')
def cross(a,w):
 s=pd.read_table('../../../tables/S8_common_unique.tsv.gz',keep_default_na=False).query("region=='allregions' and RNA_axis=='nrad' and protein_test=='D2.04' and cell in ['Exc','Inh','Ast','Oli','Opc']")[['gene','cell','Nebula','log2FC_raw']]
 for k in ['Nebula','log2FC_raw']:s[k]=pd.to_numeric(s[k],errors='coerce')
 m=w[w.family=='main'].merge(s,on=['gene','cell'],validate='m:1')
 m=m.dropna(subset=['Nebula','log2FC_raw'])
 m['protein_unrounded']=m.log2FC_raw
 m.loc[m.log2FC_raw.abs()<1e-10,'log2FC_raw']=0.
 m['kept']=(m.ld_all_pass==1)&m.M3_survive&m.M4_survive
 m['kept_strong']=m.kept&(m.M3_ratio>=.70)&(m.M4_ratio>=.70)
 put(m[key+['Nebula','log2FC_raw','M1_beta','median_umi','kept','kept_strong','protein_unrounded']],'backlink_pairs')
 rows=[];raw=[]
 for ax,h in m.groupby('axis'):
  for cl,y in [('ALL',h)]+list(h.groupby('cell')):
   for label,u in [('M1',y),('robust',y[y.kept]),('robust_ratio',y[y.kept_strong])]:
    for col in ['Nebula','M1_beta']:
     x=u[col];p=u.log2FC_raw
     nz=(x!=0)&(p!=0)
     n=int(nz.sum());xx=x[nz];pp=p[nz];opp=(xx*pp<0).sum()
     rho=lambda q,r:q.rank().corr(r.rank()) if len(q)>2 and q.nunique()>1 and r.nunique()>1 else np.nan
     ref=(xx>0).mean()*(pp<0).mean()+(xx<0).mean()*(pp>0).mean()
     pr=u.protein_unrounded;nonzero=(x!=0)&(pr!=0)
     raw.append([ax,cl,label,col,len(u),sum(pr==0),sum((pr!=0)&(p==0)),rho(x,pr),int(nonzero.sum()),int((x*pr<0).sum()),(x[nonzero]*pr[nonzero]<0).mean()])
     rows.append([ax,cl,label,col,len(u),u.gene.nunique(),(p==0).sum(),rho(x,p),rho(xx,pp),n,opp,opp/n if n else np.nan,ref])
 put(pd.DataFrame(raw,columns='axis cell stage RNA n exact_zeros near_zeros rho signed_n opposite opposite_fraction'.split()),'cross_exact_zero')
 put(pd.DataFrame(rows,columns='axis cell stage RNA n genes protein_zeros rho rho_nonzero signed_n opposite opposite_fraction marginal_expected'.split()),'cross_omics')
if __name__=='__main__':
 a,w=aggregate();refprofile(a,w);cross(a,w)

 from matched import run
 run()
