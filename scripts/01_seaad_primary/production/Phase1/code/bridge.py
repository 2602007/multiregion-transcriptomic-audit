from scan import *
def invoke(d,s,z,ix,r,cmd):
 gset=set(r.gene);x=a[a.gene.isin(gset)]
 m={g:cache(g,c,z,ix)[s.index] for g,c in zip(x.gene,x.gene_column)}
 assert set(m)==gset
 sp.run(['Rscript','--vanilla']+cmd,input=pd.concat([s.reset_index(drop=True),pd.DataFrame(m)],axis=1).to_csv(sep='\t',index=False),text=True,check=True)
if __name__=='__main__':
 d,z,ix=layout();s=design(d)
 mode=sys.argv[1]
 if mode=='test':
  r=pd.read_table('logs/A/000.tsv').query("model=='M1' and cell=='Ast' and status=='OK'").iloc[:1].copy()
  r['cutoff']=.001;r.to_csv('logs/testsel.tsv',sep='\t',index=False)
  invoke(d,s[s.cell=='Ast'],z,ix,r,['code/B.R','Ast','test'])
 elif mode=='GA':
  invoke(d,s,z,ix,pd.read_table('results/GA_draw.tsv'),['code/ga_subset.R'])
 else:
  assert mode=='B'
  import fcntl
  lock=open('logs/B.lock','a')
  fcntl.flock(lock,fcntl.LOCK_EX)
  if P('logs/B.complete').exists():sys.exit(0)
  assert P('results/ga_gate.txt').read_text().strip()=='PASS'
  assert P('logs/familyA.done').exists()
  checkpoint=pd.concat([pd.read_table(f'logs/GA/{i:04}.tsv') for i in range(1,1+int((pd.read_table('results/GA_draw.tsv').stratum!='failure_followup').sum()))])
  check=checkpoint.merge(pd.read_table('results/stage_A.tsv'),on=['cell','gene','axis','model'],suffixes=('_ga','_fast'),validate='1:1')
  ok=check.query("status_ga=='OK' and status_fast=='OK'")
  assert len(check)==720 and len(ok)>0 and (abs(ok.GA_beta-ok.beta)<1e-4).all() and (ok.GA_beta*ok.beta>=0).all()
  print(time.ctime(),'GA representative audit passed',len(ok),flush=True)
  for cl in cells:
   r=pd.read_table('results/selected.tsv');r=r[r.cell==cl]
   invoke(d,s[s.cell==cl],z,ix,r,['code/B.R',cl])
  P('logs/B.complete').write_text(time.ctime())
