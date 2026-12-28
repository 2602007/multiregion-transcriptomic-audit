from get import *
a=frame()[2]
for lo,hi,n in [(1,25,36),(26,50,60),(51,75,90),(76,100,130)]:
 if (out/f'batch_{lo:03}.tsv').exists():continue
 while not all((P('inputs/counts')/(c+'.parquet')).exists() for c in a.gene_column[:n]):
  time.sleep(8)
 print('batch',lo,time.strftime('%T'),flush=True)
 sp.run([sys.executable,'code/prepare.py',str(n),'0','--bench'],check=True,env=dict(os.environ,LO=str(lo),HI=str(hi)))
