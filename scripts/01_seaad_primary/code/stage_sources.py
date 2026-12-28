"""Prepare a disposable source tree and optionally build the original native libraries.
No donor data, network access or modelling. Exits if destination exists."""
from pathlib import Path as P
import os,argparse, shutil,sys,subprocess,hashlib
arg=argparse.ArgumentParser(description=__doc__)
arg.add_argument("dest",type=P)
arg.add_argument("--compile",action="store_true")
a=arg.parse_args()
root=a.dest.resolve()
root.mkdir(exist_ok=False)
folder=root/"Paper01"
mapping=dict(Phase0="v0.5_methods_audit/Phase0",Phase1="v0.5_methods_audit/Phase1",
             P0="v0.6_pre_submission",P1="v0.6_P1",SixRegion="v0.6_final",Extension="v0.6.1_supplement")
for tag,sub in mapping.items():
 site=folder/sub
 shutil.copytree(P("production")/tag,site)
 for name in ("private","logs","results","inputs"): (site/name).mkdir(exist_ok=True)
for sub in ("v0.5_methods_audit",mapping["Phase1"],mapping["SixRegion"]):
 shutil.copytree("audit_toolkit",folder/sub/"audit_toolkit")
shutil.copytree("production/N13",root/"N13")
ex=folder/mapping["Extension"]
shutil.copy("supplement/protocol.md",ex)
shutil.copy("supplement/protocol.sha256",ex/"logs/protocol.sha256")
assert hashlib.sha256((ex/"protocol.md").read_bytes()).hexdigest()==(ex/"logs/protocol.sha256").read_text().split()[0]
for src in P("source_data").glob("V5_*.tsv"):
 name=src.name[3:]
 dst=folder/mapping['Phase1']/'results'/name
 shutil.copy(src,dst)
 if name=="backlink_pairs.tsv":
  target=folder/"v0.5_methods_audit/source_data"
  target.mkdir(exist_ok=True)
  shutil.copy(src,target/name)
 if name=='deep.tsv':
  import gzip
  y=folder/'v0.5_methods_audit/source_data'
  y.mkdir(exist_ok=True)
  (y/'deep.tsv.gz').write_bytes(gzip.compress(src.read_bytes()))
for source,tag in (('P0','P0'),('P1','P1')):
 for src in P('source_data').glob(source+'_*.tsv*'):
  shutil.copy(src,folder/mapping[tag]/'results'/src.name[3:])
for src in ['results','source_data']:
 shutil.copytree(src,folder/mapping['SixRegion']/src,dirs_exist_ok=True)
if a.compile:
 for tag,src,obj in [('P0','fit','fit'),('P1','nb','nb20'),('SixRegion','six','six'),('Extension','nb','nb')]:
  flags=['-dynamiclib'] if sys.platform=='darwin' else ['-fPIC','-shared']
  subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17',*flags,'code/'+src+'.cpp','-o','private/'+obj+'.dylib'],cwd=folder/mapping[tag],check=True)
  print("Compiled",tag,obj,flush=True)
print("Source staging PASS. Individual inputs excluded. No empirical jobs started.")
