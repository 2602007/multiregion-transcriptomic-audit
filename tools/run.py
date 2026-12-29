"""Read-only release inputs. Default routes do not fit scientific models."""
import argparse,csv,gzip,hashlib,os,shutil,subprocess,sys,tempfile,ctypes,platform
from pathlib import Path as P
from importlib.metadata import version
ROOT=P(__file__).resolve().parents[1]
if not __debug__ or os.getenv("PYTHONOPTIMIZE"):raise SystemExit("Disable PYTHONOPTIMIZE")
if sys.version_info<(3,11):raise SystemExit("Python 3.11+ required, tested with Python 3.12")
stages="check synthetic replay-all seaad dreamlet msbb madrc figures native all prepare-msbb prepare-madrc prepare-dreamlet qc-madrc fit-msbb fit-dreamlet".split()
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--stage',choices=stages,default='check')
p.add_argument('--out-dir',type=P,default=os.getenv('OUT_DIR','results'))
p.add_argument('--data-dir',type=P,default=os.getenv('DATA_DIR','data'))
p.add_argument('--reference-dir',type=P,help='Local authorized reference tree with manifests, examples and records')
p.add_argument('--madrc-exclusions',type=P,help='Private file with two sensitivity-exclusion keys')
p.add_argument('--allow-fit',action='store_true',help='Only for explicit fit-* stages')
a=p.parse_args();stage=a.stage;data=a.data_dir.resolve();out=a.out_dir.resolve()
if stage.startswith('fit-')!=a.allow_fit:p.error('Only fit-* stages require --allow-fit. No fitting started.')
if stage not in ('check','all','native','synthetic') and not a.reference_dir:
 p.error('Study stage requires --reference-dir (see docs/INPUTS.md)')
def sha(f):
 with f.open('rb') as h:return hashlib.file_digest(h,'sha256').hexdigest()
def enforce(b,msg):
 if not b:raise SystemExit(msg)
def run(cwd,*args):
 print('>',*[str(x).replace(str(ROOT),'REPO') for x in args],flush=True)
 subprocess.run(args,cwd=cwd,check=True)
def py(cwd,*argv):run(cwd,sys.executable,'-B',*argv)
def r(cwd,*argv):run(cwd,'Rscript','--vanilla',*argv)
def verify():
 manifest=ROOT/'manifests/SHA256SUMS_code.txt'; paths=set()
 for line in manifest.read_text().splitlines():
  h,n=line.split('  ',1);f=ROOT/n
  enforce(n not in paths and f.is_file() and not f.is_symlink() and ROOT in f.resolve().parents and sha(f)==h,'Integrity failure '+n)
  paths.add(n)
 for sub in ('scripts','code','tools','tests','src','manifests','docs'):
  for f in (ROOT/sub).rglob('*'):
   if f!=manifest and f.is_file() and '__pycache__' not in f.parts and f.name!='.DS_Store':enforce(str(f.relative_to(ROOT)) in paths,'Untracked input '+f.name)
 print('SHA256 PASS',len(paths),'files')
 print('Runtime',sys.version.split()[0],platform.system(),platform.machine())
 if stage not in ('synthetic','check','all','native'):
  for k in ('numpy','pandas','scipy','matplotlib','pillow','openpyxl'):print(k,version(k))
 r(ROOT,ROOT/'tests/check_env.R','production' if stage=='fit-dreamlet' else ('external' if stage in ('fit-msbb','prepare-madrc','qc-madrc') else 'review'))
verify()
if stage in ('check','all'):
 subprocess.run(['bash','-n',str(ROOT/'run_all.sh')],check=True)
 r(ROOT,ROOT/'tests/parse.R')
 py(ROOT,'-I','-S',ROOT/'tools/check_submission.py')
 import ast
 for folder in ['scripts','tools','tests','code']:
  for f in (ROOT/folder).rglob('*.py'):ast.parse(f.read_text())
  for f in (ROOT/folder).rglob('*.sh'):subprocess.run(['bash','-n',str(f)],check=True)
 print('PASS check | package integrity, environment and source syntax')
 if stage=='check':sys.exit()
enforce(not (out==ROOT or data==out or data in out.parents or out in data.parents or any(t in out.parents or t==out for t in [ROOT/k for k in ['scripts','tools','records','manifests','tests','docs','provenance','src','examples']])),'Use separate output and input directories')
from importlib.util import spec_from_file_location, module_from_spec
offline=stage in ('all','native','synthetic')
if offline:
 if a.reference_dir or a.madrc_exclusions or a.data_dir!=P(os.getenv('DATA_DIR','data')):
  p.error('Offline stages do not take study inputs')
 if stage=='synthetic':
  r(ROOT,ROOT/'code/test_equal.R')
  print('PASS synthetic')
  sys.exit(0)
else:
 ref=a.reference_dir.resolve()
 if ref==ROOT or ROOT in ref.parents or out==ref or ref in out.parents or out in ref.parents:
  p.error('Keep authorized references outside this checkout and separate from output')
 os.environ['LOCAL_REFERENCE_DIR']=str(ref)
 for name,want in {'records.tsv': 'a6c89d56b5c74106762e06afaa590fa212d20b284dab6d25f279e4ff65a282de', 'external_sources.tsv': '61cedbcb68bb2fcf1e9e2c8867f972f87ef6e6f79df14e399e7dcbd7cb1cd815', 'seaad.sha256': '2415a74887397087744f877f5b064c16dddf0d2dd575cde0fb52d2caf7f2d78d'}.items():
  f=ref/'manifests'/name
  if not f.is_file() or sha(f)!=want:p.error('Missing or mismatched local reference manifest: '+name)
 if stage in ('prepare-madrc','qc-madrc'):
  if not a.madrc_exclusions:p.error('Use --madrc-exclusions with a private two-key file')
  cfg=a.madrc_exclusions.resolve()
  if ROOT in cfg.parents or out in cfg.parents:p.error('Keep exclusion configuration outside the checkout and output')
  os.environ['MADRC_EXCLUSIONS']=str(cfg)
  spec=spec_from_file_location('exclusions',ROOT/'scripts/03_external_validation/code/exclusions.py')
  mod=module_from_spec(spec);spec.loader.exec_module(mod)
  try:mod.load_exclusions()
  except (OSError,ValueError):p.error('Invalid private exclusions file')
 elif a.madrc_exclusions:p.error('Exclusions apply only to MADRC preparation or QC')
 if out==ROOT or ROOT in out.parents or ROOT in data.parents or ROOT==data:
  p.error('Supply private input and output directories outside the checkout')
out.mkdir(parents=True,exist_ok=True)
work=P(tempfile.mkdtemp(prefix=stage+'-',dir=out))
print('Run directory',work,flush=True)
os.environ.update(DATA_DIR=str(data),OUT_DIR=str(work),REPO_ROOT=str(ROOT),MPLCONFIGDIR=str(work/'mpl'))
S,D,E=[work/k for k in ['sea','dl','ext']]
def copy(path,target):
 target.parent.mkdir(exist_ok=True,parents=True);shutil.copyfile(path,target)
def unpack():
 needs={'seaad':{'sea'},'dreamlet':{'sea','ref','dl'},'native':{'sea'},'replay-all':{'sea','dl','ref','ext'}}.get(stage,{'ext'})
 if stage.endswith('dreamlet'):needs={'sea','ref','dl'}
 if stage in ('prepare-msbb','fit-msbb'):needs={'sea'}
 if stage=='synthetic':needs=set()
 if stage in ('prepare-madrc','qc-madrc'):needs=set()
 for row in csv.DictReader(open(ref/'manifests/records.tsv'),delimiter='\t'):
  rel=row['materialized_path'];dest=work/rel
  if rel.split('/')[0] not in needs:continue
  if stage.startswith(('prepare-','fit-')) and rel not in ['sea/source_data/V5_gene_manifest.tsv','ref/gene_filter.tsv','ref/stage_A.tsv','sea/results/comparisons.tsv','sea/source_data/V5_deep.tsv','dl/results/design.tsv']:continue
  if stage=='native' and rel!='sea/supplement/protocol.md':continue
  f=ref/'records'/(rel if rel.endswith('.gz') else rel+'.gz')
  dest.parent.mkdir(exist_ok=True,parents=True)
  if rel.endswith('.gz'):copy(f,dest)
  else:
   with gzip.open(f) as x,dest.open('wb') as y:shutil.copyfileobj(x,y)
  enforce(sha(dest)==row['sha256'] and dest.stat().st_size==int(row['bytes']),'Bad record '+rel)
 for tag,d in [('01_seaad_primary',S),('02_dreamlet_benchmark',D),('03_external_validation',E)]:
  shutil.copytree(ROOT/'scripts'/tag,d,dirs_exist_ok=True)
  for name in ['private','results','source_data','inputs','fits','logs','figures','Rlib']:(d/name).mkdir(exist_ok=True)
def native(full):
 cc=os.getenv('CC','cc');lib=E/'private/reml.dylib';mtx=E/'private/mtx'
 flags=['-dynamiclib'] if sys.platform=='darwin' else ['-shared','-fPIC']
 run(E,cc,'-O3','-std=c11',*flags,ROOT/'src/reml.c','-lm','-o',lib)
 run(E,cc,'-O3',ROOT/'src/mtx.c','-lz','-o',mtx)
 enforce(hasattr(ctypes.CDLL(str(lib)),'fit'),'REML ABI')
 z=E/'private/test.gz'
 z.write_bytes(gzip.compress(b'%%MatrixMarket matrix coordinate integer general\n% test\n3 4 3\n1 1 5\n1 2 2\n3 4 9\n'))
 enforce(subprocess.check_output([mtx,z,'0']).split()==b'3 4 3 1 7 0 9'.split(),'mtx reader')
 if full:
  for tag,file in [('P0','fit'),('P1','nb'),('SixRegion','six'),('Extension','nb')]:
   source=ROOT/'scripts/01_seaad_primary/production'/tag/'code'/(file+'.cpp')
   run(E,os.getenv('CXX','c++'),'-std=c++17','-O3',*flags,source,'-o',E/'private'/(tag+'.dylib'))
  print('PASS four C++ kernels compiled')
 print('PASS C ABI and synthetic matrix reader')
def sea():
 py(S,'code/crosschecks.py')
 for s in ['check_frozen','check_weights']:r(S,'code/'+s+'.R')
 py(S,'code/replay.py')
def dl(replay=True):
 if replay:
  import pandas as pd
  x=pd.read_table(D/'results/Dreamlet_estimates.tsv',keep_default_na=False,float_precision='round_trip')
  for i,u in pd.read_table(D/'results/design.tsv').iterrows():
   w=x[(x.cell==u.cell)&(x.axis==u.axis)&(x.model==u.model)]
   assert len(w)==u.eligible
   w=w.assign(valid=w.valid.astype(str).str.upper())
   w.to_csv(D/f'fits/{i+1:02}.tsv',sep='\t',index=False)
 for f in ['summarize.R','check_dl.py','paired.py','check_paired.R','shift.py','check_shift.R']:
  (r if f.endswith('.R') else py)(D,'code/'+f)
 py(D,ROOT/'tests/dreamlet.py')
def prepare_dl():
 if not (data/"dreamlet").exists():
  py(work,ROOT/"tools/sea_inputs.py")
 else:
  for k in ['Ast','Exc','Inh','Oli','Opc']:
   for extra in ['','_Y']:
    name=k+extra+'.tsv';copy(data/'dreamlet'/name,D/'inputs'/name)
 py(D,'code/prepare.py');r(D,'code/check_design.R')
def prep_ext(group):
 py(work,ROOT/'tools/inputs.py',group,*(['--matrices'] if stage=='qc-madrc' else []))
 if group=='msbb':
  py(E,'code/prep.py')
  for name in ['genes','row_sets','weights']:
   with gzip.open(ref/('records/ext/results/'+name+'.tsv.gz')) as f:expected=f.read()
   enforce((E/('results/'+name+'.tsv')).read_bytes()==expected,'Preflight mismatch '+name)
  print('PASS MSBB input reconstruction')
 else:
  copy(ref/'examples/panel3914.tsv',E/'results/genes.tsv')
  py(E,'code/mad.py');r(E,'code/mad_check.R')
def msbb_fit():
 native(False)
 for f in ['model','stats','gls']:py(E,'code/'+f+'.py')
 r(E,'code/nlme.R') # sources verify.R
 for d in ['A','B']:
  for ax in ['nft_sum','plaque_mean']:py(E,'code/bootstrap.py',d,ax)
 py(E,'code/post.py');r(E,'code/counts.R')
def render():
 py(E,'code/plots.py')
 for ext in ['pdf','svg','png']:enforce(len(list((E/'figures').glob('*.'+ext)))==3,'Missing figures')
if offline:
 (E/'private').mkdir(parents=True)
 if stage=='all':r(ROOT,ROOT/'code/test_equal.R')
 native(True)
 py(ROOT,'tests/safety.py')
else:unpack()
def doing(s):return stage in (s,'replay-all')
if doing('seaad'):sea()
if doing('dreamlet'):dl()
for key in ('msbb','madrc'):
 if doing(key):py(E,ROOT/'scripts/04_independent_review/review_checks.py',key)
if doing('figures'):render()
if stage in ('prepare-dreamlet','fit-dreamlet'):
 prepare_dl()
 if a.allow_fit:r(D,'code/dreamlet.R');dl(False)
if stage in ('prepare-msbb','fit-msbb'):
 prep_ext('msbb')
 if a.allow_fit:msbb_fit()
if stage in ('prepare-madrc','qc-madrc'):
 prep_ext('madrc')
 if stage=='qc-madrc':
  native(False)
  for f in ['library_qc','library_verify','scipy_all','coverage_verify']:py(E,'code/'+f+'.py')
(work/'PASS.txt').write_text('PASS '+stage+'\n')
print('PASS',stage,'|',work,flush=True)
