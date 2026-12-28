from pathlib import Path as P
import shutil,hashlib
import pandas as pd,numpy as np
assert 'STAGE 1 PASS' in P('logs/stage1.txt').read_text()
A=P('../v0.6_pre_submission/results');B=P('../v0.6_P1/results');C=P('../v0.5_methods_audit');F=C/'Phase1/results'
D=P('source_data')
def tab(f):return pd.read_table(f,keep_default_na=False,na_values=['NA'],float_precision='round_trip')
def write(x,p):x.to_csv(p,sep='\t',index=False,na_rep='NA',float_format='%.15g')
files=[]
for base,pre,names in [(A,'P0','effect nb_equal coverage_counts overlap joint_draws joint montecarlo panel_summary mask_balance linear_summary linear_draws quality rin backlink backlink_matched backlink_bycell backlink_boot logCPM core_swap GLMMadaptive standardized'),(B,'P1','grid outcomes paired targets small_sample independent_summary gates cutoff_uncertainty calibration'),(F,'V5','deep class_filter A_family availability threshold_sensitivity gene_manifest backlink_pairs endpoint_audit event_summary')]:
 for n in names.split():
  f=base/(n+'.tsv');dst=D/(pre+'_'+f.name)
  shutil.copyfile(f,dst)
  files.append([str(dst),str(f),hashlib.sha256(dst.read_bytes()).hexdigest()])
for name in ['runs.tsv.gz','independent_power.tsv.gz']:
 f=B/name;dst=D/('P1_'+name);shutil.copyfile(f,dst);files.append([str(dst),str(f),hashlib.sha256(dst.read_bytes()).hexdigest()])
write(pd.DataFrame(files,columns=['destination','source','SHA256']),D/'sources.tsv')
if not P('audit_toolkit').exists():shutil.copytree(C/'audit_toolkit','audit_toolkit',ignore=shutil.ignore_patterns('*.pdf','.DS_Store'))
src=tab(C/'Reference_index.tsv').set_index('id')
refs=src.loc[[1,2,3,4,5,8,15,14]].copy()
refs.loc[100]=['Kahan BC et al. Demystifying estimands in cluster-randomised trials. Stat Methods Med Res. 2024.','https://doi.org/10.1177/09622802241254197','38780480','Weighting and target definition']
refs.loc[101]=['Morris TP, White IR, Crowther MJ. Using simulation studies to evaluate statistical methods. Stat Med. 2019.','https://doi.org/10.1002/sim.8086','30652356','Simulation targets and Monte Carlo precision']
refs=refs.loc[[1,2,3,4,5,100,8,15,14,101]]
refs.insert(0,'number',range(1,len(refs)+1));write(refs,'Reference_index.tsv')

