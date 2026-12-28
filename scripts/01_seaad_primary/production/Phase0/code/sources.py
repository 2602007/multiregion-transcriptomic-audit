from pathlib import Path
import csv
r=[
('P01','源键与分母','results/inventory.tsv','S8_*,catalog*,N01_partitions,sample_rows,raw_keys','S8_common_unique.tsv.gz / 6 classes allregions nrad D2.04 / SEA-AD gene_map and supertype_counts'),
('P02','可用设计','results/coverage.tsv','cell,model,donors,rows,regions','N01 supertype_counts, donor_covariates, global_scores. ≥50 nuclei, total_counts>0'),
('P03','候选与暴露','results/archetype_frame.tsv','gene,prior_view,S8_union,same_class','Paper01/Figure3_4_plan.tsv ∩ S8'),
('P04','同轴蛋白与严格三联体','results/inventory.tsv','protein_eligible,protein_planned,strict_bridge,candidates','Paper01/v0.3/sources/Fig4_eligibility16.tsv, Fig5_bridge8.tsv'),
('P05','既往星形胶质细胞 ENTPD1','../..'+'/v0.4/Reference_index.tsv','21','Smith et al., 2022. Fig. 2a–b only. Table 6 pending'),
('P06','DG 试读','results/DG_check.tsv','matched_keys,nuclei_total_8counts_equal,equal_gene_names','DG file library_prep maps to viewer library_label. Only one subclass tested'),
('P07','过滤抽样','results/filter_sample.tsv','gene,cell,stratum,positive_donors,median_umi,pass','sample_files.tsv. Source URL in README.md. Phase 0 only'),
('P08','分层外推','results/universe.tsv','cell,bridge_est,all_est,*_lo,*_hi','stratum_estimates.tsv / finite population intervals. Planning only'),
('P09','抽样基准','results/benchmark_draw.tsv','cell,order,gene','draw_order.tsv, eligible random prefix within each class'),
('P10','配对精度','results/benchmark_detail.tsv','cell,gene,axis,status,GA_status,abs_db,rel_SE','batch_001/026/051/076.tsv and fast_001_100.tsv. Both valid'),
('P11','基准汇总','results/benchmark_summary.tsv','cell,axis,fits,paired,db_*,SE_rel_*,*_mean','M1 only. Four worker processes. Some simultaneous runs'),
('P12','失败分类','results/failures.tsv','cell,engine,status,n','optimization vs strict validity'),
('P13','资源预算','results/budget.tsv','universe,classes,M1_rate_scenario,draws','code/summarize.py. Planning assumptions, not biological findings'),
('P14','传输量','results/transfer.tsv','bytes_per_second,h5_pending_bytes,bridge_pending','pilot partition timing, h5ad_inventory.tsv. Scenario only'),
('P15','输入追踪','results/input_hashes.tsv','source_relative_to_study_root,sha256','v0.3 review ZIP, v0.4 and modeling inputs'),
('P16','第一支柱覆盖','../../../N12/BackgroundRobustness_02/N12_external_robustness.tsv','external,background,model,cell,rule','Emory / Banner. Existing, not recomputed'),
('P17','第一支柱零值','../../../N12/BackgroundRobustness_02/N12_zero_summary.tsv','state,exact,near,nonzero','NBB missingness and point masses'),
('P18','第一支柱组织桥接','../../v0.3/sources/Fig5_bridge8.tsv','TA4a,TA4b,TA4c,strict_triad','Tasaki ROSMAP and MSBB context')]
with Path('Claim_sources.tsv').open('w',encoding='utf-8-sig') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['ID','claim','source','locator','limit_or_upstream']);w.writerows(r)
