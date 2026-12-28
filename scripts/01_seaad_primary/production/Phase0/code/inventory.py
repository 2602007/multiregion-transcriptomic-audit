from prepare import *
import json
x,gm,a=frame();d,z,ix=layout()
s=design(d)
for c in cells:
 t=s[s.cell==c];assert set(t.id)==set(t[t.region.isin(core)].id)
gref=read(loc/'metadata/gene_map.parquet')
base=pd.read_table(root/'Paper01/Figure3_4_plan.tsv').drop_duplicates('gene')[['gene','cell','prior_view','prior_S4_rows','prior_S5_rows']].copy()
base['S8_union']=base.gene.isin(x.gene)
base['same_class']=[(g,c) in set(zip(x.gene,x.cell)) for g,c in zip(base.gene,base.cell)]
base['SEA_symbol']=base.gene.isin(a.gene_symbol)|base.gene.isin(gm.gene_symbol)
put(base,'archetype_frame')
eligible=pd.read_table(root/'Paper01/v0.3/sources/Fig4_eligibility16.tsv')
triad=pd.read_table(root/'Paper01/v0.3/sources/Fig5_bridge8.tsv')
h5=json.loads((loc/'provenance/list_Multiregion_2026-pseudobulk_objects-.json').read_text())[0]
h5={k:v for k,v in h5.items() if not any(w in k for w in ('Endothelial','Ependymal','VLMC-Perivascular'))}
put(pd.DataFrame([[k]+v for k,v in h5.items()],columns=['s3_key','bytes','ETag','modified_UTC']),'h5ad_inventory')
rows=dict(S8_union=x.gene.nunique(),S8_rows=len(x),S8_exact=len(a),S8_not_mapped=','.join(sorted(set(x.gene)-set(a.gene))),catalog=len(gm),catalog_other=len(gm)-len(a),N01_partitions=len(list((loc/'counts_by_gene').glob('*/data.parquet'))),sample_rows=len(z),all_regions=z[B].nunique(),all_donors=z[D].nunique(),raw_keys=len(z[[D,B]].drop_duplicates()),protein_eligible=int((eligible.eligible=='YES').sum()),protein_planned=len(eligible),strict_bridge=int(triad.strict_triad.sum()),candidates=len(base),historical_hits=int(((base.prior_S4_rows>0)|(base.prior_S5_rows>0)).sum()),h5ad_files=len(h5),h5ad_bytes=sum(int(v[0]) for v in h5.values()),base_in_S8=int(base.S8_union.sum()))
put(pd.DataFrame(list(rows.items()),columns=['field','value']),'inventory')
paths=[root/'tables/S8_common_unique.tsv.gz',root/'Paper01/Figure3_4_plan.tsv',root/'Paper01/v0.3/sources/Fig4_eligibility16.tsv',root/'Paper01/v0.3/sources/Fig5_bridge8.tsv',root/'N13/Fig3_SEAAD_01/nb2.R',root/'N13/Fig3_SEAAD_02/stable.R',root/'N13/Fig3_SEAAD_03/package.R',loc/'metadata/gene_map.parquet',loc/'provenance/list_Multiregion_2026-pseudobulk_objects-.json',loc/'manifest.json']+[loc/'derived'/(n+'.parquet') for n in ['design_only','supertype_counts','donor_covariates','global_scores']]+[p for p in (root/'Paper01/v0.4').rglob('*') if p.is_file()]+list((root/'Paper01/ExternalReview_v0.3').glob('*.zip'))
put(pd.DataFrame([[str(p.relative_to(root)),hashlib.sha256(p.read_bytes()).hexdigest()] for p in paths],columns=['source_relative_to_study_root','sha256']),'input_hashes')
print(rows)
