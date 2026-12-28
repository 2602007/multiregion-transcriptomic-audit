# Local study inputs

The public software checks need no study files. The following interfaces support researchers with separately authorized local inputs. The complete frozen records are outside this software release. Downloading the public source studies alone does not populate the project-specific reference tables.

## Data origins

- [SEA-AD Multiregion](https://brain-map.org/consortia/sea-ad/our-data) and the ABC Atlas donor metadata. See the [Allen terms](https://alleninstitute.org/legal/terms-of-use) and [citation guidance](https://alleninstitute.org/legal/citation-policy).
- The matched panel uses [Mathys et al.](https://doi.org/10.1038/s41586-024-07606-7) and [Thanou et al.](https://doi.org/10.1002/alz.71662) with SEA-AD. Historical upstream extraction and project intermediate files are separate prerequisites.
- [GSE84422](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84422) and [Wang et al.](https://doi.org/10.1186/s13073-016-0355-3). The expression analysis uses GPL96. Other platforms provide audit context.
- [GSE268599](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE268599) and [Serrano-Pozo et al.](https://doi.org/10.1038/s41593-024-01791-4). The audit examines coverage and missingness. It does not infer cell identity from unfiltered matrices.

Use the original access channels and comply with each provider's conditions. Work on private storage. Keep source data, generated results and exclusion keys outside the repository.

## Reference layout

Study stages require --reference-dir pointing to the authorized local study reference tree. This tree contains manifests/records.tsv, manifests/external_sources.tsv and manifests/seaad.sha256 in the original study format. The launcher checks their frozen fingerprints. Materialized result inputs are read from records/ by relative path and verified on extraction. The external preparation routes use examples/panel3914.tsv, examples/MSBB_probe_map.tsv and examples/MSBB_reconciliation.tsv where applicable. Only locally authorized copies are appropriate.

For example, with REF, INPUT, OUT and KEYS set to separate absolute paths outside this repository, use the following commands for selected stages.

```sh
bash run_all.sh --stage replay-all --reference-dir "$REF" --data-dir "$INPUT" --out-dir "$OUT"
bash run_all.sh --stage prepare-madrc --reference-dir "$REF" --data-dir "$INPUT" --out-dir "$OUT" --madrc-exclusions "$KEYS"
```

The replay stages seaad, dreamlet, msbb, madrc and figures read saved outputs. replay-all combines the five. Check the additional Python dependencies in requirements.txt, R packages in renv.lock and the historical [driver map](../scripts/01_seaad_primary/production/README.md). Use an isolated environment. R_requirements.R --full requires network access and a compatible R/Bioconductor installation.

Source preparation uses --data-dir with geo-files/ and papers/ for external cohorts or seaad/ for the primary cohort. The optional source_list.py tool requires --reference-dir and one of seaad, msbb, madrc or matrices to describe expected files. It accesses the network only with an explicit --fetch destination. Original production scripts may contact source providers or start jobs on import.

The prepare-msbb and prepare-dreamlet stages reconstruct inputs. The qc-madrc route also requires all library members and a compiler. Only explicit fit-msbb or fit-dreamlet stages with --allow-fit request new cohort estimation through the launcher. No launcher stage starts the historical SEA-AD NB2 pipeline.

## MADRC exclusion configuration

The primary analysis applies the metadata conflict check. The additional exclusion applies only to the pre-existing sensitivity analysis. Recover the two affected donor keys from the authorized study adjudication record. Never choose replacements based on observed results. Without both keys the sensitivity route must stop.

Provide a private UTF-8 text file with two distinct positive decimal integer identifiers, one per line, without a header, delimiters, leading zeros or blank lines. Use a file readable only by the analyst. The launcher resolves --madrc-exclusions to an absolute path and passes it through MADRC_EXCLUSIONS. Python and R validate the file and check membership in eligible donors. The public tests use artificial values solely to test the parser. Public GEO accessions appearing in QC assertions are source references, not the private donor exclusion configuration.

Review-only source material and generated work directories must remain outside any public release or version history.
