# Multiregion transcriptomic audit

Analysis software for *Regional sampling and donor selection shift transcriptomic estimates in Alzheimer’s disease*.

Shihao Ju†, Wenshuo Yang†, Ming Zhang, Hanqing Qiu, Congcong Li, Ge Gao\* & Yizhao Ma\*

† Equal contribution · \* Corresponding authors

How sensitive are pooled pathology slopes to the donors retained and the regions sampled? The code compares leave-one-donor-out checks with donor and region restrictions. It also compares different regional weights within the same interaction fit.

## Which version should I use?

The article cites the [analysis software v0.6.6](https://github.com/2602007/multiregion-transcriptomic-audit/tree/360f670e3db1ff68515c5ee111b42b24f4f13221). That snapshot fixes the scripts used for the analyses. Repository version **0.6.9** adds an independent cross-check for the corresponding Source Data. The analysis scripts, model implementations and synthetic reference estimates are unchanged.

## Quick start

From the repository root, use R with **statmod** installed. The first command is a one-time installation if the package is missing. The second runs the offline example.

```sh
Rscript --vanilla -e 'if (!requireNamespace("statmod", quietly=TRUE)) install.packages("statmod", repos="https://cloud.r-project.org")'
Rscript --vanilla code/test_equal.R
```

The fixed-seed example generates synthetic counts, tests the equal-region slope B, the core-region slope C and their paired difference, then checks 999 joint donor masks. The tolerance for the reference coefficients and standard errors is 1e-6.

| Synthetic contrast | Estimate | Standard error |
|---|---:|---:|
| B | 0.086420962 | 0.024626733 |
| C | 0.067272295 | 0.026433148 |
| C minus B | −0.019148666 | 0.012611758 |

The teaching solver starts at 9 quadrature nodes and checks at 17. Production estimates used a separate implementation with 17 nodes and a 25-node check. See the [toolkit](scripts/01_seaad_primary/audit_toolkit/README.md).

## Offline checks

Use Bash, Python 3.11 or newer, R and statmod. The native checks additionally need C11, C++17 and zlib development headers. The reference environment used Python 3.12, R 4.6.1 and statmod 1.5.2 on macOS. On macOS, check which Python is on PATH before launching. Keep the system temporary directory (TMPDIR) free of spaces as required by R. The checkout path can contain spaces.

```sh
python3 --version
bash run_all.sh --stage check
bash run_all.sh --stage synthetic
bash run_all.sh --stage all
```

| Stage | Scope |
|---|---|
| check (default) | Integrity, R and Python syntax, Bash syntax, R dependency |
| synthetic | R numerical example using generated data |
| native | Build the C and C++ kernels and run parser and safety tests |
| all | All offline software checks including synthetic numerical tests |

The native and all stages write to new subdirectories under results/ or a separate --out-dir. They use temporary synthetic files. These commands make no downloads and do not fit study models. A successful run verifies software behavior. Reproducing the study estimates requires authorized external inputs.

## Checking the accompanying tables

The [table checker](tools/check_submission.py) uses only the Python standard library. Running it without arguments tests synthetic examples, including a change that crosses the threshold in only one direction.

```sh
python3 -I -S tools/check_submission.py
```

If you have the original Source Data v0.6.9 ZIP, keep it outside the checkout. From the repository root, run the following command with the location of your file.

```sh
python3 -I -S tools/check_submission.py ../Source_Data_v0.6.9.zip
```

The checker validates the archive digest before reading the tables. Recompressing the ZIP changes that digest. It derives the following comparisons from the supplied rows and checks them against the reported summaries.

- **Table 4** — Counts by pathology measure and design, shifts in magnitude and total variation distances between regional weights in MSBB.
- **Supplementary Table S5** — Region-first and donor-first decompositions of the same combined restrictions. The checker also computes forward and reverse changes in magnitude with each starting estimate as the denominator.
- **Supplementary Table S6** — Gene eligibility and the number of RNA–protein pairs by pathology measure.

The checker reads local files without extracting them or contacting a server. It does not refit models. The separate review software supplied with the manuscript contains `verify_source.py` for a broader audit. Neither the Source Data ZIP nor the review package is distributed here.

## Source guide

- [Primary study](scripts/01_seaad_primary/production/README.md) covers SEA-AD, controlled masking, simulation and regional contrasts.
- [Dreamlet](scripts/02_dreamlet_benchmark/code) implements the independent benchmark.
- [External validation](scripts/03_external_validation/code) covers MSBB and the MADRC coverage audit.
- [Independent checks](scripts/04_independent_review) validate external results when separately available.
- [Input requirements and study commands](docs/INPUTS.md) explain how to use a local reference directory and supply private sensitivity keys.

## Scope and license

The [MIT license](LICENSE) covers the authors’ software and associated documentation. Dependencies retain their respective licenses. The repository distributes no cohort matrices, gene panels, probe crosswalks, per-library tables, study result tables or donor linkage files. The numerical fixture in scripts/01_seaad_primary/code/expected.tsv is synthetic. Software access conveys no rights to third-party data or to identify participants.

Citation metadata are provided in [CITATION.cff](CITATION.cff).
