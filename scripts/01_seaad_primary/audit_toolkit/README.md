# Regional sensitivity audit tools

From the root of the software repository, run `Rscript --vanilla code/test_equal.R`. The fixture is synthetic and has no data download step. See the root README for expected values and the separate frozen-data checks. The legacy example below is optional and writes local files.

The manuscript's six-region estimates come from production/SixRegion/code/fit.py and six.cpp. The optimizer uses 17 nodes and the 25-node score and information determine the final check and covariance. Here equal_region.R calls audit_fast in models.R. It starts at 9 nodes, checks at 17 and can retry at 17 with a 25-node check. It returns covariance from the optimization-level Hessian. This teaching implementation is intended for checking the contrast algebra. For exact production procedures use the relevant versioned source and original inputs. See the root LICENSE for software terms.

# Equal-region contrasts and joint donor permutations

Source nb2.R, models.R and equal_region.R. Apply `equal_region(d, axis)` to one outcome and one class, where axis is a column name. The input definition is given below. The returned log slope averages across all expected regions using the full covariance. On failure retain the status. To refit a core-only question, first restrict rows to the prespecified core and set expected to that set. To change only the weights, subset the returned slopes and both dimensions of the covariance, then use their mean and the square root of the matrix mean. These analyses differ.

Source joint_masks.R and call `joint_masks(eligible, complete)` on two logical matrices with identical donor and class ordering. The first slice is observed. Reuse each subsequent donor pattern across outcomes and both axes. The main v0.6 comparison uses 999 joint draws conditional on eligibility. The legacy within-class example below is for learning the data interface only. See code/test_equal.R for the numerical smoke test.

# Regional availability audit for negative-binomial pseudobulk models

Run `Rscript --vanilla example.R` from this directory. R 4.6.1 and statmod 1.5.2 were used. The example creates synthetic observations only. It writes a slope table and a diagnostic PDF. There is no project path dependency. The default core is DFC, MTG and MEC. Set the same core explicitly in both mask creation and model fitting for other studies.

Supply one row per donor and region in one cell class. The input fields are id (integer), region, sex (two levels), age, pmi, multi (library fraction), lib (positive all-gene UMI), y (raw count) and a numeric score standardized once across donors. Do not replace unavailable measurements with zero. Pass complete covariates, both sex levels, within-region technology variation and a full rank design. The example is deliberately restricted to designs with at least 50 donors, 20 repeat donors and 10 donors per retained region. The code fits a single normal donor random intercept using adaptive quadrature with a log link and conditional variance μ + μ²/φ.

- `regions_for_audit` returns the M1–M4 row masks. `audit_smd` subtracts the omitted group mean from the retained group mean and divides by the root mean within-group variance.
- `audit_masks` draws matched donor sets once for a cell class. Supply them unchanged across outcomes. The example uses ten draws for speed. This is a legacy single-class demonstration. For the current joint comparator use joint_masks.R.
- `audit_four` and `audit_design` construct baseline and restricted designs. `audit_fast` returns a status flag and withholds failed estimates.
- `audit_delete` and `audit_random` use checked Newton updates with fallback to the independent cold start. Warm refits retain the fixed coding of nuisance columns. `audit_lodo` requires an explicit frozen cutoff. Pass the number of source donors for the coordinated count, which is distinct from the actual deletion denominator. The illustrative 0.05 is not a new BH correction.
- `audit_tail` compares observed sign-aligned attenuation against simulated deletion sets, with a plus-one correction. Only compare M3 to the core-region baseline and M4 to the full baseline. Significant attenuation does not identify a causal source of missingness.
- `audit_plot` accepts a table with M1, M3 and M4 log slopes. Use multiple rows for a panel of outcomes. The demonstration has one synthetic outcome.

The caller controls filtering, score scaling, multiple testing and data permissions. Model convergence alone does not guarantee representativeness or cross-study comparability.

## Applying the audit to another cohort

Work in a writable copy. Only base R and statmod are needed. Run `Rscript --vanilla test.R` to test boundary cases and the entire synthetic example. It overwrites the synthetic example outputs. The study's input records are excluded. Source nb2.R, models.R, deep.R and endpoints.R in that order. The example loads the first three.

1. Align donor IDs across every class. Use one documented regional mapping. Standardize the pathology variable over distinct donors once. Check that every donor contributes a core region. This is required by audit_masks. Keep library sizes positive, counts nonnegative integers and subject covariates consistent. Supply a within-region variable technology fraction. A constant column gives a rank failure. Record filters before fitting.
2. Create masks once per class. Save the seed and donor ordering. Fit all eligible outcomes using audit_four. Group the resulting P values by model and planned family, use family_bh with missing slots retained, then freeze the discovery cutoff. If no cutoff exists, there is no discovery set to audit.
3. For each selected outcome, use audit_delete and audit_lodo with the original cutoff and the original cohort size as coordinated. Use all_pass for the primary endpoint. The secondary atleast80 field is study specific. Supply the complete vectors of restricted estimates and their model-specific q values to restricted_results separately for M3 and M4. Tabulate overlap before combining events. Track indeterminate fits separately.
4. For each class reuse the exact lists in masks$draws across genes, scores and designs. Pass the two matrices of random slopes, in the same row order as the M1 slopes, to sync_count. Rows are associations, columns are draws. Use complete=TRUE for the all-fits sensitivity. Do not shuffle columns across genes. The global ratios use M1 in both designs. Individual audit_tail calls use different baselines as described above.
5. Report the missingness contrast, cell classes, fixed score scale, failed fits and counts for every denominator. Run synthetic examples before any application. A severe change can reflect a change in the population or region mixture being estimated.

The example uses a simulated burden variable and an illustrative cutoff. It does not implement the full cohort scan, external data retrieval, annotation harmonization or publication workflow. R functions report estimates on the natural log scale. The output PDF is diagnostic only. Inspect coverage, gradients and convergence before interpreting results.
