# Complete-factor within-BSI analysis, 9 September 2026

Status: the first server request (26789) failed in the three cohort actions and
the release action could not start. Actual local OpenSAFELY workflow execution
reproduced a nullable `care_home` field being rejected during preparation. The
field now preserves missing values for model-specific exclusion. The corrected
six-action local workflow completed successfully, including extraction and release.
Server re-execution, disclosure review and manuscript integration remain
outstanding. This is an implementation record, not completed-analysis wording
for the manuscript.

## Question and study population

Among patients in the established hospital-coded BSI cohort, estimate the
association of each measured factor with resistance-coded BSI, using BSI with
no resistance code as the comparator. Both groups have BSI. Absence of a
resistance code does not establish microbiological susceptibility.

Restricting the analysis to patients who have BSI can introduce index-event
selection bias when a factor affects entry into that population. This is an
application of the selection principle discussed by
[Griffith and colleagues](https://www.nature.com/articles/s41467-020-19478-2),
not evidence that a particular BSI estimate is biased by a known amount.
Within-BSI associations therefore do not estimate the population risk of
developing BSI or acquiring antimicrobial resistance.

Reuse `output/dataset.csv.gz` and `output/full_factors/cases.csv.gz`. The second
file is anchored to every patient and index date in the established BSI extract.
Require unique patient IDs, identical patient membership and identical index
dates before combining the files. This analysis uses one index observation per
patient and no matching or population controls. It does not impose the separate
exact first-recorded incidence cohort definition.

The analysis window is 1 June 2017 to 30 June 2025. Retain recorded female or male
sex, consistent with the existing within-BSI models. Require observed,
non-negative age and the current exhaustive CA/HA classification. Analyse the
overall cohort, community-acquired BSI and hospital-acquired BSI separately.
These acquisition labels are the existing admission-based proxies; they do not
establish infection onset from a specimen date. Do not infer subgroup differences
from separate significance tests or overlapping confidence intervals.

## Factors and models

The specification contains 70 factors: 10 patient characteristics and 60 clinical
histories. The same 12 selected main-text factors are a subset. The existing
clinical definitions and code memberships are retained, including three
established disease unions. The long-term-condition count retains its existing
16-condition definition. It is not a count of the complete clinical-history list.
Full definitions remain in the supplement.

| Model | Formula for each factor X | Role |
|---|---|---|
| `age_sex_adj` | resistance code ~ X + age + age squared + sex | Primary complete-factor associations |
| `inequality_adj` | resistance code ~ X + age + age squared + sex + IMD + ethnicity | Additional case-mix adjustment |

Each factor is fitted separately using unconditional binomial logistic regression.
IMD and ethnicity are included once when either is the focal factor. The code
centres and scales age before constructing its quadratic term; this preserves the
same model space and focal ORs. The existing 12-factor joint model and its
11-factor COVID-excluded counterpart remain separate analyses and are not
overwritten. No joint 70-factor model is fitted: several disease definitions,
frailty components and disease counts overlap.

The additional IMD/ethnicity model is not a universal sufficient confounder set
for every exposure. These are adjusted associations. Neither attenuation between
models nor the selected joint model establishes causal effects, mediation or
independence from all other factors. The quadratic age form is retained for
comparability. Calendar period, provider clustering and unmeasured case mix are
not newly controlled by this expansion; the reported intervals use the standard
independent-patient logistic likelihood. Assess substantive and diagnostic
concerns after the real outputs, before deciding whether further sensitivity
models are needed.

Repeat both complete-factor models after excluding the recorded `covid_6w`
category. That branch contains 69 factors, with COVID itself omitted because it
is constant. This reproduces the established peri-index COVID exclusion. The
window spans 42 days before and after the BSI index, so it is not solely a
baseline exposure. The sensitivity evaluates dependence on this recorded group;
it does not establish that differential testing or reverse causation is removed.

There are 834 intended fits: 3 cohorts x 2 adjustment models x (70 + 69 factors).

## Categories, missingness and estimation

Use exactly these ethnicity display labels, preserving the existing underlying
classification: 1 White; 2 Mixed; 3 South Asian; 4 Black; 5 Other; 6 Not stated.
The raw extraction labels are used internally for mapping and are removed from
the release table. The reference is White.

Other references are IMD 5, no frailty, no prior-year antibiotic courses,
never smoking, no recorded long-term condition, normal BMI, and the absence of
the corresponding binary diagnosis, history, exposure or status. The complete
table includes the existing IMD unknown category, which was unavailable in the
earlier crude matched release. This does not invent an earlier estimate.

BMI models include adults aged 18 years or older. BMI missingness is an explicit
adult recording category. Children are excluded only from the BMI models.
Explicit missing-record categories for other variables retain their source
meaning. Actual missing values are handled per model and audited, without a
global complete-case restriction across 70 factors. Invalid Boolean values or
missing clinical-history flags fail validation rather than becoming disease
absence. Adult BMI values must satisfy the existing extraction range of 10 to
100 kg/m2.

Care-home residence is a nullable patient characteristic because its definition
combines a recorded event with an address-based flag. An unknown address flag
without a positive care-home event remains missing. The separate care-home
model excludes that missing value; the other separate-factor models retain the
patient when their own required variables are observed. No absent clinical
history or non-care-home status is inferred from a missing address field.

Report ORs and two-sided 95% pointwise Wald confidence intervals. These are
large-sample intervals, with their method recorded in every row. The earlier
12-factor scripts use profile-likelihood intervals with a Wald fallback. Thus
identical focal point estimates do not imply identical interval endpoints.
Do not replace the existing joint-model intervals with the new separate-model
intervals. The selected-factor point estimates and real-data denominators still
require reconciliation against the existing separate-model output.

Check outcome variation, reference availability, zero-outcome categorical cells,
convergence, boundary warnings, full rank, finite estimates and finite intervals.
Fits with warnings, non-convergence, rank deficiency or very unstable precision
are withheld for review. A standard-error threshold of 10 on the log-odds scale
is a conservative instability screen. These numerical screens are not a proof
that separation is absent. Categories or adjustment variables are not silently
dropped to rescue a failed model. Empty categories have no estimable contrast.
The table retains every planned display row with a generic unavailable status
when an estimate cannot be released.

For multi-level factors, provide one joint Wald test of the factor coefficients.
Also provide Holm-adjusted factor P values within each cohort, analysis population
and adjustment-model family. The primary overall age/sex-adjusted family contains
70 factors. Each COVID-excluded family contains 69. Unavailable tests contribute
P=1 internally to preserve the full planned family size and remain blank in the
release. Holm control does not require independence of the overlapping factors.
The supplementary families are secondary analyses; this is not a single
experiment-wide correction across all analyses. Report effect sizes and all
factors without selecting the main text or supplement by P value. Pointwise
confidence intervals are not multiplicity-adjusted intervals.

## Disclosure and outputs

Suppress a focal OR and its interval when either outcome has 7 or fewer patients
in the focal or reference category of the actual model population. Withhold the
factor test if any planned factor category is unavailable or sparse. Exact
support counts, warnings, exclusions and model diagnostics are highly sensitive
intermediate outputs. They are processed by code and cannot be viewed directly
by researchers.

The separate release action prepares three aggregate files for disclosure review:

1. `output/release/within_bsi_full_or.csv`: 1,158 planned rows, 97 per primary
   cohort/model and 96 per COVID-excluded cohort/model, including reference rows.
2. `output/release/within_bsi_full_cohort_n.csv`: rounded overall and adult-BMI
   denominators for each cohort and COVID population.
3. `output/release/within_bsi_full_model_review.csv`: reviewable generic fit
   status and disclosure-controlled model denominators for all 834 fits.

Counts of 1 to 7 are suppressed before rounding to the nearest 5. Totals and
percentages use rounded outcome counts. Check complementary disclosure across
CA/HA, COVID and age groups, and across the nested model populations. If a small
atomic cell makes a family of denominators unsafe, withhold that entire family.
The specific numerical reason for failed estimation remains in the highly
sensitive intermediate output; the review table uses `needs_review`.

These automatic checks support, and do not replace, the required disclosure
review. No real patient-level data are downloaded or copied to the local project.

## Relationship to coauthor comments

| Comment or instruction | Application |
|---|---|
| Vicki 51, 126; Darren 86, 108, 128: include the within-BSI comparison and remove uncompleted proposals | Implement and run the extension, then report completed released results. The manuscript is not updated to claim completion now. |
| Vicki 82, 102; Darren 84; Billy: one coherent full factor pool and selected main factors | Complete 70-factor specification, one focal factor per model, explicit 12-factor overlap, and full definitions in the supplement. |
| Diane 16: evidence supporting factor choice | Retain the verified prior-evidence references in the revised draft. The extension is not described as prespecified before earlier results. |
| Diane 13 to 15; Billy: ethnicity definition and names | Preserve codelist membership and hospital fallback; use the exact agreed 5+1 labels. |
| Vicki: COVID interpretation and sensitivity | Repeat the full association analysis in the COVID-excluded population; acknowledge timing and testing limitations. |
| Tjeerd: descriptive interpretation of inequality findings | Keep within-BSI coding associations distinct from population BSI associations and descriptive Shapley allocation. |
| Billy: direct, flowing manuscript wording | Integrate final methods and results naturally after release, without editorial accounts of replaced wording. |

Darren's ESPAUR comments remain outside this analysis change. Vicki's later
suggestions concerning devices, fungal infection, registration duration and
expanded ethnicity groups do not automatically become additional analyses.

## Execution and manuscript integration

Local validation means running the actual OpenSAFELY workflow, not standalone
R test scripts. The local command is:

```sh
opensafely run --force-run-dependencies --timestamps --concurrency 2 within_bsi_full_release
```

This must finish `generate_dataset`, `generate_full_factors_cases`, all three
cohort actions and `within_bsi_full_release` successfully. Preserve their
`metadata/` logs and exit statuses. Local dummy-data success does not establish
real-data server success. Also exercise generated copies of the supplied dummy tables through the same
ehrQL definitions and R containers. The local preparation script removes
artificial deterministic relationships between age, sex and resistance coding
and includes nullable care-home flags. It retains the existing clinical-history
and acquisition examples. The generated copies stay in the ignored metadata
folder and are not research data. The commands are recorded in
`dev/validate_within_bsi_full.sh`. No host-R test scripts are used.

Billy authorised synchronisation and execution for this change. Publish the
corrected code to the canonical repository and verify the new commit. Explicitly
request `within_bsi_full_all`, `within_bsi_full_CA`, `within_bsi_full_HA` and
`within_bsi_full_release` together so each failed action is retried. Reuse the
existing successful extracts; do not force extraction or matching dependencies.
Job request 26788
refreshes the existing 12/11-factor analyses on commit
`674e60f8d1defa68887b56577b8004f404e80901`; it does not contain this expansion.

After real-data execution, check the model review table, factors without released
estimates, BMI and per-model denominators, selected-factor point estimates against
the existing separate-model output, and the primary/COVID-excluded findings.
Do not substitute the mortality cohort denominator for a within-BSI denominator.
Request disclosure review of the three aggregate files. Then update Table S3
and its complete-factor figures, keeping separate-factor and selected joint-model
estimates explicitly identified. Use the actual complete output to select a few
substantively relevant main-text findings. Retain compatible coauthor wording
and live Zotero fields in the Diane-based Word document.

Method sources checked on 9 September 2026:
[R logistic regression documentation](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/glm.html),
[R multiple-testing documentation](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/p.adjust.html),
and [OpenSAFELY disclosure-control guidance](https://docs.opensafely.org/outputs/sdc/).
