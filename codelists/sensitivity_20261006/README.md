# BSI codelist sensitivity comparison, 6 October 2026

These are the three user-selected codelists prepared for a broad ascertainment
sensitivity analysis. They are held separately from the established study lists.

| File | Codes | Existing list | Added | Removed |
| --- | ---: | ---: | ---: | ---: |
| BSI_ICD10.csv | 56 | 39 | 19 | 2 |
| BSI_SNOMED.csv | 364 | 152 | 219 | 7 |
| AMR_ICD10.csv | 11 | 11 | 0 | 0 |

The hospital list contains both explicit sepsis codes and less specific infection
codes. A match is an operational proxy for possible BSI/sepsis, not confirmation
of bacterial bloodstream infection. The GP list is deliberately broad for control
exclusion. Explicit fungal and viral sepsis codes were removed. Non-specific
infection codes cannot establish bacterial aetiology or bloodstream involvement.

The sensitivity extract compares both definitions contemporaneously against the
same source database. It preserves selection of the first qualifying spell within
2017-01-01 to 2025-12-31, one-year registration eligibility, and the later manuscript
restriction to 2017-06-01 to 2025-06-30. A newly included earlier spell can change
eligibility, the index date, AMR status, acquisition classification and mortality.

AMR uses `apcs.all_diagnoses` across all consultant episodes within the selected
hospital spell, as in the established implementation. It does not link separate
hospital spells or transfer chains. This is co-recording, not microbiological
linkage of resistance to a bloodstream isolate.

The comparison has separate actions and writes exclusively to
`output/codelist_comparison_20261006/`. It does not rerun matching, adjusted models
or incidence measures. Control outputs quantify changes to BSI exclusions among
patients eligible at the established 2021-06-01 reference date; they are not the
size of the entire control pool or the number of matched controls.

Exact aggregate tables remain `highly_sensitive` within the TRE. The separate
`review_codelist_comparison` action prepares essential Level 4 comparison tables
with rounding to 5 and suppression of 1--7 counts and small paired differences,
including suppression of related values to prevent recovery by subtraction.
Output-checker review is still required before release. Code contributions overlap
and must not be added together. Admission-date ties are counted for review because
the baseline selects by admission date without an explicit tie-breaker.

Run the isolated pipeline locally with:

```sh
opensafely run review_codelist_comparison
```

The extraction also runs 16 synthetic assurance cases, including BSI and AMR in
different episodes of one spell, AMR in an unrelated spell, new and removed codes,
index-date shifts, registration eligibility and the CA/HA priority rules.

`project.yaml` already uses version `5.0`, and all actions have explicit image
versions. No version migration is needed for this branch.

Reference: [OpenSAFELY APCS schema](https://docs.opensafely.org/ehrql/reference/schemas/tpp/#apcs).
