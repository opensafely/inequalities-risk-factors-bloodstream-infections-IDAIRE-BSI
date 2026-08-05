#!/usr/bin/env python3
"""Assertions for the deterministic local OpenSAFELY test outputs."""

from __future__ import annotations

import csv
import gzip
from collections import Counter
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def read_csv(path: Path) -> list[dict[str, str]]:
    opener = gzip.open if path.suffix == ".gz" else path.open
    if path.suffix == ".gz":
        handle = opener(path, "rt", newline="")
    else:
        handle = opener(newline="")
    with handle:
        return list(csv.DictReader(handle))


cases = read_csv(ROOT / "output/dataset.csv.gz")
assert cases, "The case dataset is empty"

first_recorded_cases = read_csv(
    ROOT / "output/first_recorded_cases.csv.gz"
)
assert first_recorded_cases, "The first-recorded case dataset is empty"
assert len(first_recorded_cases) < len(cases), (
    "Dummy data must exercise the prior-BSI exclusion"
)
assert {
    "index_date", "age", "sex", "imd_quintile",
    "bsi_acquisition", "has_amr",
}.issubset(first_recorded_cases[0])

acquisition = Counter(row["bsi_acquisition"] for row in cases)
assert set(acquisition) == {"CA", "HA"}
assert min(acquisition.values()) > 100

basis = Counter(row["bsi_acquisition_basis"] for row in cases)
expected_basis = {
    "other_admission_within_2d_or_overlapping",
    "transfer_admission",
    "emergency_non_transfer",
    "elective_primary_bsi",
    "elective_non_primary_bsi",
    "other_method_primary_bsi",
    "other_method_non_primary_bsi",
}
assert expected_basis.issubset(basis)
assert all(basis[name] > 20 for name in expected_basis)

assert {"T", "F"}.issubset(
    Counter(row["has_amr"] for row in cases)
)
assert {"T", ""}.issubset(
    Counter(row["death_within_30_days"] for row in cases)
)
assert any(
    row["sex"] not in {"female", "male"}
    for row in cases
), "Dummy data must exercise invalid-sex exclusion"
assert any(
    row["other_admission_within_2d_or_overlapping"] == "T"
    for row in cases
)

release_files = [
    "rates_its.csv",
    "risk_factor_or.csv",
    "baseline_full.csv",
    "mortality.csv",
    "imd_gap_attenuation.csv",
]
for name in release_files:
    rows = read_csv(ROOT / "output/release" / name)
    assert rows, f"{name} is empty"
    assert len(rows) <= 5000, f"{name} exceeds the 5000-row release limit"

rate_rows = read_csv(ROOT / "output/release/rates_its.csv")
expected_rate_groups = set(
    product(
        ("first_recorded",),
        ("bsi", "resistance_coded_bsi"),
        ("all", "CA", "HA"),
    )
)
observed_rate_groups = {
    (row["event_definition"], row["outcome"], row["acquisition"])
    for row in rate_rows
}
assert expected_rate_groups.issubset(observed_rate_groups)
assert not any(
    row["event_definition"] == "monthly_unique"
    for row in rate_rows
), "Monthly unique-patient burden must not be released"
for group in expected_rate_groups:
    monthly_group = [
        row
        for row in rate_rows
        if row["record_type"] == "monthly_age_standardised_rate"
        and row["imd_quintile"] == "All"
        and (
            row["event_definition"],
            row["outcome"],
            row["acquisition"],
        )
        == group
    ]
    assert len(monthly_group) == 97, f"Unexpected monthly row count for {group}"
    assert any(
        row["numerator"] and float(row["numerator"]) > 0
        for row in monthly_group
    ), f"No positive released dummy numerator for {group}"

overall_model_groups = {
    (row["event_definition"], row["outcome"], row["acquisition"])
    for row in rate_rows
    if row["record_type"] == "its_overall"
    and row["parameter"] != "Not estimable"
}
assert expected_rate_groups.issubset(
    overall_model_groups
), "At least one overall ITS path was not exercised"
assert {
    "time", "step_covid", "time_after_covid",
    "step_post_covid", "time_after_post_covid",
} == {
    row["term"]
    for row in rate_rows
    if row["record_type"] == "its_overall"
}, "Incidence ITS must use explicit boundary terms"

risk_rows = read_csv(ROOT / "output/release/risk_factor_or.csv")
assert {"all", "CA", "HA"} == {row["cohort"] for row in risk_rows}
assert {
    "fully_adjusted_12_factor",
    "crude_matched_60_factor",
} == {row["analysis"] for row in risk_rows}

mortality_rows = read_csv(ROOT / "output/release/mortality.csv")
assert {
    "mortality_summary",
    "resistance_mortality_or",
    "risk_factor_mortality_or",
    "monthly_age_standardised_mortality",
    "mortality_its",
    "mortality_imd_interaction",
}.issubset({row["record_type"] for row in mortality_rows})
assert set(product(
    ("all", "CA", "HA"),
    ("all", "resistance_coded", "no_resistance_code"),
)) == {
    (row["cohort"], row["resistance_status"])
    for row in mortality_rows
    if row["record_type"] == "mortality_its"
}, "All nine mortality ITS paths must be represented"
assert not {
    "time_c", "periodduring_covid", "periodpost_covid",
}.intersection({
    row["variable"]
    for row in mortality_rows
    if row["record_type"] == "mortality_its"
}), "Legacy mortality ITS terms remain"

baseline_rows = read_csv(ROOT / "output/release/baseline_full.csv")
assert {
    "sex_display", "age_group", "region_baseline",
    "rural_urban_baseline", "study_period", "imd_unknown",
    "bmi_not_applicable_under18",
}.issubset({row["variable"] for row in baseline_rows})

attenuation_rows = read_csv(
    ROOT / "output/release/imd_gap_attenuation.csv"
)
assert {
    "nested_model",
    "factor_marginal",
    "factor_unique",
    "domain_shapley",
}.issubset({row["record_type"] for row in attenuation_rows})

print("Dummy output assertions passed")
