#!/usr/bin/env python3
"""Rebuild deterministic dummy patients, APCS spells, and death records.

The remaining dummy tables retain their existing synthetic primary-care
histories. This script rebuilds the tables needed to exercise:

* every CA/HA decision branch;
* first-recorded and recurrent monthly BSI;
* resistance-coded and non-resistance-coded BSI;
* 30-day death from GP and ONS sources;
* non-female/male matched sets;
* prior admitted-patient histories for the expanded factor analysis.
"""

from __future__ import annotations

import csv
from datetime import date, timedelta
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
DUMMY = ROOT / "dummy_tables"
N_PATIENTS = 5000
N_BSI = 2500


def read_rows(name: str) -> list[dict[str, str]]:
    with (DUMMY / name).open(newline="") as handle:
        return list(csv.DictReader(handle))


def write_rows(
    name: str,
    fieldnames: list[str],
    rows: list[dict[str, object]],
) -> None:
    with (DUMMY / name).open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def add_months(start: date, months: int) -> date:
    month_index = start.year * 12 + start.month - 1 + months
    year, month_zero = divmod(month_index, 12)
    return date(year, month_zero + 1, start.day)


patients = read_rows("patients.csv")
patient_by_id = {int(row["patient_id"]): row for row in patients}

for patient_id in range(1, N_PATIENTS + 1):
    row = patient_by_id[patient_id]
    birth_year = 1945 + (patient_id % 16)
    if patient_id % 211 == 0:
        sex = "unknown"
    elif patient_id % 137 == 0:
        sex = "intersex"
    else:
        sex = "female" if patient_id % 2 == 0 else "male"
    row["date_of_birth"] = f"{birth_year}-01-01"
    row["sex"] = sex
    row["date_of_death"] = ""


addresses = read_rows("addresses.csv")
address_by_id = {int(row["patient_id"]): row for row in addresses}
imd_values = [3000, 11000, 16000, 23000, 28000]
for patient_id in range(1, N_PATIENTS + 1):
    row = address_by_id[patient_id]
    if patient_id <= N_BSI:
        within_month_sequence = (patient_id - 1) // 97
        row["imd_rounded"] = str(imd_values[within_month_sequence % 5])
    row["care_home_is_potential_match"] = (
        "T" if patient_id % 10 == 0 else "F"
    )
    row["care_home_requires_nursing"] = (
        "T" if patient_id % 20 == 0 else "F"
    )
    row["care_home_does_not_require_nursing"] = (
        "T" if patient_id % 20 == 10 else "F"
    )


clinical_events = read_rows("clinical_events.csv")
frailty_codes = {
    "mild": "925791000000100",
    "moderate": "925831000000107",
    "severe": "925861000000102",
}
clinical_events = [
    row
    for row in clinical_events
    if row["snomedct_code"] not in set(frailty_codes.values())
]
for patient_id in range(1, N_PATIENTS + 1):
    remainder = patient_id % 4
    category = {
        1: "mild",
        2: "moderate",
        3: "severe",
    }.get(remainder)
    if category is None:
        continue
    clinical_events.append(
        {
            "patient_id": patient_id,
            "date": "2016-01-01",
            "snomedct_code": frailty_codes[category],
            "ctv3_code": "",
            "numeric_value": "",
            "consultation_id": 900000 + patient_id,
        }
    )


apcs_fields = [
    "patient_id",
    "spell_id",
    "admission_date",
    "discharge_date",
    "primary_diagnosis",
    "secondary_diagnosis",
    "all_diagnoses",
    "discharge_destination",
    "admission_method",
]
apcs_rows: list[dict[str, object]] = []
ons_rows: list[dict[str, object]] = []
spell_counter = 1


def add_spell(
    patient_id: int,
    admission: date,
    discharge: date,
    primary: str,
    diagnoses: list[str],
    admission_method: str,
) -> None:
    global spell_counter
    unique_diagnoses = list(dict.fromkeys([primary, *diagnoses]))
    secondary = unique_diagnoses[1] if len(unique_diagnoses) > 1 else ""
    apcs_rows.append(
        {
            "patient_id": patient_id,
            "spell_id": f"S{spell_counter:07d}",
            "admission_date": admission.isoformat(),
            "discharge_date": discharge.isoformat(),
            "primary_diagnosis": primary,
            "secondary_diagnosis": secondary,
            "all_diagnoses": "||".join(unique_diagnoses),
            "discharge_destination": "84",
            "admission_method": admission_method,
        }
    )
    spell_counter += 1


history_codes = [
    "D509",
    "F410",
    "M190",
    "C509",
    "I10",
    "N183",
    "J449",
    "G20",
    "K500",
    "L400",
    "I500",
    "I480",
    "E119",
    "G409",
    "F320",
    "K570",
    "R42",
    "I802",
    "R060",
    "R296",
    "M800",
    "H540",
    "I350",
    "G810",
    "B20",
    "E780",
    "I950",
    "D849",
    "K580",
    "I251",
    "F200",
    "L890",
    "G470",
    "Z590",
    "E039",
    "N394",
    "R634",
]

for patient_id in range(1, N_PATIENTS + 1):
    selected = [
        history_codes[patient_id % len(history_codes)],
        history_codes[(patient_id * 7) % len(history_codes)],
        history_codes[(patient_id * 13) % len(history_codes)],
    ]
    history_date = date(2014, 1, 1) + timedelta(days=patient_id % 330)
    add_spell(
        patient_id,
        history_date,
        history_date + timedelta(days=2),
        selected[0],
        selected,
        "21",
    )


index_dates: dict[int, date] = {}


def is_resistant(within_month_sequence: int) -> bool:
    """Keep resistant and non-resistant BSI in every acquisition group.

    Patient IDs repeat across the 97 analysis months. Using the within-month
    sequence avoids an accidental correlation between resistance, calendar
    month, and the CA/HA decision branch.
    """
    return within_month_sequence % 9 != 0


for patient_id in range(1, N_BSI + 1):
    index = add_months(date(2017, 6, 10), (patient_id - 1) % 97)
    index += timedelta(days=patient_id % 10)
    index_dates[patient_id] = index
    patient_by_id[patient_id]["date_of_birth"] = f"{index.year - 70}-01-01"
    within_month_sequence = (patient_id - 1) // 97
    branch = within_month_sequence % 7
    resistant = is_resistant(within_month_sequence)

    if branch == 0:
        method, primary = "21", "A419"
    elif branch == 1:
        method = "2B" if within_month_sequence % 2 == 0 else "81"
        primary = "A419"
    elif branch == 2:
        method, primary = "21", "J189"
    elif branch == 3:
        method, primary = "11", "A419"
    elif branch == 4:
        method, primary = "12", "J189"
    elif branch == 5:
        method, primary = "31", "A419"
    else:
        method, primary = "31", "J189"

    diagnoses = ["A419", "R651"]
    if resistant:
        diagnoses.append("U829")
    add_spell(
        patient_id,
        index,
        index + timedelta(days=5),
        primary,
        diagnoses,
        method,
    )

    if branch == 0:
        if within_month_sequence % 2 == 0:
            add_spell(
                patient_id,
                index - timedelta(days=3),
                index - timedelta(days=1),
                "J189",
                ["J189"],
                "21",
            )
        else:
            add_spell(
                patient_id,
                index - timedelta(days=10),
                index + timedelta(days=1),
                "I500",
                ["I500"],
                "21",
            )

    if patient_id % 17 == 0:
        prior = date(2015, 1, 1) + timedelta(days=patient_id % 300)
        add_spell(
            patient_id,
            prior,
            prior + timedelta(days=4),
            "A419",
            ["A419"],
            "21",
        )

    recurrent = index + timedelta(days=45)
    if patient_id % 7 == 0 and recurrent <= date(2025, 6, 30):
        recurrent_diagnoses = ["A419"]
        if is_resistant(within_month_sequence + 1):
            recurrent_diagnoses.append("U830")
        add_spell(
            patient_id,
            recurrent,
            recurrent + timedelta(days=4),
            "A419",
            recurrent_diagnoses,
            "21",
        )

    death = None
    if resistant and patient_id % 3 == 0:
        death = index + timedelta(days=1 + patient_id % 25)
    elif not resistant and patient_id % 6 == 0:
        death = index + timedelta(days=1 + patient_id % 25)

    if death is not None:
        if patient_id % 2 == 0:
            patient_by_id[patient_id]["date_of_death"] = death.isoformat()
        else:
            ons_rows.append(
                {
                    "patient_id": patient_id,
                    "date": death.isoformat(),
                    "underlying_cause_of_death": "A419",
                    "cause_of_death_01": "A419",
                    "cause_of_death_02": "U829" if resistant else "",
                }
            )


write_rows(
    "patients.csv",
    ["patient_id", "date_of_birth", "sex", "date_of_death"],
    [patient_by_id[patient_id] for patient_id in range(1, N_PATIENTS + 1)],
)
write_rows(
    "addresses.csv",
    [
        "patient_id",
        "address_id",
        "start_date",
        "end_date",
        "imd_rounded",
        "rural_urban_classification",
        "msoa_code",
        "care_home_is_potential_match",
        "care_home_requires_nursing",
        "care_home_does_not_require_nursing",
    ],
    [address_by_id[patient_id] for patient_id in range(1, N_PATIENTS + 1)],
)
write_rows(
    "clinical_events.csv",
    [
        "patient_id",
        "date",
        "snomedct_code",
        "ctv3_code",
        "numeric_value",
        "consultation_id",
    ],
    clinical_events,
)
write_rows("apcs.csv", apcs_fields, apcs_rows)
write_rows(
    "ons_deaths.csv",
    [
        "patient_id",
        "date",
        "underlying_cause_of_death",
        "cause_of_death_01",
        "cause_of_death_02",
    ],
    ons_rows,
)

print(
    f"Rebuilt patients.csv ({N_PATIENTS} rows), "
    f"apcs.csv ({len(apcs_rows)} rows), and "
    f"ons_deaths.csv ({len(ons_rows)} rows)."
)
