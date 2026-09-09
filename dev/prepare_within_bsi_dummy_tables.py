#!/usr/bin/env python3
"""Prepare local-only input tables for OpenSAFELY workflow validation.

The original dummy tables contain deterministic age/sex/outcome dependencies
that make every complete-factor model non-estimable. Break those artificial
dependencies in a generated copy, retaining the existing clinical histories
and acquisition examples. No patient-level study data are used.
"""
from pathlib import Path
import csv
import random
import shutil

root = Path(__file__).resolve().parents[1]
source = root / "dummy_tables"
target = root / "metadata" / "within_bsi_dummy_tables"
target.mkdir(parents=True, exist_ok=True)
for path in source.glob("*.csv"):
    shutil.copy2(path, target / path.name)
rng = random.Random(20260909)


def update(name, change):
    path = target / name
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle)
        fields = reader.fieldnames
        rows = list(reader)
    for row in rows:
        change(row)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def demographics(row):
    row["sex"] = rng.choice(["female", "male"])
    row["date_of_birth"] = f"{rng.randint(1930, 2008)}-01-01"


def address(row):
    row["imd_rounded"] = str(rng.randrange(100, 32800, 100))
    row["care_home_is_potential_match"] = rng.choices(["F", "T", ""], [.75, .15, .10])[0]


resistant = {}


def resistance(row):
    # Apply a single independent status per synthetic patient consistently to
    # all their spells, preserving all non-AMR codes and the selected index.
    pid = row["patient_id"]
    if pid not in resistant:
        resistant[pid] = rng.random() < .30
    for field in ["all_diagnoses", "primary_diagnosis", "secondary_diagnosis"]:
        codes = [code for code in row[field].split("||") if not code.startswith(("U82", "U83"))]
        if field == "all_diagnoses" and resistant[pid]:
            codes.append("U822")
        row[field] = "||".join(codes)


update("patients.csv", demographics)
update("addresses.csv", address)
update("apcs.csv", resistance)
(target / "SYNTHETIC_ONLY.txt").write_text(
    "Generated from the repository dummy tables for local OpenSAFELY validation.\n"
    "These are not patient-level study data or research findings.\n"
)
print(target)
