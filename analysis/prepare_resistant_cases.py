"""
IDAIRE-BSI Study — Prepare resistant-BSI cases for matching.

Filters `output/dataset.csv.gz` to the resistant-only subset
(has_amr == True) and writes `output/matched/resistant_cases.csv.gz`,
which is the input for the OpenSAFELY `matching:v1.2.4` reusable
action. Non-resistant BSI cases stay in the all-BSI dataset and are
used downstream in the Step 3 (Cox: resistant vs non-resistant)
analysis only.

This script intentionally does NOT call osmatching directly —
matching is performed by the reusable action declared in project.yaml,
which exposes a stable cli (`matching:v1.2.4 --cases ... --controls ...`)
and avoids API drift between osmatching package versions.
"""

from pathlib import Path
import sys

import pandas as pd


ALL_CASES_CSV       = "output/dataset.csv.gz"
RESISTANT_CASES_CSV = "output/matched/resistant_cases.csv.gz"
OUTPUT_DIR          = Path("output/matched")
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)


def main() -> None:
    print(f"[prepare] Loading {ALL_CASES_CSV}")
    all_cases = pd.read_csv(ALL_CASES_CSV, low_memory=False)
    print(f"[prepare]   total BSI N = {len(all_cases):,}")

    resistant_mask = (
        all_cases["has_amr"].astype(str)
        .str.lower()
        .isin(["true", "1", "t"])
    )
    resistant_cases = all_cases[resistant_mask].copy()

    if "index_date" not in resistant_cases.columns:
        sys.exit(
            "ERROR: resistant cases lack `index_date`. The OpenSAFELY "
            "matching action needs an explicit index_date column to "
            "anchor each case for inheritance."
        )

    resistant_cases.to_csv(
        RESISTANT_CASES_CSV, index=False, compression="gzip"
    )
    print(f"[prepare]   resistant cases N = {len(resistant_cases):,}"
          f" (saved to {RESISTANT_CASES_CSV})")


if __name__ == "__main__":
    main()
