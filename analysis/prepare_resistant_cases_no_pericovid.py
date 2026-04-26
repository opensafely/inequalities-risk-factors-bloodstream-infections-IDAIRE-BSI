"""
IDAIRE-BSI Study — Prepare resistant-BSI cases for sensitivity matching
with peri-index COVID excluded.

Two-step filter on `output/dataset.csv.gz`:
  1. has_amr == True   (resistant BSI only)
  2. covid_6w  == False (no SGSS or GP COVID record within +/-6 weeks
                          of the BSI index date)

Output:
  output/matched/resistant_cases_no_pericovid.csv.gz

Used as input to the parallel `match_cases_controls_no_pericovid`
matching action — a separate sensitivity branch from the primary
analysis. Controls are NOT pre-filtered here because the existing
`generate_controls` extraction is anchored at a fixed reference date
(2021-06-01), not at any case-specific BSI date; covid_6w cannot be
defined for those rows in a meaningful way. Instead, controls are
filtered POST-matching in `generate_controls_inherited_no_pericovid`,
where each control inherits its matched case's index date and so has a
well-defined ±6-week COVID window.

Result: matched sets where the case had no peri-index COVID, and any
control with peri-inherited-index COVID is dropped from the set in the
inherited extraction (set may end with <6 controls).
"""

from pathlib import Path
import sys

import pandas as pd


ALL_CASES_CSV   = "output/dataset.csv.gz"
NOPC_CASES_CSV  = "output/matched/resistant_cases_no_pericovid.csv.gz"
OUTPUT_DIR      = Path("output/matched")
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)


def _truthy(series: pd.Series) -> pd.Series:
    return series.astype(str).str.lower().isin(["true", "1", "t"])


def main() -> None:
    print(f"[prepare_no_pericovid] Loading {ALL_CASES_CSV}")
    all_cases = pd.read_csv(ALL_CASES_CSV, low_memory=False)
    print(f"[prepare_no_pericovid]   total BSI N = {len(all_cases):,}")

    resistant_mask = _truthy(all_cases["has_amr"])
    resistant = all_cases[resistant_mask].copy()
    print(f"[prepare_no_pericovid]   resistant N = {len(resistant):,}")

    if "covid_6w" not in resistant.columns:
        sys.exit(
            "ERROR: cases dataset is missing the `covid_6w` column. "
            "Re-run generate_dataset after the latest dataset_definition.py "
            "(covid_6w should be emitted there)."
        )

    pericovid_mask = _truthy(resistant["covid_6w"])
    no_pericovid   = resistant[~pericovid_mask].copy()
    print(f"[prepare_no_pericovid]   resistant + no peri-COVID = "
          f"{len(no_pericovid):,} ({len(no_pericovid)/max(len(resistant), 1):.1%})")

    if "index_date" not in no_pericovid.columns:
        sys.exit(
            "ERROR: cases lack `index_date`. The matching action needs an "
            "explicit index_date column."
        )

    no_pericovid.to_csv(NOPC_CASES_CSV, index=False, compression="gzip")
    print(f"[prepare_no_pericovid] Saved {NOPC_CASES_CSV}")


if __name__ == "__main__":
    main()
