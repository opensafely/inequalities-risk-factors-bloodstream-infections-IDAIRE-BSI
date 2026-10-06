"""Summarise paired definitions; exact aggregate outputs remain inside the TRE.

No patient identifiers or record-level data are printed. This first pass is a
count/ascertainment comparison, not a rerun of matching or adjusted models.
"""

import argparse
import csv
import gzip
from collections import Counter, defaultdict
from pathlib import Path


def truth(value):
    return value in (True, "True", "TRUE", "true", "T", "1")


def write_csv(path, fields, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def summarise(source, destination):
    destination.mkdir(parents=True, exist_ok=True)
    counts = {label: Counter() for label in ("old", "new")}
    annual = defaultdict(Counter)
    transitions = Counter()
    codes = Counter()
    control = Counter()
    qc = Counter({name: 0 for name in (
        "included_in_both", "changed_index_date", "changed_index_spell", "changed_acquisition",
        "old_cases_with_admission_date_tie", "new_cases_with_admission_date_tie",
    )})
    opener = gzip.open if str(source).endswith(".gz") else open
    with opener(source, "rt", newline="") as handle:
        for row in csv.DictReader(handle):
            included = {v: truth(row[f"{v}_eligible_paper"]) for v in counts}
            states = {}
            for label in counts:
                c = counts[label]
                if truth(row[f"{label}_eligible_extraction"]):
                    c["extraction_cases"] += 1
                if included[label]:
                    resistant = truth(row[f"{label}_amr"])
                    acq = row[f"{label}_acquisition"]
                    c["paper_cases"] += 1
                    c["resistant_cases"] += resistant
                    c["without_recorded_amr"] += not resistant
                    c[f"{acq}_cases"] += 1
                    c[f"{acq}_resistant"] += resistant
                    c["deaths_30d"] += truth(row[f"{label}_death_30d"])
                    c["resistant_deaths_30d"] += resistant and truth(row[f"{label}_death_30d"])
                    year = row[f"{label}_index_date"][:4]
                    annual[(label, year)]["cases"] += 1
                    annual[(label, year)]["resistant"] += resistant
                    states[label] = "AMR" if resistant else "no_recorded_AMR"
                    if int(row.get(f"{label}_tied_first_spells") or 0) > 1:
                        qc[f"{label}_cases_with_admission_date_tie"] += 1
                else:
                    states[label] = "not_in_paper_cohort"
            if included["old"] or included["new"]:
                transitions[(states["old"], states["new"])] += 1
            if included["old"] and included["new"]:
                qc["included_in_both"] += 1
                qc["changed_index_date"] += row["old_index_date"] != row["new_index_date"]
                qc["changed_index_spell"] += row["old_index_spell_id"] != row["new_index_spell_id"]
                qc["changed_acquisition"] += row["old_acquisition"] != row["new_acquisition"]
            for column, value in row.items():
                if column.startswith("new_added_") and included["new"] and truth(value):
                    codes[("new", column.removeprefix("new_added_"), "all_new_cases")] += 1
                    if not included["old"]:
                        codes[("new", column.removeprefix("new_added_"), "gained_cases")] += 1
                if column.startswith("old_removed_") and included["old"] and truth(value):
                    codes[("old", column.removeprefix("old_removed_"), "all_old_cases")] += 1
                    if not included["new"]:
                        codes[("old", column.removeprefix("old_removed_"), "lost_cases")] += 1
            if truth(row["control_base_eligible"]):
                excluded = {}
                for label in counts:
                    h = truth(row[f"{label}_has_hospital_record"])
                    g = truth(row[f"{label}_has_gp_record"])
                    excluded[label] = h or g
                    control[f"{label}_excluded_hospital"] += h
                    control[f"{label}_excluded_gp"] += g
                    control[f"{label}_excluded_gp_only"] += g and not h
                    control[f"{label}_excluded_any"] += h or g
                control["newly_excluded"] += excluded["new"] and not excluded["old"]
                control["no_longer_excluded"] += excluded["old"] and not excluded["new"]

    metrics = ["extraction_cases", "paper_cases", "resistant_cases", "without_recorded_amr",
               "CA_cases", "HA_cases", "CA_resistant", "HA_resistant", "deaths_30d", "resistant_deaths_30d"]
    overview = []
    for metric in metrics:
        old, new = counts["old"][metric], counts["new"][metric]
        overview.append(dict(metric=metric, old=old, new=new, difference=new-old,
                             percent_change=round(100*(new-old)/old, 4) if old else ""))
    for metric, num, den in [
        ("resistant_percent", "resistant_cases", "paper_cases"),
        ("mortality_30d_percent", "deaths_30d", "paper_cases"),
        ("resistant_mortality_30d_percent", "resistant_deaths_30d", "resistant_cases"),
    ]:
        values = {v: 100*counts[v][num]/counts[v][den] if counts[v][den] else None for v in counts}
        old, new = values["old"], values["new"]
        overview.append(dict(metric=metric, old=round(old,4) if old is not None else "",
                             new=round(new,4) if new is not None else "",
                             difference=round(new-old,4) if old is not None and new is not None else "",
                             percent_change=""))
    write_csv(destination/"overview.csv", ["metric", "old", "new", "difference", "percent_change"], overview)
    write_csv(destination/"annual.csv", ["definition", "year", "cases", "resistant", "resistant_percent"],
              [dict(definition=v, year=y, cases=c["cases"], resistant=c["resistant"],
                    resistant_percent=round(100*c["resistant"]/c["cases"],4))
               for (v,y),c in sorted(annual.items())])
    write_csv(destination/"transitions.csv", ["old_status", "new_status", "patients"],
              [dict(old_status=o,new_status=n,patients=c) for (o,n),c in sorted(transitions.items())])
    write_csv(destination/"code_contributions.csv", ["definition", "code", "group", "patients"],
              [dict(definition=v,code=code,group=g,patients=c) for (v,code,g),c in sorted(codes.items())])
    # Patients untouched by either codelist are intentionally absent from this
    # extract: report exclusion changes, not the size of the entire control pool.
    control["change_in_available_controls"] = control["no_longer_excluded"] - control["newly_excluded"]
    write_csv(destination/"control_exclusions.csv", ["metric", "patients"],
              [dict(metric=k,patients=v) for k,v in sorted(control.items())])
    write_csv(destination/"quality_checks.csv", ["metric", "patients"],
              [dict(metric=k,patients=v) for k,v in sorted(qc.items())])
    for v in counts:
        assert counts[v]["CA_cases"] + counts[v]["HA_cases"] == counts[v]["paper_cases"]
        assert counts[v]["resistant_cases"] + counts[v]["without_recorded_amr"] == counts[v]["paper_cases"]
    assert counts["new"]["paper_cases"]-counts["old"]["paper_cases"] == sum(
        c*((n != "not_in_paper_cohort")-(o != "not_in_paper_cohort")) for (o,n),c in transitions.items()
    )
    print("Paired codelist comparison complete. Aggregate files require TRE disclosure review.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    summarise(args.input, args.output_dir)
