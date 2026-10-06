"""Prepare essential aggregate comparisons for Level 4 review.

Suppress 1--7 counts and small nonzero old/new differences. Suppress the whole
related table if any such value is present, preventing recovery via table totals
or complementary rows. Round counts to 5; derive differences and percentages
from rounded counts only. Output-checker review is still needed before release.
"""
import argparse
import csv
from pathlib import Path
from analysis.codelist_comparison import write_csv

REDACTED = "[REDACTED]"


def small(n):
    return 0 < abs(n) <= 7


def round5(n):
    return round(n / 5) * 5


def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def review_overview(rows):
    counts = [r for r in rows if not r["metric"].endswith("_percent")]
    suppress = any(small(v) for r in counts for v in (
        int(r["old"]), int(r["new"]), int(r["new"])-int(r["old"])))
    output = []
    rounded = {}
    for r in counts:
        old, new = round5(int(r["old"])), round5(int(r["new"]))
        rounded[r["metric"]] = old,new
        output.append(dict(metric=r["metric"], old=REDACTED if suppress else old,
                           new=REDACTED if suppress else new,
                           difference=REDACTED if suppress else new-old,
                           percent_change=REDACTED if suppress else round(100*(new-old)/old,1) if old else ""))
    for metric,num,den in (
        ("resistant_percent","resistant_cases","paper_cases"),
        ("mortality_30d_percent","deaths_30d","paper_cases"),
        ("resistant_mortality_30d_percent","resistant_deaths_30d","resistant_cases"),
    ):
        a,b=rounded[num]; c,d=rounded[den]
        old=round(100*a/c,1) if c else None
        new=round(100*b/d,1) if d else None
        output.append(dict(metric=metric,old=REDACTED if suppress else old,
                           new=REDACTED if suppress else new,
                           difference=REDACTED if suppress else round(new-old,1) if old is not None and new is not None else "",
                           percent_change=""))
    return output


def review_annual(rows):
    values={(r["definition"],r["year"]): (int(r["cases"]),int(r["resistant"])) for r in rows}
    suppress=any(small(v) for pair in values.values() for v in pair)
    for year in {r["year"] for r in rows}:
        old,new=values.get(("old",year),(0,0)),values.get(("new",year),(0,0))
        suppress |= any(small(b-a) for a,b in zip(old,new))
        # Complementary non-AMR counts also require protection.
        suppress |= any(small(n-r) for n,r in (old,new))
    output=[]
    for row in rows:
        n,r=values[row["definition"],row["year"]]
        n,r=round5(n),round5(r)
        output.append(dict(definition=row["definition"],year=row["year"],
                           cases=REDACTED if suppress else n,
                           resistant=REDACTED if suppress else r,
                           resistant_percent=REDACTED if suppress else round(100*r/n,1) if n else ""))
    return output


def review_controls(rows):
    raw={r["metric"]:int(r["patients"]) for r in rows}
    suppress=any(small(v) for v in raw.values())
    for suffix in ("excluded_hospital","excluded_gp","excluded_gp_only","excluded_any"):
        suppress |= small(raw.get(f"new_{suffix}",0)-raw.get(f"old_{suffix}",0))
    rounded={k:round5(v) for k,v in raw.items()}
    rounded["change_in_available_controls"]=(rounded.get("no_longer_excluded",0)-rounded.get("newly_excluded",0))
    return [dict(metric=k,patients=REDACTED if suppress else v) for k,v in sorted(rounded.items())]


def main(source, destination):
    destination.mkdir(parents=True,exist_ok=True)
    write_csv(destination/"overview.csv",["metric","old","new","difference","percent_change"],
              review_overview(read(source/"overview.csv")))
    write_csv(destination/"annual.csv",["definition","year","cases","resistant","resistant_percent"],
              review_annual(read(source/"annual.csv")))
    write_csv(destination/"control_exclusions.csv",["metric","patients"],
              review_controls(read(source/"control_exclusions.csv")))
    (destination/"README.txt").write_text(
        "Paired codelist sensitivity comparison: old vs new definitions on the same data.\n"
        "AMR, eligibility, study dates and acquisition rules are unchanged.\n"
        "Counts rounded to 5. Each related table is suppressed if a count or paired\n"
        "nonzero difference of 1--7 is present. Differences/percentages use rounded counts.\n"
        "Percentage-row differences are percentage points; count-row differences are counts.\n"
        "Control output describes exclusion changes, not matched controls or the full control pool.\n"
        "No incidence or adjusted effect estimates were rerun. No microbiological linkage is inferred.\n"
        "Requires output-checker review, including cross-table disclosure, before release.\n"
    )
    print("Review tables prepared with disclosure control; no patient data printed.")


if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--input-dir",type=Path,required=True)
    parser.add_argument("--output-dir",type=Path,required=True)
    args=parser.parse_args()
    main(args.input_dir,args.output_dir)
