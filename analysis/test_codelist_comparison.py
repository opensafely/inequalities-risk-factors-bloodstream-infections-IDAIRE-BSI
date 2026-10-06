"""Tests of paired changes, manuscript-window handling and control exclusions."""
import csv
import tempfile
import unittest
from pathlib import Path
from analysis.codelist_comparison import summarise
from analysis.codelist_comparison_review import REDACTED, review_annual, review_controls, review_overview


def row(old=False, new=False, old_amr=False, new_amr=False, **values):
    result = {"control_base_eligible": True}
    for label, present, amr in (("old",old,old_amr),("new",new,new_amr)):
        result.update({f"{label}_eligible_paper": present, f"{label}_eligible_extraction": present,
                       f"{label}_amr": amr, f"{label}_acquisition": "CA",
                       f"{label}_index_date": "2020-06-01", f"{label}_index_spell_id": "1",
                       f"{label}_death_30d": False, f"{label}_has_hospital_record": present,
                       f"{label}_has_gp_record": False, f"{label}_tied_first_spells": 1})
    result.update(values)
    return result


class ComparisonTest(unittest.TestCase):
    def test_disclosure_control_small_difference_suppresses_complements(self):
        rows=[{"metric":k,"old":"100","new":"120"} for k in
              ("paper_cases","resistant_cases","deaths_30d","resistant_deaths_30d")]
        rows.append({"metric":"HA_cases","old":"100","new":"104"})
        self.assertTrue(all(r["old"]==REDACTED for r in review_overview(rows)))

    def test_disclosure_control_percentages_use_rounded_counts(self):
        rows=[{"metric":k,"old":str(a),"new":str(b)} for k,a,b in
              (("paper_cases",103,203),("resistant_cases",13,23),
               ("deaths_30d",23,43),("resistant_deaths_30d",8,18))]
        result={r["metric"]:r for r in review_overview(rows)}
        self.assertEqual(result["resistant_percent"]["old"],14.3)
        self.assertEqual(result["resistant_cases"]["difference"],10)

    def test_disclosure_control_annual_complement_and_control_net(self):
        annual=review_annual([dict(definition="old",year="2020",cases="100",resistant="96")])
        self.assertEqual(annual[0]["cases"],REDACTED)
        controls=review_controls([dict(metric="newly_excluded",patients="102"),
                                  dict(metric="no_longer_excluded",patients="18"),
                                  dict(metric="change_in_available_controls",patients="-84")])
        self.assertEqual({r["metric"]:r["patients"] for r in controls}["change_in_available_controls"],-80)

    def run_summary(self, rows):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        path = Path(tmp.name)
        with (path/"input.csv").open("w", newline="") as f:
            writer=csv.DictWriter(f, fieldnames=sorted(set().union(*(r.keys() for r in rows))))
            writer.writeheader()
            writer.writerows(rows)
        summarise(path/"input.csv",path/"results")
        def read(name):
            with (path/"results"/name).open() as f:
                return list(csv.DictReader(f))
        return read

    def test_paired_cases_amr_and_gp_control_changes(self):
        read=self.run_summary([
            row(True,True,True,True,old_death_30d=True,new_death_30d=True),
            row(False,True,False,True,new_added_A230=True),
            row(True,False,False,False,old_removed_B377=True),
            row(False,False,new_has_gp_record=True),
            row(False,False,old_has_gp_record=True),
        ])
        overview={r["metric"]:r for r in read("overview.csv")}
        self.assertEqual(overview["paper_cases"]["difference"],"0")
        self.assertEqual(overview["resistant_cases"]["difference"],"1")
        self.assertEqual(overview["resistant_percent"]["old"],"50.0")
        self.assertEqual(overview["resistant_percent"]["new"],"100.0")
        control={r["metric"]:int(r["patients"]) for r in read("control_exclusions.csv")}
        self.assertEqual(control["newly_excluded"],2)
        self.assertEqual(control["no_longer_excluded"],2)
        self.assertEqual(control["change_in_available_controls"],0)
        self.assertEqual(control["new_excluded_gp_only"],1)

    def test_index_move_before_paper_window_is_not_counted(self):
        read=self.run_summary([row(True,False,new_eligible_extraction=True,new_has_hospital_record=True,
                                  new_index_date="2017-03-01")])
        overview={r["metric"]:r for r in read("overview.csv")}
        self.assertEqual(overview["extraction_cases"]["new"],"1")
        self.assertEqual(overview["paper_cases"]["new"],"0")
        self.assertEqual(overview["resistant_percent"]["new"],"")
        self.assertEqual(read("annual.csv")[0]["definition"],"old")

    def test_changes_in_existing_cases_and_null_amr(self):
        read=self.run_summary([row(True,True,old_amr="",new_amr="",
                                  new_index_date="2019-06-01",new_index_spell_id="2",
                                  new_acquisition="HA", old_tied_first_spells=2)])
        qc={r["metric"]:int(r["patients"]) for r in read("quality_checks.csv")}
        self.assertEqual(qc["changed_index_date"],1)
        self.assertEqual(qc["changed_index_spell"],1)
        self.assertEqual(qc["changed_acquisition"],1)
        self.assertEqual(qc["old_cases_with_admission_date_tie"],1)
        self.assertEqual(read("transitions.csv")[0]["new_status"],"no_recorded_AMR")


if __name__ == "__main__":
    result = unittest.main(exit=False).result
    if not result.wasSuccessful():
        raise SystemExit(1)
    marker = Path("output/codelist_comparison_20261006/tests_passed.txt")
    marker.parent.mkdir(parents=True, exist_ok=True)
    marker.write_text("Synthetic comparison tests passed. No real patient data used.\n")
