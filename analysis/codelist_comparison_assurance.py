"""Synthetic edge cases for codelist and spell-wide AMR ascertainment."""
from datetime import date
from analysis.codelist_comparison_dataset import dataset


def spell(ident, diagnoses, admitted="2020-06-01", discharged="2020-06-10", primary="A419", method="21"):
    return dict(apcs_ident=ident, all_diagnoses=diagnoses,
                admission_date=date.fromisoformat(admitted),
                discharge_date=date.fromisoformat(discharged) if discharged else None,
                primary_diagnosis=primary, admission_method=method)


def patient(spells=(), gp_code=None, expected=None, registered="2010-01-01", in_population=True):
    return {
        "patients": {"date_of_birth": date(1980, 1, 1), "sex": "female"},
        "ons_deaths": [],
        "practice_registrations": [{"start_date": date.fromisoformat(registered), "practice_pseudo_id": 1}],
        "apcs": list(spells),
        "clinical_events": [{"date": date(2020, 6, 1), "snomedct_code": gp_code}] if gp_code else [],
        "expected_in_population": in_population,
        "expected_columns": expected or {},
    }


test_data = {
    # Codes in separate consultant episodes within one APCS spell MUST match.
    1: patient([spell(11, "||A419,J189||U821")], expected={
        "old_eligible_paper": True, "new_eligible_paper": True,
        "old_amr": True, "new_amr": True, "old_acquisition": "CA", "new_acquisition": "CA"}),
    # An unrelated admission must not supply AMR for the first BSI admission.
    2: patient([spell(21, "||A419"), spell(22, "||U821", "2020-08-01", "2020-08-10", "J189")],
        expected={"old_amr": False, "new_amr": False}),
    3: patient([spell(31, "||A230,U821", primary="A230")], expected={
        "old_eligible_paper": False, "new_eligible_paper": True, "new_amr": True}),
    4: patient([spell(41, "||B377,U821", primary="B377")], expected={
        "old_eligible_paper": True, "new_eligible_paper": False}),
    # GP-only new code affects control exclusions, never hospital case membership.
    5: patient(gp_code="105592009", expected={
        "old_has_gp_record": False, "new_has_gp_record": True,
        "old_eligible_paper": False, "new_eligible_paper": False, "control_base_eligible": True}),
    6: patient(gp_code="447841007", expected={"old_has_gp_record": True, "new_has_gp_record": False}),
    # Earlier newly included code can move the index OUT of the manuscript window.
    7: patient([spell(71, "||A230", "2017-03-01", "2017-03-10", "A230"), spell(72, "||A419")],
        expected={"old_eligible_paper": True, "new_eligible_paper": False,
                  "new_eligible_extraction": True, "new_index_date": date(2017, 3, 1)}),
    8: patient([spell(81, "||A419")], registered="2020-01-01", expected={
        "old_eligible_paper": False, "new_eligible_paper": False}),
    # Recent discharge overrides an emergency admission in the HA/CA hierarchy.
    9: patient([spell(91, "||J189", "2020-05-01", "2020-05-30", "J189"), spell(92, "||A419")],
        expected={"old_acquisition": "HA", "new_acquisition": "HA"}),
    10: patient([spell(101, "||A419", method="2B")], expected={
        "old_acquisition": "HA", "new_acquisition": "HA"}),
    # The PRIMARY code is evaluated against the list being compared.
    11: patient([spell(111, "||A230,A419", primary="A230", method="11")], expected={
        "old_acquisition": "HA", "new_acquisition": "CA"}),
    12: patient([spell(121, "||J189,U821", primary="J189")], in_population=False),
    # Prefix O85 must match the padded inpatient representation O85X.
    13: patient([spell(131, "||O85X,U821", primary="O85X")], expected={
        "old_eligible_paper": True, "new_eligible_paper": True, "new_amr": True}),
    # Broad postoperative codes remain broad; the test must not imply culture confirmation.
    14: patient([spell(141, "||T814,B956,U821", primary="T814")], expected={
        "old_eligible_paper": True, "new_eligible_paper": True, "new_amr": True}),
    15: patient([spell(151, "||A419", primary=None, method=None)], expected={
        "old_acquisition": "HA", "new_acquisition": "HA"}),
    # First BSI is selected before applying one-year registration eligibility.
    16: patient([spell(161,"||A419","2017-06-01","2017-06-10"), spell(162,"||A419")],
        registered="2017-01-01", expected={"old_eligible_paper": False,"new_eligible_paper": False}),
}

test_data[1]["ons_deaths"] = {"date": date(2020, 6, 20)}
test_data[1]["expected_columns"].update(old_death_30d=True, new_death_30d=True)
