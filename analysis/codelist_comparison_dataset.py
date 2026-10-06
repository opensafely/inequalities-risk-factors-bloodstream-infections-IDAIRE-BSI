"""Paired, minimal sensitivity extract; the established pipeline is unchanged.

Each list chooses its own first qualifying hospital spell using the original
2017--2025 extraction window and registration/death eligibility. The manuscript
window is applied afterwards, exactly as in the established descriptive analysis.
AMR is searched across ALL consultant episodes in the selected APCS spell.
"""

from ehrql import case, codelist_from_csv, create_dataset, days, minimum_of, when, years
from ehrql.tables.tpp import apcs, clinical_events, ons_deaths, patients, practice_registrations
from analysis.bsi_acquisition import (
    EMERGENCY_NON_TRANSFER_METHODS,
    TRANSFER_ADMISSION_METHODS,
    has_other_admission_in_lookback_window,
)

START, END = "2017-01-01", "2025-12-31"
PAPER_START, PAPER_END = "2017-06-01", "2025-06-30"
REFERENCE = "2021-06-01"


def codes(path):
    return codelist_from_csv(path, column="code")


old_hospital = codes("codelists/user-BillyZhongUOM-bloodstream_infection_icd10.csv")
old_gp = codes("codelists/user-BillyZhongUOM-bsi_snomed_primary_care.csv")
old_amr = codes("codelists/user-BillyZhongUOM-idaire-bsi-antimicrobial-resistance-icd10.csv")
new_hospital = codes("codelists/sensitivity_20261006/BSI_ICD10.csv")
new_gp = codes("codelists/sensitivity_20261006/BSI_SNOMED.csv")
new_amr = codes("codelists/sensitivity_20261006/AMR_ICD10.csv")
assert set(old_amr) == set(new_amr), "This comparison holds the AMR codelist fixed"

dataset = create_dataset()
dataset.configure_dummy_data(population_size=1000)
death = minimum_of(patients.date_of_death, ons_deaths.date)
hospital = apcs.where(apcs.admission_date.is_on_or_between(START, END))
gp = clinical_events.where(clinical_events.date.is_on_or_between(START, END))


def registered(date):
    return (
        practice_registrations.where(
            practice_registrations.start_date.is_on_or_before(date - years(1))
        )
        .except_where(practice_registrations.end_date.is_on_or_before(date))
        .exists_for_patient()
    )


def add_definition(label, hospital_codes, gp_codes, amr_codes):
    spells = hospital.where(hospital.all_diagnoses.contains_any_of(hospital_codes))
    # Match the original ordering, including its handling of admission-date ties.
    first = spells.sort_by(spells.admission_date).first_for_patient()
    index = first.admission_date
    eligible = (
        spells.exists_for_patient()
        & registered(index)
        & patients.date_of_birth.is_on_or_before(END)
        & (death.is_after(START) | death.is_null())
    )
    primary = first.primary_diagnosis.is_in(hospital_codes)
    recent = has_other_admission_in_lookback_window(first)
    acquisition = case(
        when(recent).then("HA"),
        when(first.admission_method.is_in(TRANSFER_ADMISSION_METHODS)).then("HA"),
        when(first.admission_method.is_in(EMERGENCY_NON_TRANSFER_METHODS)).then("CA"),
        when(primary).then("CA"),
        otherwise="HA",
    )
    variables = {
        "has_hospital_record": spells.exists_for_patient(),
        "has_gp_record": gp.where(gp.snomedct_code.is_in(gp_codes)).exists_for_patient(),
        "index_date": index,
        "index_spell_id": first.apcs_ident,
        "eligible_extraction": eligible,
        "eligible_paper": eligible & index.is_on_or_between(PAPER_START, PAPER_END),
        "amr": first.all_diagnoses.contains_any_of(amr_codes),
        "acquisition": acquisition,
        "primary_bsi": primary,
        "death_30d": death.is_on_or_between(index, index + days(30)),
        "tied_first_spells": spells.where(spells.admission_date == index).count_for_patient(),
    }
    for name, value in variables.items():
        setattr(dataset, f"{label}_{name}", value)
    return first


old_first = add_definition("old", old_hospital, old_gp, old_amr)
new_first = add_definition("new", new_hospital, new_gp, new_amr)

# This is eligibility BEFORE the BSI exclusions, matching the fixed-reference
# control pool. Extract only affected patients, rather than the whole TPP cohort.
dataset.control_base_eligible = (
    practice_registrations.where(practice_registrations.start_date <= "2020-06-01")
    .except_where(practice_registrations.end_date <= REFERENCE)
    .exists_for_patient()
    & patients.date_of_birth.is_on_or_before(REFERENCE)
    & (death.is_after(REFERENCE) | death.is_null())
)
dataset.define_population(
    dataset.old_has_hospital_record | dataset.new_has_hospital_record
    | dataset.old_has_gp_record | dataset.new_has_gp_record
)

# Explain which codes contribute to gains/losses, without exporting diagnosis text.
for code in sorted(set(new_hospital) - set(old_hospital)):
    setattr(dataset, f"new_added_{code}", new_first.all_diagnoses.contains(code))
for code in sorted(set(old_hospital) - set(new_hospital)):
    setattr(dataset, f"old_removed_{code}", old_first.all_diagnoses.contains(code))

# Matched controls are not reselected in this first pass. Their exclusion-pool
# changes are quantified separately from changes in hospital case ascertainment.
