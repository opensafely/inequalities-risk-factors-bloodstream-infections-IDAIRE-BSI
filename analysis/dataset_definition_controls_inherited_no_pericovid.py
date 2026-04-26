######################################################################
# IDAIRE-BSI Study — SENSITIVITY: Controls dataset re-extracted at
# INHERITED index, with peri-inherited-index COVID exclusion.
#
# Mirrors `dataset_definition_controls_inherited.py` exactly EXCEPT:
#   - input file:  matched_matches_no_pericovid.csv.gz (sensitivity matching)
#   - output file: dataset_controls_inherited_no_pericovid.csv.gz
#   - extra eligibility filter: no SGSS or GP COVID record within
#     +/-6 weeks of the inherited index date (analogous to the case-side
#     filter applied in prepare_resistant_cases_no_pericovid.py).
# This re-extraction guarantees that every control in the sensitivity
# matched cohort had no peri-inherited-index COVID, completing the
# "no peri-COVID pool" symmetry across cases and controls.
#
# Second-pass control covariate extraction (SENSITIVITY branch). After
# the no-pericovid matching action emits `matched_matches_no_pericovid.csv.gz`
# (controls-only, with each
# matched control's inherited `index_date` populated from the matched
# case), this script re-extracts every time-varying covariate
# (frailty, comorbidity flags, antibiotic exposure, prior COVID, etc.)
# at each control's inherited index date — instead of the fixed
# 2021-06-01 reference used in `dataset_definition_controls.py`.
#
# This makes Step 1 conditional logistic regression a like-for-like
# comparison between cases and controls, both anchored at the same
# clinical timepoint. Pattern follows OpenSAFELY case-control-studies
# documentation: https://docs.opensafely.org/case-control-studies/
#
# Output: `output/dataset_controls_inherited.csv.gz`
#         (one row per matched control, covariates at inherited date)
######################################################################

import datetime

from ehrql import (
    create_dataset,
    case,
    when,
    days,
    years,
    minimum_of,
    table_from_file,
    claim_permissions,
)
from ehrql.tables.tpp import (
    patients,
    practice_registrations,
    clinical_events,
    apcs,
    ons_deaths,
    medications,
    addresses,
)

# --- Reuse codelist + helper imports from the case dataset ---
from analysis.codelists import (
    sepsis_icd10_codes,
    bsi_snomed_codes,
    care_home_codes,
    abx_class_codelists,
    antibiotic_codes,
    covid_icd10_codes,
    covid_primary_care_codes,
)
from analysis.variable_lib import (
    has_abx_6w,
    get_abx_prior_year_cat,
    get_abx_classes_6w,
    get_abx_classes_prior_year,
    get_covid_positive_sgss_before,
    get_covid_primary_care_before,
    get_covid_hospital_before,
    get_covid_within_6w,
    get_care_home_status,
)
# SGSS COVID-19 tests require a permission claim (same as in
# dataset_definition.py / dataset_definition_combined.py). Billy's
# project has this permission on the real OpenSAFELY backend.
claim_permissions("sgss_covid_all_tests")


from analysis.clinical_risk_grps import (
    has_copd, has_alcohol_problems, has_atrial_fibrillation, has_cancer,
    has_dementia, has_diabetes, has_epilepsy, has_heart_failure, has_ibs,
    has_psychosis_bipolar, has_anxiety_depression, has_chd, has_stroke_tia,
    has_connective_tissue_disorder, has_hearing_loss,
    has_hypertension, has_asthma_nhsd,
    has_resp_disease, has_ckd35_primis, has_cld,
    has_severe_mental_illness, has_cns_disease, has_immunosuppression_diagnosis,
    has_chemotherapy, has_asplenia, has_severe_obesity, has_learning_disability,
    has_housebound, has_pad, has_vte, has_organ_transplant,
    has_ibd, has_ra, has_parkinsons, has_hiv,
    has_osteoporosis, has_hypothyroidism,
    get_frailty,
    get_multimorbidity_count, get_multimorbidity_band,
)


# =====================================================================
# READ MATCHED CONTROLS + INHERITED INDEX DATES
# =====================================================================
# `matched_matches_no_pericovid.csv.gz` is the controls-only output of the
# matching reusable action. Every row already has `set_id`, `case`,
# and the inherited `index_date` column populated.
#
# `table_from_file` is the official ehrQL API for using a previously
# emitted dataset as a per-patient frame; it preserves the patient-id
# join and exposes each column as a PatientSeries usable in further
# queries. (See OpenSAFELY case-control-studies docs.)
matched_controls = table_from_file(
    "output/matched/matched_matches_no_pericovid.csv.gz",
    columns={
        "set_id":                       int,
        "case":                         int,
        "index_date":                   datetime.date,
        # Static / quasi-static covariates carried forward from the
        # original generate_controls extraction at 2021-06-01. IMD,
        # region, smoking and rural/urban are technically time-varying
        # but only weakly so over the study window; address re-
        # extraction at the inherited date is left for a future round.
        "age":                          int,
        "age_band":                     str,
        "sex":                          str,
        "imd_quintile":                 str,
        "region":                       str,
        "ethnicity6":                   str,
        "ethnicity16":                  str,
        "smoking_status":               str,
        "rural_urban":                  str,
        "has_migration_code":           bool,
        "has_english_proficiency_code": bool,
    },
)

inherited_index_date = matched_controls.index_date

dataset = create_dataset()
dataset.configure_dummy_data(population_size=2000)

# -------------------------------------------------------------------
# Eligibility: matched control patient_ids AND registered for at
# least one year at the INHERITED index date. The matching action
# only enforces death exclusion (date_exclusion_variables.death_date:
# before); registration was previously checked at 2021-06-01 in
# `dataset_definition_controls.py`, which is the wrong anchor for
# 2017-2025 inherited dates. Controls who fail this stricter check
# are dropped from the inherited dataset and downstream Step 1.
# -------------------------------------------------------------------
has_1yr_registration_at_inherited = (
    practice_registrations.where(
        practice_registrations.start_date.is_on_or_before(
            inherited_index_date - years(1)
        )
    )
    .except_where(
        practice_registrations.end_date.is_on_or_before(inherited_index_date)
    )
    .exists_for_patient()
)

no_peri_covid_at_inherited = ~get_covid_within_6w(
    covid_primary_care_codes, inherited_index_date
)

dataset.define_population(
    matched_controls.exists_for_patient()
    & has_1yr_registration_at_inherited
    & no_peri_covid_at_inherited
)

dataset.set_id     = matched_controls.set_id
dataset.index_date = inherited_index_date

# --- Static / quasi-static covariates (carried forward) ---
dataset.age                          = matched_controls.age
dataset.age_band                     = matched_controls.age_band
dataset.sex                          = matched_controls.sex
dataset.imd_quintile                 = matched_controls.imd_quintile
dataset.region                       = matched_controls.region
dataset.ethnicity6                   = matched_controls.ethnicity6
dataset.ethnicity16                  = matched_controls.ethnicity16
dataset.smoking_status               = matched_controls.smoking_status
dataset.rural_urban                  = matched_controls.rural_urban
dataset.has_migration_code           = matched_controls.has_migration_code
dataset.has_english_proficiency_code = matched_controls.has_english_proficiency_code


# =====================================================================
# TIME-VARYING COVARIATES (anchored on inherited_index_date)
# =====================================================================
# Mirrors `dataset_definition.py` so column names and types line up
# exactly when joined in step1_conditional_logistic.R.

# --- Antibiotic exposure ---
dataset.abx_6w                 = has_abx_6w(antibiotic_codes, inherited_index_date)
dataset.abx_prior_year_cat     = get_abx_prior_year_cat(antibiotic_codes,
                                                        inherited_index_date)
dataset.abx_classes_6w         = get_abx_classes_6w(abx_class_codelists,
                                                    inherited_index_date)
dataset.abx_classes_prior_year = get_abx_classes_prior_year(abx_class_codelists,
                                                            inherited_index_date)

# --- Bristol multimorbidity (15) + PRIMIS CKD3-5 substitute ---
dataset.copd                       = has_copd(inherited_index_date)
dataset.alcohol_problems           = has_alcohol_problems(inherited_index_date)
dataset.atrial_fibrillation        = has_atrial_fibrillation(inherited_index_date)
dataset.cancer                     = has_cancer(inherited_index_date)
dataset.dementia                   = has_dementia(inherited_index_date)
dataset.diabetes                   = has_diabetes(inherited_index_date)
dataset.epilepsy                   = has_epilepsy(inherited_index_date)
dataset.heart_failure              = has_heart_failure(inherited_index_date)
dataset.ibs                        = has_ibs(inherited_index_date)
dataset.psychosis_bipolar          = has_psychosis_bipolar(inherited_index_date)
dataset.anxiety_depression         = has_anxiety_depression(inherited_index_date)
dataset.chd                        = has_chd(inherited_index_date)
dataset.stroke_tia                 = has_stroke_tia(inherited_index_date)
dataset.connective_tissue_disorder = has_connective_tissue_disorder(inherited_index_date)
dataset.hearing_loss               = has_hearing_loss(inherited_index_date)

# --- QOF / NHSD ---
dataset.hypertension = has_hypertension(inherited_index_date)
dataset.asthma       = has_asthma_nhsd(inherited_index_date)

# --- PRIMIS clinical risk groups ---
dataset.resp_disease           = has_resp_disease(inherited_index_date)
dataset.ckd35                  = has_ckd35_primis(inherited_index_date)
dataset.cld                    = has_cld(inherited_index_date)
dataset.severe_mental_illness  = has_severe_mental_illness(inherited_index_date)
dataset.cns_disease            = has_cns_disease(inherited_index_date)
dataset.immunosuppression_dx   = has_immunosuppression_diagnosis(inherited_index_date)
dataset.chemotherapy           = has_chemotherapy(inherited_index_date)
dataset.asplenia               = has_asplenia(inherited_index_date)
dataset.severe_obesity         = has_severe_obesity(inherited_index_date)
dataset.learning_disability    = has_learning_disability(inherited_index_date)

# --- Additional CPRD-derived risk factors ---
dataset.frailty           = get_frailty(inherited_index_date)
dataset.housebound        = has_housebound(inherited_index_date)
dataset.pad               = has_pad(inherited_index_date)
dataset.vte               = has_vte(inherited_index_date)
dataset.organ_transplant  = has_organ_transplant(inherited_index_date)
dataset.ibd               = has_ibd(inherited_index_date)
dataset.ra                = has_ra(inherited_index_date)
dataset.parkinsons        = has_parkinsons(inherited_index_date)
dataset.hiv               = has_hiv(inherited_index_date)
dataset.osteoporosis      = has_osteoporosis(inherited_index_date)
dataset.hypothyroidism    = has_hypothyroidism(inherited_index_date)

dataset.multimorbidity_count = get_multimorbidity_count(inherited_index_date)
dataset.multimorbidity_band  = get_multimorbidity_band(inherited_index_date)

# --- Care home ---
dataset.care_home = get_care_home_status(care_home_codes, inherited_index_date)

# --- COVID-19 history (mirror dataset_definition.py:380-411) ---
covid_sgss_before        = get_covid_positive_sgss_before(inherited_index_date)
covid_primary_care_before = get_covid_primary_care_before(
    covid_primary_care_codes, inherited_index_date
)
covid_hospital_before    = get_covid_hospital_before(
    covid_icd10_codes, inherited_index_date
)

dataset.covid_sgss_before_bsi         = covid_sgss_before
dataset.covid_primary_care_before_bsi = covid_primary_care_before
dataset.covid_hospital_before_bsi     = covid_hospital_before
dataset.covid_any_before_bsi = (
    covid_sgss_before | covid_primary_care_before | covid_hospital_before
)
dataset.covid_6w = get_covid_within_6w(covid_primary_care_codes, inherited_index_date)
