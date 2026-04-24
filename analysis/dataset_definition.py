######################################################################
# IDAIRE-BSI Study — Dataset Definition
#
# Identifying and Addressing Inequalities and Risk factors for
# Resistant Bloodstream Infections in England
#
# Population: All patients with a sepsis/BSI ICD-10 code in APCS
# during the study period.
#
# has_amr flag: TRUE if the first sepsis episode also contains an
# antimicrobial resistance ICD-10 code (U82/U83) in all_diagnoses.
#
# Index date: admission date of the first sepsis episode.
#
# Study period: 2017-01-01 to 2025-12-31
######################################################################

from ehrql import create_dataset, case, when, days, years, minimum_of, claim_permissions
from ehrql.tables.tpp import (
    patients,
    practice_registrations,
    apcs,
    ons_deaths,
)

import datetime

# --- Import codelists ---
from analysis.codelists import (
    sepsis_icd10_codes,
    amr_icd10_codes,
    ethnicity6_codes,
    ethnicity16_codes,
    migration_codes,
    english_proficiency_codes,
    covid_icd10_codes,
    covid_primary_care_codes,
    smoking_clear_codes,
    smoking_unclear_codes,
    care_home_codes,
    antibiotic_codes,
    abx_class_codelists,
)

# --- Import variable helpers ---
from analysis.variable_lib import (
    get_age,
    get_age_band,
    get_sex,
    get_imd_quintile,
    get_region,
    get_ethnicity_combined_6,
    get_ethnicity_combined_16,
    get_ethnicity_sus,
    has_migration_code,
    has_english_proficiency_code,
    # Smoking, care home, rural/urban
    get_smoking_status,
    get_care_home_status,
    get_rural_urban_group,
    # COVID-19 — multi-source
    get_covid_positive_sgss_before,
    get_first_covid_positive_sgss_date,
    get_covid_primary_care_before,
    get_first_covid_primary_care_date,
    get_covid_hospital_before,
    get_first_covid_hospital_date,
    # COVID-19 — 6-week window
    get_covid_within_6w,
    # Antibiotic prescribing (4 variables)
    has_abx_6w,
    get_abx_prior_year_cat,
    get_abx_classes_6w,
    get_abx_classes_prior_year,
)

# --- Import clinical risk group definitions ---
from analysis.clinical_risk_grps import (
    # Bristol multimorbidity
    has_copd,
    has_alcohol_problems,
    has_atrial_fibrillation,
    has_cancer,
    has_dementia,
    has_diabetes,
    has_epilepsy,
    has_heart_failure,
    has_ibs,
    has_psychosis_bipolar,
    has_anxiety_depression,
    has_chd,
    has_stroke_tia,
    has_connective_tissue_disorder,
    has_hearing_loss,
    get_multimorbidity_count,
    get_multimorbidity_band,
    # QOF
    has_hypertension,
    has_asthma_nhsd,
    # PRIMIS clinical risk groups
    has_resp_disease,
    has_ckd35_primis,
    has_cld,
    has_severe_mental_illness,
    has_cns_disease,
    has_immunosuppression_diagnosis,
    has_chemotherapy,
    has_asplenia,
    has_severe_obesity,
    has_learning_disability,
    # Additional risk factors (CPRD paper)
    get_frailty,
    has_housebound,
    has_pad,
    has_vte,
    has_organ_transplant,
    has_ibd,
    has_ra,
    has_parkinsons,
    has_hiv,
    has_osteoporosis,
    has_hypothyroidism,
)


# =====================================================================
# STUDY DATES
# =====================================================================
study_start_date = datetime.date(2017, 1, 1)
study_end_date = datetime.date(2025, 12, 31)

pre_covid_end = datetime.date(2020, 2, 29)
covid_start = datetime.date(2020, 3, 1)
covid_end = datetime.date(2021, 12, 31)
post_covid_start = datetime.date(2022, 1, 1)


# =====================================================================
# CREATE DATASET
# =====================================================================
claim_permissions("sgss_covid_all_tests")

dataset = create_dataset()
dataset.configure_dummy_data(population_size=1000)


# =====================================================================
# CASE IDENTIFICATION: Sepsis in hospital
# =====================================================================
# All hospital episodes with a sepsis/BSI ICD-10 code in all_diagnoses.
# A subset of these also carry an AMR code (U82/U83) = resistant BSI.

hospital_sepsis = (
    apcs.where(apcs.admission_date.is_on_or_between(study_start_date, study_end_date))
    .where(apcs.all_diagnoses.contains_any_of(sepsis_icd10_codes))
)

has_hospital_sepsis = hospital_sepsis.exists_for_patient()

# First sepsis episode per patient
first_sepsis = (
    hospital_sepsis
    .sort_by(apcs.admission_date)
    .first_for_patient()
)

# Index date = admission date of first sepsis episode
index_date = first_sepsis.admission_date

# AMR flag: does the first sepsis episode also contain a resistance code?
has_amr = first_sepsis.all_diagnoses.contains_any_of(amr_icd10_codes)


# =====================================================================
# POPULATION
# =====================================================================
# Require registration at a TPP practice for at least 1 year before
# the index date (first BSI admission), ensuring sufficient primary
# care data for covariate ascertainment. A registration that started
# >= 1 year ago and has not ended implies active registration at
# index_date, so no separate at-index check is needed.
has_1yr_registration = (
    practice_registrations.where(
        practice_registrations.start_date.is_on_or_before(index_date - years(1))
    )
    .except_where(
        practice_registrations.end_date.is_on_or_before(index_date)
    )
    .exists_for_patient()
)

# Combined death date (earliest of GP and ONS). Defined here so the
# population filter below uses ONS-aware eligibility rather than
# GP-only. `minimum_of` disregards nulls unless all inputs are null.
death_date = minimum_of(patients.date_of_death, ons_deaths.date)

dataset.define_population(
    has_hospital_sepsis
    & has_1yr_registration
    & patients.date_of_birth.is_on_or_before(study_end_date)
    & (death_date.is_after(study_start_date) | death_date.is_null())
)


# =====================================================================
# OUTCOME / CASE VARIABLES
# =====================================================================
dataset.index_date = index_date
dataset.has_amr = has_amr
dataset.sepsis_primary_diagnosis = first_sepsis.primary_diagnosis
dataset.sepsis_admission_date = first_sepsis.admission_date
dataset.sepsis_discharge_date = first_sepsis.discharge_date
dataset.sepsis_discharge_destination = first_sepsis.discharge_destination

# -------------------------------------------------------------------
# AMR U82 / U83 subcode flags (on the index spell's all_diagnoses).
# Each flag is True if that specific resistance code appears in the
# index BSI episode, regardless of whether other AMR codes also fire.
# Round 3 `table_amr_subcodes.csv` is built by summing these flags
# within the resistant subset (has_amr == True).
# -------------------------------------------------------------------
dataset.amr_u820_penicillin = first_sepsis.all_diagnoses.contains("U820")
dataset.amr_u821_methicillin = first_sepsis.all_diagnoses.contains("U821")
dataset.amr_u822_esbl = first_sepsis.all_diagnoses.contains("U822")
dataset.amr_u828_other_betalactam = first_sepsis.all_diagnoses.contains("U828")
dataset.amr_u829_betalactam_unspec = first_sepsis.all_diagnoses.contains("U829")
dataset.amr_u830_vancomycin = first_sepsis.all_diagnoses.contains("U830")
dataset.amr_u831_vanco_related = first_sepsis.all_diagnoses.contains("U831")
dataset.amr_u832_quinolones = first_sepsis.all_diagnoses.contains("U832")
dataset.amr_u837_multiple = first_sepsis.all_diagnoses.contains("U837")
dataset.amr_u838_other_single = first_sepsis.all_diagnoses.contains("U838")
dataset.amr_u839_unspec = first_sepsis.all_diagnoses.contains("U839")


# -------------------------------------------------------------------
# Community- vs hospital-acquired BSI — PROXY classification only.
# TPP APCS is spell-level; per-day diagnosis dates are not exposed,
# so the strict "BSI diagnosis <=2 days from admission" definition
# cannot be implemented. This proxy uses primary-vs-secondary
# diagnosis position and admission method as a substitute:
#   - community: BSI is the primary diagnosis of the index spell
#   - hospital:  elective admission with BSI only in secondary dx
#   - unknown:   emergency admission with BSI only in secondary dx
#                (could be either CA delayed coding or HA)
# Use as a sensitivity / exploratory stratum, NOT as a primary CA/HA
# split in the manuscript.
# Admission-method NHS data dictionary codes:
#   11/12/13 = elective; 21-25/28/2A/2B/2D = emergency.
# -------------------------------------------------------------------
sepsis_in_primary_diagnosis = first_sepsis.primary_diagnosis.is_in(
    sepsis_icd10_codes
)
sepsis_in_any_diagnosis = first_sepsis.all_diagnoses.contains_any_of(
    sepsis_icd10_codes
)

is_elective_admission = first_sepsis.admission_method.is_in(
    ["11", "12", "13"]
)
is_emergency_admission = first_sepsis.admission_method.is_in(
    ["21", "22", "23", "24", "25", "28", "2A", "2B", "2D"]
)

dataset.bsi_acquisition_proxy = case(
    when(sepsis_in_primary_diagnosis).then("community"),
    when(is_elective_admission
         & sepsis_in_any_diagnosis
         & ~sepsis_in_primary_diagnosis).then("hospital"),
    when(is_emergency_admission
         & sepsis_in_any_diagnosis
         & ~sepsis_in_primary_diagnosis).then("unknown"),
    otherwise="unknown",
)

dataset.bsi_acquisition_basis = case(
    when(sepsis_in_primary_diagnosis).then("primary_diagnosis"),
    when(is_elective_admission
         & sepsis_in_any_diagnosis
         & ~sepsis_in_primary_diagnosis).then("elective_secondary_diagnosis"),
    when(is_emergency_admission
         & sepsis_in_any_diagnosis
         & ~sepsis_in_primary_diagnosis).then("emergency_secondary_diagnosis"),
    otherwise="unknown",
)

dataset.sepsis_admission_method = first_sepsis.admission_method


# =====================================================================
# DEMOGRAPHICS
# =====================================================================
dataset.age = get_age(index_date)
dataset.age_band = get_age_band(index_date)
dataset.sex = get_sex()
dataset.imd_quintile = get_imd_quintile(index_date)
dataset.region = get_region(index_date)
dataset.ethnicity6 = get_ethnicity_combined_6(ethnicity6_codes, index_date)
dataset.ethnicity16 = get_ethnicity_combined_16(ethnicity16_codes, index_date)
dataset.ethnicity_sus = get_ethnicity_sus()


# =====================================================================
# INEQUALITY VARIABLES
# =====================================================================
dataset.has_migration_code = has_migration_code(migration_codes, index_date)
dataset.has_english_proficiency_code = has_english_proficiency_code(
    english_proficiency_codes, index_date
)


# =====================================================================
# SMOKING, CARE HOME, RURAL/URBAN
# =====================================================================
dataset.smoking_status = get_smoking_status(
    smoking_clear_codes, smoking_unclear_codes, index_date
)
dataset.care_home = get_care_home_status(care_home_codes, index_date)
dataset.rural_urban = get_rural_urban_group(index_date)


# =====================================================================
# COMORBIDITIES — Bristol Multimorbidity
# =====================================================================
dataset.copd = has_copd(index_date)
dataset.alcohol_problems = has_alcohol_problems(index_date)
dataset.atrial_fibrillation = has_atrial_fibrillation(index_date)
dataset.cancer = has_cancer(index_date)
dataset.dementia = has_dementia(index_date)
dataset.diabetes = has_diabetes(index_date)
dataset.epilepsy = has_epilepsy(index_date)
dataset.heart_failure = has_heart_failure(index_date)
dataset.ibs = has_ibs(index_date)
dataset.psychosis_bipolar = has_psychosis_bipolar(index_date)
dataset.anxiety_depression = has_anxiety_depression(index_date)
dataset.chd = has_chd(index_date)
dataset.stroke_tia = has_stroke_tia(index_date)
dataset.connective_tissue_disorder = has_connective_tissue_disorder(index_date)
dataset.hearing_loss = has_hearing_loss(index_date)
dataset.multimorbidity_count = get_multimorbidity_count(index_date)
dataset.multimorbidity_band = get_multimorbidity_band(index_date)


# =====================================================================
# COMORBIDITIES — QOF / NHSD
# =====================================================================
dataset.hypertension = has_hypertension(index_date)
dataset.asthma = has_asthma_nhsd(index_date)


# =====================================================================
# COMORBIDITIES — PRIMIS Clinical Risk Groups
# =====================================================================
dataset.resp_disease = has_resp_disease(index_date)
dataset.ckd35 = has_ckd35_primis(index_date)
dataset.cld = has_cld(index_date)
dataset.severe_mental_illness = has_severe_mental_illness(index_date)
dataset.cns_disease = has_cns_disease(index_date)
dataset.immunosuppression_dx = has_immunosuppression_diagnosis(index_date)
dataset.chemotherapy = has_chemotherapy(index_date)
dataset.asplenia = has_asplenia(index_date)
dataset.severe_obesity = has_severe_obesity(index_date)
dataset.learning_disability = has_learning_disability(index_date)


# =====================================================================
# ADDITIONAL RISK FACTORS (from CPRD paper)
# =====================================================================
dataset.frailty = get_frailty(index_date)
dataset.housebound = has_housebound(index_date)
dataset.pad = has_pad(index_date)
dataset.vte = has_vte(index_date)
dataset.organ_transplant = has_organ_transplant(index_date)
dataset.ibd = has_ibd(index_date)
dataset.ra = has_ra(index_date)
dataset.parkinsons = has_parkinsons(index_date)
dataset.hiv = has_hiv(index_date)
dataset.osteoporosis = has_osteoporosis(index_date)
dataset.hypothyroidism = has_hypothyroidism(index_date)


# =====================================================================
# COVID-19 STATUS — multi-source (SGSS + primary care + hospital)
# =====================================================================

# SGSS positive test
dataset.covid_sgss_before_bsi = get_covid_positive_sgss_before(index_date)
dataset.first_covid_sgss_date = get_first_covid_positive_sgss_date()

# Primary care COVID (CTV3 codes)
dataset.covid_primary_care_before_bsi = get_covid_primary_care_before(
    covid_primary_care_codes, index_date
)
dataset.first_covid_primary_care_date = get_first_covid_primary_care_date(
    covid_primary_care_codes
)

# Hospital COVID (ICD-10 codes in APCS)
dataset.covid_hospital_before_bsi = get_covid_hospital_before(
    covid_icd10_codes, index_date
)
dataset.first_covid_hospital_date = get_first_covid_hospital_date(covid_icd10_codes)

# Combined: any COVID before BSI (any source)
dataset.covid_any_before_bsi = (
    dataset.covid_sgss_before_bsi
    | dataset.covid_primary_care_before_bsi
    | dataset.covid_hospital_before_bsi
)

# COVID within +/- 6 weeks of index date (SGSS or primary care)
dataset.covid_6w = get_covid_within_6w(covid_primary_care_codes, index_date)


# =====================================================================
# ANTIBIOTIC PRESCRIBING (4 variables)
# Recent window:     [index - 6 weeks, index - 1 day]
# Prior year window: [index - 6w - 1yr, index - 6w - 1 day]
# =====================================================================

# 1. Frequency: any antibiotic in past 6 weeks (yes/no)
dataset.abx_6w = has_abx_6w(antibiotic_codes, index_date)

# 2. Frequency: count in prior year, categorised (0/1/2-3/4+)
dataset.abx_prior_year_cat = get_abx_prior_year_cat(antibiotic_codes, index_date)

# 3. Types: distinct antibiotic classes in past 6 weeks
dataset.abx_classes_6w = get_abx_classes_6w(abx_class_codelists, index_date)

# 4. Types: distinct antibiotic classes in prior year
dataset.abx_classes_prior_year = get_abx_classes_prior_year(
    abx_class_codelists, index_date
)


# =====================================================================
# TIME PERIOD
# =====================================================================
dataset.period = case(
    when(index_date.is_on_or_before(pre_covid_end)).then("pre_covid"),
    when(index_date.is_on_or_between(covid_start, covid_end)).then("during_covid"),
    when(index_date.is_on_or_after(post_covid_start)).then("post_covid"),
    otherwise="unknown",
)
dataset.index_year = index_date.year
dataset.index_month = index_date.month


# =====================================================================
# MORTALITY — All-cause
# =====================================================================
# `death_date` (earliest of GP and ONS) is defined above, just before
# `dataset.define_population`, so that the population filter uses the
# same ONS-aware date as the mortality flags. `minimum_of` ignores
# nulls unless all inputs are null.
dataset.date_of_death = patients.date_of_death  # GP source, retained for audit
dataset.ons_date_of_death = ons_deaths.date     # ONS source, retained for audit
dataset.death_date = death_date                 # earliest available (used for flags)

dataset.death_within_30_days = death_date.is_on_or_between(
    index_date,
    index_date + days(30),
)
dataset.death_within_90_days = death_date.is_on_or_between(
    index_date,
    index_date + days(90),
)
dataset.death_within_365_days = death_date.is_on_or_between(
    index_date,
    index_date + days(365),
)
