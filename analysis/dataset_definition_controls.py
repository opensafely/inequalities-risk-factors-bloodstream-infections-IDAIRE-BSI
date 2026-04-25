######################################################################
# IDAIRE-BSI Study — Control Cohort Dataset Definition
#
# Extracts covariates for potential CONTROLS: patients who are
# registered at TPP but have NO BSI (hospital or primary care)
# during the study period.
#
# This pool is used for 1:6 matching against resistant BSI cases.
# Matching is performed in a separate step (osmatching).
#
# For each control, the "index date" is set to a random date within
# their registration period during the study window. This will be
# replaced by the matched case's index date during matching.
#
# Study period: 2017-01-01 to 2025-12-31
######################################################################

from ehrql import create_dataset, case, when, days, years, minimum_of
from ehrql.tables.tpp import (
    patients,
    practice_registrations,
    clinical_events,
    addresses,
    apcs,
    ons_deaths,
    medications,
)

import datetime

# --- Import codelists ---
from analysis.codelists import (
    sepsis_icd10_codes,
    bsi_snomed_codes,
    ethnicity6_codes,
    ethnicity16_codes,
    migration_codes,
    english_proficiency_codes,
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
    get_smoking_status,
    get_care_home_status,
    get_rural_urban_group,
    has_abx_6w,
    get_abx_prior_year_cat,
    get_abx_classes_6w,
    get_abx_classes_prior_year,
)

# --- Import clinical risk group definitions ---
from analysis.clinical_risk_grps import (
    has_copd, has_alcohol_problems, has_atrial_fibrillation, has_cancer,
    has_dementia, has_diabetes, has_epilepsy,
    has_heart_failure, has_ibs, has_psychosis_bipolar, has_anxiety_depression,
    has_chd, has_stroke_tia, has_connective_tissue_disorder, has_hearing_loss,
    get_multimorbidity_count, get_multimorbidity_band,
    has_hypertension, has_asthma_nhsd,
    has_resp_disease, has_ckd35_primis, has_cld,
    has_severe_mental_illness, has_cns_disease,
    has_immunosuppression_diagnosis, has_chemotherapy,
    has_asplenia, has_severe_obesity, has_learning_disability,
    get_frailty, has_housebound, has_pad, has_vte,
    has_organ_transplant, has_ibd, has_ra, has_parkinsons,
    has_hiv, has_osteoporosis, has_hypothyroidism,
)


# =====================================================================
# STUDY DATES
# =====================================================================
study_start_date = datetime.date(2017, 1, 1)
study_end_date = datetime.date(2025, 12, 31)

# Use midpoint of study as a fixed reference date for covariate extraction.
# During matching, the actual matched index date from the case will be used.
reference_date = datetime.date(2021, 6, 1)

pre_covid_end = datetime.date(2020, 2, 29)
covid_start = datetime.date(2020, 3, 1)
covid_end = datetime.date(2021, 12, 31)
post_covid_start = datetime.date(2022, 1, 1)


# =====================================================================
# CREATE DATASET
# =====================================================================
dataset = create_dataset()
dataset.configure_dummy_data(population_size=5000)


# =====================================================================
# EXCLUDE: patients with ANY BSI during the study period
# =====================================================================

# Hospital BSI (ICD-10)
has_hospital_bsi = (
    apcs.where(apcs.admission_date.is_on_or_between(study_start_date, study_end_date))
    .where(apcs.all_diagnoses.contains_any_of(sepsis_icd10_codes))
    .exists_for_patient()
)

# Primary care BSI (SNOMED)
has_primary_care_bsi = (
    clinical_events.where(
        clinical_events.snomedct_code.is_in(bsi_snomed_codes)
    )
    .where(
        clinical_events.date.is_on_or_between(study_start_date, study_end_date)
    )
    .exists_for_patient()
)

has_any_bsi = has_hospital_bsi | has_primary_care_bsi


# =====================================================================
# POPULATION: registered >=1yr, NO BSI
# =====================================================================
has_1yr_registration = (
    practice_registrations.where(
        practice_registrations.start_date.is_on_or_before(reference_date - years(1))
    )
    .except_where(
        practice_registrations.end_date.is_on_or_before(reference_date)
    )
    .exists_for_patient()
)

# Combined death date (earliest of GP and ONS) for ONS-aware eligibility.
death_date = minimum_of(patients.date_of_death, ons_deaths.date)

dataset.define_population(
    ~has_any_bsi
    & has_1yr_registration
    & patients.date_of_birth.is_on_or_before(reference_date)
    # Alive at reference_date (covariate-extraction date), not just at
    # study start. Without this, controls who died before
    # reference_date but after study_start_date would have all
    # covariates extracted as null/false. NOTE: this is the
    # fixed-reference-date design; if a future round adopts
    # incidence-density / inherited-index extraction, swap this for
    # eligibility at the matched case's index date.
    & (death_date.is_after(reference_date) | death_date.is_null())
)


# =====================================================================
# DEMOGRAPHICS (at reference date)
# =====================================================================
dataset.age = get_age(reference_date)
dataset.age_band = get_age_band(reference_date)
# Static birth-year for matching against cases' birth_year. Time-
# anchor-independent — preferred matching key over `age`, which is
# captured at different dates between cases (index) and controls
# (reference 2021-06-01).
dataset.birth_year = patients.date_of_birth.year
dataset.sex = get_sex()
dataset.imd_quintile = get_imd_quintile(reference_date)
dataset.region = get_region(reference_date)
dataset.ethnicity6 = get_ethnicity_combined_6(ethnicity6_codes, reference_date)
dataset.ethnicity16 = get_ethnicity_combined_16(ethnicity16_codes, reference_date)
dataset.ethnicity_sus = get_ethnicity_sus()


# =====================================================================
# INEQUALITY VARIABLES
# =====================================================================
dataset.has_migration_code = has_migration_code(migration_codes, reference_date)
dataset.has_english_proficiency_code = has_english_proficiency_code(
    english_proficiency_codes, reference_date
)


# =====================================================================
# SMOKING, CARE HOME, RURAL/URBAN
# =====================================================================
dataset.smoking_status = get_smoking_status(
    smoking_clear_codes, smoking_unclear_codes, reference_date
)
dataset.care_home = get_care_home_status(care_home_codes, reference_date)
dataset.rural_urban = get_rural_urban_group(reference_date)


# =====================================================================
# COMORBIDITIES — Bristol Multimorbidity
# =====================================================================
dataset.copd = has_copd(reference_date)
dataset.alcohol_problems = has_alcohol_problems(reference_date)
dataset.atrial_fibrillation = has_atrial_fibrillation(reference_date)
dataset.cancer = has_cancer(reference_date)
dataset.dementia = has_dementia(reference_date)
dataset.diabetes = has_diabetes(reference_date)
dataset.epilepsy = has_epilepsy(reference_date)
dataset.heart_failure = has_heart_failure(reference_date)
dataset.ibs = has_ibs(reference_date)
dataset.psychosis_bipolar = has_psychosis_bipolar(reference_date)
dataset.anxiety_depression = has_anxiety_depression(reference_date)
dataset.chd = has_chd(reference_date)
dataset.stroke_tia = has_stroke_tia(reference_date)
dataset.connective_tissue_disorder = has_connective_tissue_disorder(reference_date)
dataset.hearing_loss = has_hearing_loss(reference_date)
dataset.multimorbidity_count = get_multimorbidity_count(reference_date)
dataset.multimorbidity_band = get_multimorbidity_band(reference_date)


# =====================================================================
# COMORBIDITIES — QOF / NHSD + PRIMIS
# =====================================================================
dataset.hypertension = has_hypertension(reference_date)
dataset.asthma = has_asthma_nhsd(reference_date)
dataset.resp_disease = has_resp_disease(reference_date)
dataset.ckd35 = has_ckd35_primis(reference_date)
dataset.cld = has_cld(reference_date)
dataset.severe_mental_illness = has_severe_mental_illness(reference_date)
dataset.cns_disease = has_cns_disease(reference_date)
dataset.immunosuppression_dx = has_immunosuppression_diagnosis(reference_date)
dataset.chemotherapy = has_chemotherapy(reference_date)
dataset.asplenia = has_asplenia(reference_date)
dataset.severe_obesity = has_severe_obesity(reference_date)
dataset.learning_disability = has_learning_disability(reference_date)

# Additional risk factors
dataset.frailty = get_frailty(reference_date)
dataset.housebound = has_housebound(reference_date)
dataset.pad = has_pad(reference_date)
dataset.vte = has_vte(reference_date)
dataset.organ_transplant = has_organ_transplant(reference_date)
dataset.ibd = has_ibd(reference_date)
dataset.ra = has_ra(reference_date)
dataset.parkinsons = has_parkinsons(reference_date)
dataset.hiv = has_hiv(reference_date)
dataset.osteoporosis = has_osteoporosis(reference_date)
dataset.hypothyroidism = has_hypothyroidism(reference_date)


# =====================================================================
# ANTIBIOTIC PRESCRIBING (4 variables, relative to reference_date)
# =====================================================================
dataset.abx_6w = has_abx_6w(antibiotic_codes, reference_date)
dataset.abx_prior_year_cat = get_abx_prior_year_cat(antibiotic_codes, reference_date)
dataset.abx_classes_6w = get_abx_classes_6w(abx_class_codelists, reference_date)
dataset.abx_classes_prior_year = get_abx_classes_prior_year(
    abx_class_codelists, reference_date
)


# =====================================================================
# MORTALITY (for descriptive comparison, not matching)
# =====================================================================
# `death_date` (earliest of GP and ONS) is defined above for use in
# population eligibility; it is also emitted here for later Cox / K-M
# analyses once each control inherits its matched case's index date.
dataset.date_of_death = patients.date_of_death  # GP source
dataset.ons_date_of_death = ons_deaths.date     # ONS source
dataset.death_date = death_date
