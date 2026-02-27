######################################################################
# IDAIRE-BSI Study — Dataset Definition
#
# Identifying and Addressing Inequalities and Risk factors for
# Resistant Bloodstream Infections in England
#
# Case identification: Hospital spells with BOTH a sepsis/BSI ICD-10
# code AND an antimicrobial resistance ICD-10 code (U82/U83) in
# all_diagnoses.
#
# Study period: 2017-01-01 to 2025-06-30
######################################################################

from ehrql import create_dataset, case, when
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
    ethnicity_codes,
    migration_codes,
    migration_codes_yamina,
    english_proficiency_codes,
)

# --- Import variable helpers ---
from analysis.variable_lib import (
    get_age,
    get_age_band,
    get_sex,
    get_imd_quintile,
    get_region,
    get_ethnicity_6_groups,
    get_ethnicity_sus,
    has_migration_code,
    has_english_proficiency_code,
    get_covid_positive_before,
    get_first_covid_positive_date,
)

# --- Import clinical risk group definitions ---
from analysis.clinical_risk_grps import (
    # Bristol multimorbidity
    has_copd,
    has_alcohol_problems,
    has_atrial_fibrillation,
    has_cancer,
    has_ckd,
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
    has_chd_primis,
    has_ckd35_primis,
    has_cld,
    has_diabetes_primis,
    has_severe_mental_illness,
    has_cns_disease,
    has_immunosuppression_diagnosis,
    has_immunosuppression_medication,
    has_chemotherapy,
    has_asplenia,
    has_severe_obesity,
    has_learning_disability,
)


# =====================================================================
# STUDY DATES
# =====================================================================
study_start_date = datetime.date(2017, 1, 1)
study_end_date = datetime.date(2025, 6, 30)

pre_covid_end = datetime.date(2020, 2, 29)
covid_start = datetime.date(2020, 3, 1)
covid_end = datetime.date(2021, 12, 31)
post_covid_start = datetime.date(2022, 1, 1)


# =====================================================================
# CREATE DATASET
# =====================================================================
dataset = create_dataset()
dataset.configure_dummy_data(population_size=1000)


# =====================================================================
# CASE IDENTIFICATION: Resistant BSI in hospital
# =====================================================================
# A hospital spell has resistant BSI if all_diagnoses contains BOTH
# a sepsis/BSI code AND an antimicrobial resistance code (U82/U83).

hospital_resistant_bsi = (
    apcs.where(apcs.admission_date.is_on_or_between(study_start_date, study_end_date))
    .where(apcs.all_diagnoses.contains_any_of(sepsis_icd10_codes))
    .where(apcs.all_diagnoses.contains_any_of(amr_icd10_codes))
)

has_hospital_resistant_bsi = hospital_resistant_bsi.exists_for_patient()

first_resistant_bsi = (
    hospital_resistant_bsi
    .sort_by(apcs.admission_date)
    .first_for_patient()
)

# Index date = admission date of first resistant BSI spell
index_date = first_resistant_bsi.admission_date


# =====================================================================
# POPULATION
# =====================================================================
registered = practice_registrations.for_patient_on(study_start_date).exists_for_patient()

dataset.define_population(
    has_hospital_resistant_bsi
    & registered
    & patients.date_of_birth.is_on_or_before(study_end_date)
    & (patients.date_of_death.is_after(study_start_date) | patients.date_of_death.is_null())
)


# =====================================================================
# OUTCOME / CASE VARIABLES
# =====================================================================
dataset.index_date = index_date
dataset.resistant_bsi_admission_date = first_resistant_bsi.admission_date
dataset.resistant_bsi_discharge_date = first_resistant_bsi.discharge_date
dataset.resistant_bsi_primary_diagnosis = first_resistant_bsi.primary_diagnosis
dataset.resistant_bsi_discharge_destination = first_resistant_bsi.discharge_destination


# =====================================================================
# DEMOGRAPHICS
# =====================================================================
dataset.age = get_age(index_date)
dataset.age_band = get_age_band(index_date)
dataset.sex = get_sex()
dataset.imd_quintile = get_imd_quintile(index_date)
dataset.region = get_region(index_date)
dataset.ethnicity = get_ethnicity_6_groups(ethnicity_codes)
dataset.ethnicity_sus = get_ethnicity_sus()


# =====================================================================
# INEQUALITY VARIABLES
# =====================================================================
dataset.has_migration_code = has_migration_code(migration_codes, index_date)
dataset.has_migration_code_yamina = has_migration_code(migration_codes_yamina, index_date)
dataset.has_english_proficiency_code = has_english_proficiency_code(
    english_proficiency_codes, index_date
)


# =====================================================================
# COMORBIDITIES — Bristol Multimorbidity
# =====================================================================
dataset.copd = has_copd(index_date)
dataset.alcohol_problems = has_alcohol_problems(index_date)
dataset.atrial_fibrillation = has_atrial_fibrillation(index_date)
dataset.cancer = has_cancer(index_date)
dataset.ckd = has_ckd(index_date)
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
dataset.chd_primis = has_chd_primis(index_date)
dataset.ckd35 = has_ckd35_primis(index_date)
dataset.cld = has_cld(index_date)
dataset.diabetes_primis = has_diabetes_primis(index_date)
dataset.severe_mental_illness = has_severe_mental_illness(index_date)
dataset.cns_disease = has_cns_disease(index_date)
dataset.immunosuppression_dx = has_immunosuppression_diagnosis(index_date)
dataset.immunosuppression_rx = has_immunosuppression_medication(index_date)
dataset.chemotherapy = has_chemotherapy(index_date)
dataset.asplenia = has_asplenia(index_date)
dataset.severe_obesity = has_severe_obesity(index_date)
dataset.learning_disability = has_learning_disability(index_date)


# =====================================================================
# COVID-19 STATUS
# =====================================================================
dataset.covid_positive_before_bsi = get_covid_positive_before(index_date)
dataset.first_covid_positive_date = get_first_covid_positive_date()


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
# MORTALITY
# =====================================================================
dataset.date_of_death = patients.date_of_death
dataset.ons_underlying_cause_of_death = ons_deaths.underlying_cause_of_death

dataset.death_within_30_days = patients.date_of_death.is_on_or_between(
    index_date,
    index_date + datetime.timedelta(days=30),
)
