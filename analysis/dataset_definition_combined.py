######################################################################
# IDAIRE-BSI Study — Combined Dataset Definition
#
# Population: Patients with BSI identified from EITHER:
#   (a) Hospital ICD-10 codes (APCS) — same as main study, OR
#   (b) Primary care SNOMED codes (clinical_events)
#
# Index date: the EARLIEST BSI event from either source.
#
# AMR flag: TRUE if the index event carries an AMR code
#   (ICD-10 U82/U83 for hospital, or SNOMED AMR for primary care).
#
# bsi_source: "hospital_only", "primary_care_only", or "both"
#
# Study period: 2017-01-01 to 2025-12-31
######################################################################

from ehrql import create_dataset, case, when, days, years, minimum_of, claim_permissions
from ehrql.tables.tpp import (
    patients,
    practice_registrations,
    clinical_events,
    apcs,
    ons_deaths,
)

import datetime

# --- Import codelists ---
from analysis.codelists import (
    sepsis_icd10_codes,
    amr_icd10_codes,
    bsi_snomed_codes,
    amr_snomed_codes,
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
    get_smoking_status,
    get_care_home_status,
    get_rural_urban_group,
    get_covid_positive_sgss_before,
    get_first_covid_positive_sgss_date,
    get_covid_primary_care_before,
    get_first_covid_primary_care_date,
    get_covid_hospital_before,
    get_first_covid_hospital_date,
    get_covid_within_6w,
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
# CASE IDENTIFICATION — SOURCE A: Hospital ICD-10 (APCS)
# =====================================================================
hospital_bsi = (
    apcs.where(apcs.admission_date.is_on_or_between(study_start_date, study_end_date))
    .where(apcs.all_diagnoses.contains_any_of(sepsis_icd10_codes))
)

has_hospital_bsi = hospital_bsi.exists_for_patient()

first_hospital_bsi = (
    hospital_bsi
    .sort_by(apcs.admission_date)
    .first_for_patient()
)

first_hospital_bsi_date = first_hospital_bsi.admission_date

# AMR in the first hospital BSI episode
hospital_amr = first_hospital_bsi.all_diagnoses.contains_any_of(amr_icd10_codes)


# =====================================================================
# CASE IDENTIFICATION — SOURCE B: Primary care SNOMED (clinical_events)
# =====================================================================
primary_care_bsi = (
    clinical_events.where(
        clinical_events.snomedct_code.is_in(bsi_snomed_codes)
    )
    .where(
        clinical_events.date.is_on_or_between(study_start_date, study_end_date)
    )
)

has_primary_care_bsi = primary_care_bsi.exists_for_patient()

first_primary_care_bsi = (
    primary_care_bsi
    .sort_by(clinical_events.date)
    .first_for_patient()
)

first_primary_care_bsi_date = first_primary_care_bsi.date

# AMR in primary care: AMR SNOMED code within 14 days of the first
# primary care BSI event (covers blood culture turnaround ~3-5 days
# + GP coding delay ~1-14 days; sensitivity analysis at 7d/30d).
primary_care_amr = (
    clinical_events.where(
        clinical_events.snomedct_code.is_in(amr_snomed_codes)
    )
    .where(
        clinical_events.date.is_on_or_between(
            first_primary_care_bsi_date - days(14),
            first_primary_care_bsi_date + days(14),
        )
    )
    .exists_for_patient()
)


# =====================================================================
# COMBINED INDEX DATE: earliest of hospital or primary care BSI
# =====================================================================
index_date = minimum_of(first_hospital_bsi_date, first_primary_care_bsi_date)

# -------------------------------------------------------------------
# Lifetime BSI-source label (any hospital / any primary-care event in
# the study period, irrespective of timing). Retained for backward
# compatibility and lifetime sensitivity analyses.
# -------------------------------------------------------------------
bsi_source = case(
    when(has_hospital_bsi & has_primary_care_bsi).then("both"),
    when(has_hospital_bsi).then("hospital_only"),
    when(has_primary_care_bsi).then("primary_care_only"),
    otherwise="unknown",
)

# -------------------------------------------------------------------
# Index-event source: which source fired FIRST (i.e. drove the index
# date). If only one source has a BSI, that is the index source.
# Tie-breaking: same-day hospital and primary-care BSI events are
# assigned to "hospital" (deliberate — hospital ICD-10 coding is the
# more validated AMR source; U82/U83 are only defined in the hospital
# stream). A `both_same_day` label could be added if the team wants
# to audit that subset, but in practice it is expected to be small.
# -------------------------------------------------------------------
index_source = case(
    when(has_hospital_bsi & ~has_primary_care_bsi).then("hospital"),
    when(~has_hospital_bsi & has_primary_care_bsi).then("primary_care"),
    when(first_hospital_bsi_date.is_on_or_before(first_primary_care_bsi_date))
        .then("hospital"),
    when(first_primary_care_bsi_date.is_before(first_hospital_bsi_date))
        .then("primary_care"),
    otherwise="unknown",
)

# -------------------------------------------------------------------
# Same-event AMR ascertainment. AMR is counted only if it co-occurs
# with the index event within +/- 14 days (matching the primary-care
# AMR window already used). This prevents OR-ing an AMR signal from a
# later hospital spell onto a much earlier primary-care-only index.
# -------------------------------------------------------------------
hospital_amr_any_14d = (
    apcs.where(
        apcs.admission_date.is_on_or_between(
            index_date - days(14), index_date + days(14),
        )
    )
    # Require BSI AND AMR in the SAME nearby spell. Without the BSI
    # co-occurrence filter this would fire for any unrelated spell
    # that happened to carry a U82/U83 code in the +/-14d window.
    .where(apcs.all_diagnoses.contains_any_of(sepsis_icd10_codes))
    .where(apcs.all_diagnoses.contains_any_of(amr_icd10_codes))
    .exists_for_patient()
)

primary_care_amr_any_14d = (
    clinical_events.where(
        clinical_events.snomedct_code.is_in(amr_snomed_codes)
    )
    .where(
        clinical_events.date.is_on_or_between(
            index_date - days(14), index_date + days(14),
        )
    )
    .exists_for_patient()
)

has_amr_same_event = hospital_amr_any_14d | primary_care_amr_any_14d

amr_source = case(
    when(hospital_amr_any_14d & primary_care_amr_any_14d).then("both"),
    when(hospital_amr_any_14d).then("hospital"),
    when(primary_care_amr_any_14d).then("primary_care"),
    otherwise="none",
)

# -------------------------------------------------------------------
# Legacy AMR flag (hospital first-spell OR primary-care first-event
# +/- 14d). Retained to allow side-by-side comparison with the new
# same-event flag in Round 3. Primary manuscript analyses should use
# `has_amr_same_event`.
# -------------------------------------------------------------------
has_amr = hospital_amr | primary_care_amr


# =====================================================================
# POPULATION
# =====================================================================
has_any_bsi = has_hospital_bsi | has_primary_care_bsi

has_1yr_registration = (
    practice_registrations.where(
        practice_registrations.start_date.is_on_or_before(index_date - years(1))
    )
    .except_where(
        practice_registrations.end_date.is_on_or_before(index_date)
    )
    .exists_for_patient()
)

# Combined death date (earliest of GP and ONS) for ONS-aware eligibility.
death_date = minimum_of(patients.date_of_death, ons_deaths.date)

dataset.define_population(
    has_any_bsi
    & has_1yr_registration
    & patients.date_of_birth.is_on_or_before(study_end_date)
    & (death_date.is_after(study_start_date) | death_date.is_null())
)


# =====================================================================
# OUTCOME / CASE VARIABLES
# =====================================================================
dataset.index_date = index_date
dataset.has_amr = has_amr                         # legacy (for comparison)
dataset.has_amr_same_event = has_amr_same_event   # preferred for Round 3+
dataset.bsi_source = bsi_source                   # lifetime label
dataset.index_source = index_source               # which source fired at index
dataset.amr_source = amr_source                   # where the AMR code came from
dataset.hospital_bsi_date = first_hospital_bsi_date
dataset.primary_care_bsi_date = first_primary_care_bsi_date
dataset.sepsis_primary_diagnosis = first_hospital_bsi.primary_diagnosis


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
# COMORBIDITIES — QOF / NHSD + PRIMIS
# =====================================================================
dataset.hypertension = has_hypertension(index_date)
dataset.asthma = has_asthma_nhsd(index_date)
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

# Additional risk factors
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
# COVID-19 STATUS
# =====================================================================
dataset.covid_sgss_before_bsi = get_covid_positive_sgss_before(index_date)
dataset.first_covid_sgss_date = get_first_covid_positive_sgss_date()
dataset.covid_primary_care_before_bsi = get_covid_primary_care_before(
    covid_primary_care_codes, index_date
)
dataset.first_covid_primary_care_date = get_first_covid_primary_care_date(
    covid_primary_care_codes
)
dataset.covid_hospital_before_bsi = get_covid_hospital_before(
    covid_icd10_codes, index_date
)
dataset.first_covid_hospital_date = get_first_covid_hospital_date(covid_icd10_codes)
dataset.covid_any_before_bsi = (
    dataset.covid_sgss_before_bsi
    | dataset.covid_primary_care_before_bsi
    | dataset.covid_hospital_before_bsi
)
dataset.covid_6w = get_covid_within_6w(covid_primary_care_codes, index_date)


# =====================================================================
# ANTIBIOTIC PRESCRIBING (4 variables)
# =====================================================================
dataset.abx_6w = has_abx_6w(antibiotic_codes, index_date)
dataset.abx_prior_year_cat = get_abx_prior_year_cat(antibiotic_codes, index_date)
dataset.abx_classes_6w = get_abx_classes_6w(abx_class_codelists, index_date)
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
# MORTALITY
# =====================================================================
# `death_date` (earliest of GP and ONS) is defined above, just before
# `dataset.define_population`, so that population eligibility and
# mortality flags share the same ONS-aware date.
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
