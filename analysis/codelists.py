######################################################################
# IDAIRE-BSI: Codelist Definitions
#
# Central module for all codelist imports.
# ehrQL codelist_from_csv() signature:
#   codelist_from_csv(path, column, category_column=None)
# No 'system' parameter — the coding system is implicit.
######################################################################

from ehrql import codelist_from_csv


# =====================================================================
# OUTCOME CODELISTS: Sepsis / BSI + Antimicrobial Resistance
# =====================================================================

sepsis_icd10_codes = codelist_from_csv(
    "codelists/user-BillyZhongUOM-bloodstream_infection_icd10.csv",
    column="code",
)

amr_icd10_codes = codelist_from_csv(
    "codelists/user-BillyZhongUOM-idaire-bsi-antimicrobial-resistance-icd10.csv",
    column="code",
)


# =====================================================================
# DEMOGRAPHIC / INEQUALITY CODELISTS
# =====================================================================

# Ethnicity — 6 broad groups (category_column=Grouping_6)
ethnicity6_codes = codelist_from_csv(
    "codelists/opensafely-ethnicity-snomed-0removed.csv",
    column="code",
    category_column="Grouping_6",
)

# Ethnicity — 16 detailed groups (category_column=Grouping_16)
ethnicity16_codes = codelist_from_csv(
    "codelists/opensafely-ethnicity-snomed-0removed.csv",
    column="code",
    category_column="Grouping_16",
)

migration_codes = codelist_from_csv(
    "codelists/opensafely-migration-status.csv",
    column="code",
)

migration_codes_yamina = codelist_from_csv(
    "codelists/user-YaminaB-migration-status.csv",
    column="code",
)

english_proficiency_codes = codelist_from_csv(
    "codelists/user-ruthcostello-english-language-proficiency.csv",
    column="code",
)


# =====================================================================
# COVID-19 IDENTIFICATION CODELISTS
# =====================================================================

# COVID-19 identification — secondary care (ICD-10): U07.1, U07.2
covid_icd10_codes = codelist_from_csv(
    "codelists/opensafely-covid-identification.csv",
    column="icd10_code",
)

# COVID-19 identification — primary care (SNOMED CT codes)
covid_primary_care_codes = codelist_from_csv(
    "codelists/opensafely-covid-19-identification-primary-care.csv",
    column="code",
)


# =====================================================================
# QOF / NHSD REFSET CODELISTS
# =====================================================================

hypertension_codes = codelist_from_csv(
    "codelists/nhsd-primary-care-domain-refsets-hyp_cod.csv",
    column="code",
)

asthma_nhsd_codes = codelist_from_csv(
    "codelists/nhsd-primary-care-domain-refsets-ast_cod.csv",
    column="code",
)


# =====================================================================
# BRISTOL MULTIMORBIDITY CODELISTS
# =====================================================================

copd_codes = codelist_from_csv(
    "codelists/bristol-multimorbidity_copd.csv",
    column="code",
)

alcohol_problems_codes = codelist_from_csv(
    "codelists/bristol-multimorbidity_alcoholproblems.csv",
    column="code",
)

atrial_fibrillation_codes = codelist_from_csv(
    "codelists/bristol-multimorbidity_atrial-fibrillation.csv",
    column="code",
)

cancer_codes = codelist_from_csv(
    "codelists/bristol-multimorbidity_cancer.csv",
    column="code",
)

ckd_codes = codelist_from_csv(
    "codelists/bristol-multimorbidity_chronic-kidney-disease.csv",
    column="code",
)

dementia_codes = codelist_from_csv(
    "codelists/bristol-multimorbidity_dementia.csv",
    column="code",
)

diabetes_codes = codelist_from_csv(
    "codelists/bristol-multimorbidity_diabetes.csv",
    column="code",
)

epilepsy_codes = codelist_from_csv(
    "codelists/bristol-multimorbidity_epilepsy.csv",
    column="code",
)

heart_failure_codes = codelist_from_csv(
    "codelists/bristol-multimorbidity_heart-failure.csv",
    column="code",
)

ibs_codes = codelist_from_csv(
    "codelists/bristol-multimorbidity_irritable-bowel-syndrome.csv",
    column="code",
)

psychosis_bipolar_codes = codelist_from_csv(
    "codelists/bristol-multimorbidity_psychosisbipolar-disorder.csv",
    column="code",
)

anxiety_depression_codes = codelist_from_csv(
    "codelists/bristol-multimorbidity_anxietydepression.csv",
    column="code",
)

chd_codes = codelist_from_csv(
    "codelists/bristol-multimorbidity_coronary-heart-disease.csv",
    column="code",
)

stroke_tia_codes = codelist_from_csv(
    "codelists/bristol-multimorbidity_stroketransient-ischemic-attack.csv",
    column="code",
)

connective_tissue_codes = codelist_from_csv(
    "codelists/bristol-multimorbidity_connective-tissue-disorder.csv",
    column="code",
)

hearing_loss_codes = codelist_from_csv(
    "codelists/bristol-multimorbidity_hearing-loss.csv",
    column="code",
)


# =====================================================================
# PRIMIS CLINICAL RISK GROUP CODELISTS
# =====================================================================

# --- Asthma ---
astadm_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-astadm.csv",
    column="code",
)

ast_primis_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-ast.csv",
    column="code",
)

astrx_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-astrx.csv",
    column="code",
)

astrxm1_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-astrxm1.csv",
    column="code",
)

# --- Respiratory disease ---
resp_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-resp_cov.csv",
    column="code",
)

# --- Chronic heart disease ---
chd_primis_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-chd_cov.csv",
    column="code",
)

# --- Chronic kidney disease ---
ckd15_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-ckd15.csv",
    column="code",
)

ckd35_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-ckd35.csv",
    column="code",
)

ckd_primis_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-ckd_cov.csv",
    column="code",
)

# --- Chronic liver disease ---
cld_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-cld.csv",
    column="code",
)

# --- Diabetes + Addison's ---
diab_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-diab.csv",
    column="code",
)

dmres_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-dmres.csv",
    column="code",
)

addis_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-addis_cod.csv",
    column="code",
)

gdiab_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-gdiab_cod.csv",
    column="code",
)

# --- Pregnancy ---
preg_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-preg.csv",
    column="code",
)

pregdel_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-pregdel.csv",
    column="code",
)

# --- Severe mental illness ---
smhres_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-smhres.csv",
    column="code",
)

sev_mental_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-sev_mental.csv",
    column="code",
)

# --- Chronic neurological disease ---
cns_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-cns_cov.csv",
    column="code",
)

# --- Immunosuppression ---
immdx_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-immdx_cov.csv",
    column="code",
)

immrx_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-immrx.csv",
    column="code",
)

immunosuppression_admin_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-immunosuppression-admin-codes.csv",
    column="code",
)

# --- Chemotherapy ---
chemo_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-dxt_chemo_cod.csv",
    column="code",
)

# --- Asplenia ---
spln_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-spln_cov.csv",
    column="code",
)

# --- BMI / Severe obesity ---
bmi_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-bmi.csv",
    column="code",
)

bmi_stage_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-bmi_stage.csv",
    column="code",
)

sev_obesity_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-sev_obesity.csv",
    column="code",
)

# --- Learning disability ---
learndis_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-learndis.csv",
    column="code",
)


# =====================================================================
# SMOKING STATUS CODELISTS
# =====================================================================

# Smoking clear — CTV3 codes with S/E/N categories
smoking_clear_codes = codelist_from_csv(
    "codelists/opensafely-smoking-clear.csv",
    column="CTV3Code",
    category_column="Category",
)

# Smoking unclear — SNOMED codes (for ever-smoked cross-check)
smoking_unclear_codes = codelist_from_csv(
    "codelists/opensafely-smoking-unclear-snomed.csv",
    column="id",
)


# =====================================================================
# CARE HOME CODELIST (PRIMIS)
# =====================================================================

care_home_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-longres.csv",
    column="code",
)


# =====================================================================
# ANTIBIOTIC PRESCRIBING CODELIST (DMD)
# =====================================================================

antibiotic_codes = codelist_from_csv(
    "codelists/user-BillyZhongUOM-antibiotic_prescribing_dmd_v2026.csv",
    column="code",
)
