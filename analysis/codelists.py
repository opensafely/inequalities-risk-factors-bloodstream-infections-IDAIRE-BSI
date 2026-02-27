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
    "codelists/user-BillyZhongUOM-codes_for_sepsis-00ab8f66.csv",
    column="code",
)

amr_icd10_codes = codelist_from_csv(
    "codelists/user-BillyZhongUOM-idaire-bsi-antimicrobial-resistance-icd10-16dad7e9.csv",
    column="code",
)


# =====================================================================
# DEMOGRAPHIC / INEQUALITY CODELISTS
# =====================================================================

ethnicity_codes = codelist_from_csv(
    "codelists/opensafely-ethnicity-snomed-0removed-22911876.csv",
    column="snomedcode",
    category_column="Grouping_16",
)

migration_codes = codelist_from_csv(
    "codelists/opensafely-migration-status-4095ab22.csv",
    column="code",
)

migration_codes_yamina = codelist_from_csv(
    "codelists/user-YaminaB-migration-status-47586e6d.csv",
    column="code",
)

english_proficiency_codes = codelist_from_csv(
    "codelists/user-ruthcostello-english-language-proficiency-5c8fc8d4.csv",
    column="code",
)


# =====================================================================
# QOF / NHSD REFSET CODELISTS
# =====================================================================

hypertension_codes = codelist_from_csv(
    "codelists/nhsd-primary-care-domain-refsets-hyp_cod-20250627.csv",
    column="code",
)

asthma_nhsd_codes = codelist_from_csv(
    "codelists/nhsd-primary-care-domain-refsets-ast_cod-20250627.csv",
    column="code",
)


# =====================================================================
# BRISTOL MULTIMORBIDITY CODELISTS
# =====================================================================

copd_codes = codelist_from_csv(
    "codelists/bristol-multimorbidity_copd-11c97d7b.csv",
    column="code",
)

alcohol_problems_codes = codelist_from_csv(
    "codelists/bristol-multimorbidity_alcoholproblems-625d5706.csv",
    column="code",
)

atrial_fibrillation_codes = codelist_from_csv(
    "codelists/bristol-multimorbidity_atrial-fibrillation-0f16bd85.csv",
    column="code",
)

cancer_codes = codelist_from_csv(
    "codelists/bristol-multimorbidity_cancer-7e1f8a31.csv",
    column="code",
)

ckd_codes = codelist_from_csv(
    "codelists/bristol-multimorbidity_chronic-kidney-disease-651016fc.csv",
    column="code",
)

dementia_codes = codelist_from_csv(
    "codelists/bristol-multimorbidity_dementia-43e863e5.csv",
    column="code",
)

diabetes_codes = codelist_from_csv(
    "codelists/bristol-multimorbidity_diabetes-2ad8f0b0.csv",
    column="code",
)

epilepsy_codes = codelist_from_csv(
    "codelists/bristol-multimorbidity_epilepsy-78ba0a45.csv",
    column="code",
)

heart_failure_codes = codelist_from_csv(
    "codelists/bristol-multimorbidity_heart-failure-4c00a3c7.csv",
    column="code",
)

ibs_codes = codelist_from_csv(
    "codelists/bristol-multimorbidity_irritable-bowel-syndrome-32f13092.csv",
    column="code",
)

psychosis_bipolar_codes = codelist_from_csv(
    "codelists/bristol-multimorbidity_psychosisbipolar-disorder-19e1bd5d.csv",
    column="code",
)

anxiety_depression_codes = codelist_from_csv(
    "codelists/bristol-multimorbidity_anxietydepression-67c2d6f2.csv",
    column="code",
)

chd_codes = codelist_from_csv(
    "codelists/bristol-multimorbidity_coronary-heart-disease-6b200f80.csv",
    column="code",
)

stroke_tia_codes = codelist_from_csv(
    "codelists/bristol-multimorbidity_stroketransient-ischemic-attack-39012916.csv",
    column="code",
)

connective_tissue_codes = codelist_from_csv(
    "codelists/bristol-multimorbidity_connective-tissue-disorder-52109c4b.csv",
    column="code",
)

hearing_loss_codes = codelist_from_csv(
    "codelists/bristol-multimorbidity_hearing-loss-6c165b67.csv",
    column="code",
)


# =====================================================================
# PRIMIS CLINICAL RISK GROUP CODELISTS
# =====================================================================

# --- Asthma ---
astadm_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-astadm-6dee7f06.csv",
    column="code",
)

ast_primis_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-ast-10a3993c.csv",
    column="code",
)

astrx_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-astrx-6f2f876e.csv",
    column="code",
)

astrxm1_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-astrxm1-3e825892.csv",
    column="code",
)

# --- Respiratory disease ---
resp_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-resp_cov-44ae8c0d.csv",
    column="code",
)

# --- Chronic heart disease ---
chd_primis_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-chd_cov-5791cbc7.csv",
    column="code",
)

# --- Chronic kidney disease ---
ckd15_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-ckd15-09b0b232.csv",
    column="code",
)

ckd35_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-ckd35-7980326d.csv",
    column="code",
)

ckd_primis_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-ckd_cov-2a49d7a2.csv",
    column="code",
)

# --- Chronic liver disease ---
cld_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-cld-2386d8f6.csv",
    column="code",
)

# --- Diabetes + Addison's ---
diab_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-diab-v2.5.csv",
    column="code",
)

dmres_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-dmres-v2.5.csv",
    column="code",
)

addis_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-addis_cod-v2.5.csv",
    column="code",
)

gdiab_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-gdiab_cod-v2.5.csv",
    column="code",
)

# --- Pregnancy ---
preg_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-preg-v2.5.csv",
    column="code",
)

pregdel_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-pregdel-v2.5.csv",
    column="code",
)

# --- Severe mental illness ---
smhres_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-smhres-v2.5.csv",
    column="code",
)

sev_mental_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-sev_mental-v2.5.csv",
    column="code",
)

# --- Chronic neurological disease ---
cns_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-cns_cov-v2.5.csv",
    column="code",
)

# --- Immunosuppression ---
immdx_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-immdx_cov-v2.5.csv",
    column="code",
)

immrx_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-immrx-v2.5.csv",
    column="code",
)

immunosuppression_admin_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-immunosuppression-admin-codes-v2.5.csv",
    column="code",
)

# --- Chemotherapy ---
chemo_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-dxt_chemo_cod-v2.5.csv",
    column="code",
)

# --- Asplenia ---
spln_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-spln_cov-v2.5.csv",
    column="code",
)

# --- BMI / Severe obesity ---
bmi_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-bmi-v2.5.csv",
    column="code",
)

bmi_stage_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-bmi_stage-v2.5.csv",
    column="code",
)

sev_obesity_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-sev_obesity-v2.5.csv",
    column="code",
)

# --- Learning disability ---
learndis_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-learndis-v2.5.csv",
    column="code",
)
