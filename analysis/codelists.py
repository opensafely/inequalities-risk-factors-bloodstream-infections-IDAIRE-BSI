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
# PRIMARY CARE BSI / AMR CODELISTS (SNOMED, for combined analysis)
# =====================================================================

bsi_snomed_codes = codelist_from_csv(
    "codelists/user-BillyZhongUOM-bsi_snomed_primary_care.csv",
    column="code",
)

amr_snomed_codes = codelist_from_csv(
    "codelists/user-BillyZhongUOM-amr_snomed_primarycare.csv",
    column="code",
)


# =====================================================================
# DEMOGRAPHIC / INEQUALITY CODELISTS
# =====================================================================

ethnicity6_codes = codelist_from_csv(
    "codelists/opensafely-ethnicity-snomed-0removed.csv",
    column="code",
    category_column="Grouping_6",
)

ethnicity16_codes = codelist_from_csv(
    "codelists/opensafely-ethnicity-snomed-0removed.csv",
    column="code",
    category_column="Grouping_16",
)

migration_codes = codelist_from_csv(
    "codelists/opensafely-migration-status.csv",
    column="code",
)

english_proficiency_codes = codelist_from_csv(
    "codelists/user-ruthcostello-english-language-proficiency.csv",
    column="code",
)


# =====================================================================
# COVID-19 IDENTIFICATION CODELISTS
# =====================================================================

covid_icd10_codes = codelist_from_csv(
    "codelists/opensafely-covid-identification.csv",
    column="icd10_code",
)

covid_primary_care_codes = codelist_from_csv(
    "codelists/opensafely-covid-19-identification-primary-care.csv",
    column="code",
)


# =====================================================================
# SMOKING STATUS CODELISTS
# =====================================================================

smoking_clear_codes = codelist_from_csv(
    "codelists/opensafely-smoking-clear.csv",
    column="CTV3Code",
    category_column="Category",
)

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
# BRISTOL MULTIMORBIDITY CODELISTS (16 conditions)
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

resp_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-resp_cov.csv",
    column="code",
)

ckd35_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-ckd35.csv",
    column="code",
)

cld_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-cld.csv",
    column="code",
)

sev_mental_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-sev_mental.csv",
    column="code",
)

cns_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-cns_cov.csv",
    column="code",
)

immdx_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-immdx_cov.csv",
    column="code",
)

chemo_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-dxt_chemo_cod.csv",
    column="code",
)

spln_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-spln_cov.csv",
    column="code",
)

sev_obesity_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-sev_obesity.csv",
    column="code",
)

learndis_codes = codelist_from_csv(
    "codelists/primis-covid19-vacc-uptake-learndis.csv",
    column="code",
)


# =====================================================================
# ADDITIONAL RISK FACTOR CODELISTS (from CPRD paper)
# =====================================================================

# Frailty (mild / moderate / severe)
mildfrail_codes = codelist_from_csv(
    "codelists/nhsd-primary-care-domain-refsets-mildfrail_cod.csv",
    column="code",
)
modfrail_codes = codelist_from_csv(
    "codelists/nhsd-primary-care-domain-refsets-modfrail_cod.csv",
    column="code",
)
sevfrail_codes = codelist_from_csv(
    "codelists/nhsd-primary-care-domain-refsets-sevfrail_cod.csv",
    column="code",
)

# Electronic Frailty Index (single SNOMED concept; continuous score in
# numeric_value). See get_efi_category in clinical_risk_grps.py.
efi_score_codes = codelist_from_csv(
    "codelists/nhsd-primary-care-domain-refsets-efi_cod.csv",
    column="code",
)

# Housebound
housebound_codes = codelist_from_csv(
    "codelists/opensafely-house-bound.csv",
    column="code",
)

# Peripheral arterial disease
pad_codes = codelist_from_csv(
    "codelists/opensafely-peripheral_arterial_disease.csv",
    column="code",
)

# VTE (DVT + PE)
vte_codes = codelist_from_csv(
    "codelists/nhsd-primary-care-domain-refsets-vte_cod.csv",
    column="code",
)

# Organ transplant
organ_transplant_codes = codelist_from_csv(
    "codelists/nhsd-primary-care-domain-refsets-orgtransp_cod.csv",
    column="code",
)

# Inflammatory bowel disease (Crohn's + UC)
ibd_codes = codelist_from_csv(
    "codelists/opensafely-inflammatory-bowel-disease-snomed.csv",
    column="id",
)

# Rheumatoid arthritis
ra_codes = codelist_from_csv(
    "codelists/nhsd-primary-care-domain-refsets-rarth_cod.csv",
    column="code",
)

# Parkinson's disease
parkinsons_codes = codelist_from_csv(
    "codelists/nhsd-primary-care-domain-refsets-pd_cod.csv",
    column="code",
)

# HIV/AIDS
hiv_codes = codelist_from_csv(
    "codelists/opensafely-hiv-aids.csv",
    column="code",
)

# Osteoporosis
osteoporosis_codes = codelist_from_csv(
    "codelists/nhsd-primary-care-domain-refsets-osteo_cod.csv",
    column="code",
)

# Hypothyroidism
hypothyroidism_codes = codelist_from_csv(
    "codelists/nhsd-primary-care-domain-refsets-thy_cod.csv",
    column="code",
)


# =====================================================================
# ANTIBIOTIC PRESCRIBING CODELISTS (DMD)
# =====================================================================

# All antibiotics (for frequency counts)
antibiotic_codes = codelist_from_csv(
    "codelists/user-BillyZhongUOM-antibiotic_prescribing_dmd_v2026.csv",
    column="code",
)

# Per-class codelists (for distinct class counts)
ABX_CLASS_NAMES = [
    "penicillins", "cephalosporins", "macrolides", "fluoroquinolones",
    "tetracyclines", "aminoglycosides", "carbapenems", "glycopeptides",
    "nitroimidazoles", "sulfonamides_trimethoprim", "nitrofurantoin", "other",
]

abx_class_codelists = {
    cls: codelist_from_csv(
        f"codelists/local/user-BillyZhongUOM-abx_{cls}.csv",
        column="code",
    )
    for cls in ABX_CLASS_NAMES
}
