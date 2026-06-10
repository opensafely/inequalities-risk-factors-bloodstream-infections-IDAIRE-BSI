######################################################################
# IDAIRE-BSI: Clinical Risk Group Definitions
#
# Defines comorbidity variables using Bristol multimorbidity,
# QOF/NHSD, and PRIMIS codelists.
#
# Each function takes a reference date and returns a boolean
# (True if the patient has ever had a matching code on or before
# the given date).
#
# Overlapping conditions (e.g., Bristol diabetes vs PRIMIS diabetes)
# are kept only once — the preferred definition is noted.
######################################################################

from analysis.variable_lib import has_comorbidity

from analysis.codelists import (
    # Bristol multimorbidity
    copd_codes,
    alcohol_problems_codes,
    atrial_fibrillation_codes,
    cancer_codes,
    dementia_codes,
    diabetes_codes,
    epilepsy_codes,
    heart_failure_codes,
    ibs_codes,
    psychosis_bipolar_codes,
    anxiety_depression_codes,
    chd_codes,
    stroke_tia_codes,
    connective_tissue_codes,
    hearing_loss_codes,
    # QOF / NHSD
    hypertension_codes,
    asthma_nhsd_codes,
    # PRIMIS — only those actively used
    resp_codes,
    ckd35_codes,
    cld_codes,
    sev_mental_codes,
    cns_codes,
    immdx_codes,
    chemo_codes,
    spln_codes,
    sev_obesity_codes,
    learndis_codes,
    # Additional risk factors (CPRD paper)
    mildfrail_codes,
    modfrail_codes,
    sevfrail_codes,
    efi_score_codes,
    housebound_codes,
    pad_codes,
    vte_codes,
    organ_transplant_codes,
    ibd_codes,
    ra_codes,
    parkinsons_codes,
    hiv_codes,
    osteoporosis_codes,
    hypothyroidism_codes,
)

from ehrql import case, when
from ehrql.tables.tpp import clinical_events


# =====================================================================
# BRISTOL MULTIMORBIDITY FLAGS (16 conditions)
# =====================================================================

def has_copd(date):
    return has_comorbidity(copd_codes, date)

def has_alcohol_problems(date):
    return has_comorbidity(alcohol_problems_codes, date)

def has_atrial_fibrillation(date):
    return has_comorbidity(atrial_fibrillation_codes, date)

def has_cancer(date):
    return has_comorbidity(cancer_codes, date)

def has_dementia(date):
    return has_comorbidity(dementia_codes, date)

def has_diabetes(date):
    return has_comorbidity(diabetes_codes, date)

def has_epilepsy(date):
    return has_comorbidity(epilepsy_codes, date)

def has_heart_failure(date):
    return has_comorbidity(heart_failure_codes, date)

def has_ibs(date):
    return has_comorbidity(ibs_codes, date)

def has_psychosis_bipolar(date):
    return has_comorbidity(psychosis_bipolar_codes, date)

def has_anxiety_depression(date):
    return has_comorbidity(anxiety_depression_codes, date)

def has_chd(date):
    return has_comorbidity(chd_codes, date)

def has_stroke_tia(date):
    return has_comorbidity(stroke_tia_codes, date)

def has_connective_tissue_disorder(date):
    return has_comorbidity(connective_tissue_codes, date)

def has_hearing_loss(date):
    return has_comorbidity(hearing_loss_codes, date)


# =====================================================================
# QOF / NHSD FLAGS
# =====================================================================

def has_hypertension(date):
    return has_comorbidity(hypertension_codes, date)

def has_asthma_nhsd(date):
    return has_comorbidity(asthma_nhsd_codes, date)


# =====================================================================
# PRIMIS CLINICAL RISK GROUP FLAGS (non-overlapping with Bristol)
# =====================================================================

def has_resp_disease(date):
    """Chronic respiratory disease (PRIMIS)."""
    return has_comorbidity(resp_codes, date)

def has_ckd35_primis(date):
    """CKD stages 3-5 (PRIMIS). More specific than Bristol CKD."""
    return has_comorbidity(ckd35_codes, date)

def has_cld(date):
    """Chronic liver disease (PRIMIS)."""
    return has_comorbidity(cld_codes, date)

def has_severe_mental_illness(date):
    """Severe mental illness (PRIMIS)."""
    return has_comorbidity(sev_mental_codes, date)

def has_cns_disease(date):
    """Chronic neurological disease (PRIMIS)."""
    return has_comorbidity(cns_codes, date)

def has_immunosuppression_diagnosis(date):
    """Immunosuppression diagnosis (PRIMIS)."""
    return has_comorbidity(immdx_codes, date)

def has_chemotherapy(date):
    """Chemotherapy / radiotherapy (PRIMIS)."""
    return has_comorbidity(chemo_codes, date)

def has_asplenia(date):
    """Asplenia (PRIMIS)."""
    return has_comorbidity(spln_codes, date)

def has_severe_obesity(date):
    """Severe obesity (PRIMIS)."""
    return has_comorbidity(sev_obesity_codes, date)

def has_learning_disability(date):
    """Learning disability (PRIMIS)."""
    return has_comorbidity(learndis_codes, date)


# =====================================================================
# ADDITIONAL RISK FACTORS (from CPRD paper)
# =====================================================================

def get_frailty(date):
    """Frailty category: severe / moderate / mild / none."""
    has_severe = has_comorbidity(sevfrail_codes, date)
    has_moderate = has_comorbidity(modfrail_codes, date)
    has_mild = has_comorbidity(mildfrail_codes, date)
    return case(
        when(has_severe).then("severe"),
        when(has_moderate).then("moderate"),
        when(has_mild).then("mild"),
        otherwise="none",
    )

def get_efi_score(date):
    """
    Continuous electronic Frailty Index (eFI) score (0-1) from the LAST
    efi_cod event on/before `date`.

    The efi_cod refset contains a single SNOMED concept
    (1084961000000105, "Electronic Frailty Index score"); the GP system
    computes the 36-deficit eFI and writes the score into the coded
    event's numeric_value. Returns NULL if no eFI score is recorded.
    Coverage in TPP is uncertain (eFI is typically computed only for
    older adults and recording rose over time); efi_coverage.R reports
    the actual coverage before this is used as a primary measure.
    """
    return (
        clinical_events.where(
            clinical_events.snomedct_code.is_in(efi_score_codes)
        )
        .where(clinical_events.date.is_on_or_before(date))
        .sort_by(clinical_events.date)
        .last_for_patient()
        .numeric_value
    )

def get_efi_category(date):
    """
    eFI category from the last recorded eFI score, standard NHS / Clift
    cutoffs: fit <=0.12, mild 0.12-0.24, moderate 0.24-0.36, severe
    >0.36, unknown if no score recorded. Boundaries assigned to the
    lower band (so 0.12 -> fit, 0.24 -> mild, 0.36 -> moderate).
    """
    score = get_efi_score(date)
    return case(
        when(score.is_null()).then("unknown"),
        when(score <= 0.12).then("fit"),
        when(score <= 0.24).then("mild"),
        when(score <= 0.36).then("moderate"),
        otherwise="severe",
    )

def has_housebound(date):
    return has_comorbidity(housebound_codes, date)

def has_pad(date):
    """Peripheral arterial disease."""
    return has_comorbidity(pad_codes, date)

def has_vte(date):
    """Venous thromboembolism (DVT + PE)."""
    return has_comorbidity(vte_codes, date)

def has_organ_transplant(date):
    return has_comorbidity(organ_transplant_codes, date)

def has_ibd(date):
    """Inflammatory bowel disease (Crohn's + UC)."""
    return has_comorbidity(ibd_codes, date)

def has_ra(date):
    """Rheumatoid arthritis."""
    return has_comorbidity(ra_codes, date)

def has_parkinsons(date):
    return has_comorbidity(parkinsons_codes, date)

def has_hiv(date):
    return has_comorbidity(hiv_codes, date)

def has_osteoporosis(date):
    return has_comorbidity(osteoporosis_codes, date)

def has_hypothyroidism(date):
    return has_comorbidity(hypothyroidism_codes, date)


# =====================================================================
# COMPOSITE / DERIVED RISK FLAGS
# =====================================================================

def get_multimorbidity_count(date):
    """
    Count of Bristol multimorbidity conditions (out of 16).

    Note: CKD is operationalised as PRIMIS CKD stages 3-5
    (`has_ckd35_primis`) because the Bristol-provided CKD codelist
    contains only eGFR measurement concepts rather than CKD diagnoses.
    All other 15 conditions use the Bristol codelists as originally
    specified.
    """
    conditions = [
        has_copd(date),
        has_alcohol_problems(date),
        has_atrial_fibrillation(date),
        has_cancer(date),
        has_ckd35_primis(date),
        has_dementia(date),
        has_diabetes(date),
        has_epilepsy(date),
        has_heart_failure(date),
        has_ibs(date),
        has_psychosis_bipolar(date),
        has_anxiety_depression(date),
        has_chd(date),
        has_stroke_tia(date),
        has_connective_tissue_disorder(date),
        has_hearing_loss(date),
    ]
    count = conditions[0].as_int()
    for cond in conditions[1:]:
        count = count + cond.as_int()
    return count


def get_multimorbidity_band(date):
    """Multimorbidity grouping: 0, 1, 2, 3+."""
    count = get_multimorbidity_count(date)
    return case(
        when(count == 0).then("0"),
        when(count == 1).then("1"),
        when(count == 2).then("2"),
        when(count >= 3).then("3+"),
        otherwise="unknown",
    )
