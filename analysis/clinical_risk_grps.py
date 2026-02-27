######################################################################
# IDAIRE-BSI: Clinical Risk Group Definitions
#
# Defines clinical risk group / comorbidity variables using PRIMIS
# and Bristol multimorbidity codelists.
# Follows the pattern from opensafely/winter_pressures_inequalities.
#
# Each function takes a reference date and returns a boolean.
######################################################################

from analysis.variable_lib import has_comorbidity

from analysis.codelists import (
    # Bristol multimorbidity
    copd_codes,
    alcohol_problems_codes,
    atrial_fibrillation_codes,
    cancer_codes,
    ckd_codes,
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
    # PRIMIS clinical risk groups
    ast_primis_codes,
    astadm_codes,
    astrx_codes,
    resp_codes,
    chd_primis_codes,
    ckd15_codes,
    ckd35_codes,
    ckd_primis_codes,
    cld_codes,
    diab_codes,
    dmres_codes,
    addis_codes,
    gdiab_codes,
    preg_codes,
    pregdel_codes,
    sev_mental_codes,
    smhres_codes,
    cns_codes,
    immdx_codes,
    immrx_codes,
    immunosuppression_admin_codes,
    chemo_codes,
    spln_codes,
    sev_obesity_codes,
    learndis_codes,
    bmi_codes,
)

from ehrql import case, when
from ehrql.tables.tpp import clinical_events, patients


# =====================================================================
# BRISTOL MULTIMORBIDITY FLAGS
# =====================================================================

def has_copd(date):
    return has_comorbidity(copd_codes, date)

def has_alcohol_problems(date):
    return has_comorbidity(alcohol_problems_codes, date)

def has_atrial_fibrillation(date):
    return has_comorbidity(atrial_fibrillation_codes, date)

def has_cancer(date):
    return has_comorbidity(cancer_codes, date)

def has_ckd(date):
    return has_comorbidity(ckd_codes, date)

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
# PRIMIS CLINICAL RISK GROUP FLAGS
# =====================================================================

def has_asthma_primis(date):
    """Asthma diagnosis (PRIMIS)."""
    return has_comorbidity(ast_primis_codes, date)

def has_asthma_admission(date):
    """Asthma admission codes."""
    return has_comorbidity(astadm_codes, date)

def has_resp_disease(date):
    """Chronic respiratory disease (PRIMIS)."""
    return has_comorbidity(resp_codes, date)

def has_chd_primis(date):
    """Chronic heart disease (PRIMIS)."""
    return has_comorbidity(chd_primis_codes, date)

def has_ckd15_primis(date):
    """CKD stages 1-5 (PRIMIS)."""
    return has_comorbidity(ckd15_codes, date)

def has_ckd35_primis(date):
    """CKD stages 3-5 (PRIMIS)."""
    return has_comorbidity(ckd35_codes, date)

def has_ckd_primis(date):
    """CKD general (PRIMIS)."""
    return has_comorbidity(ckd_primis_codes, date)

def has_cld(date):
    """Chronic liver disease (PRIMIS)."""
    return has_comorbidity(cld_codes, date)

def has_diabetes_primis(date):
    """Diabetes (PRIMIS)."""
    return has_comorbidity(diab_codes, date)

def has_diabetes_resolved(date):
    """Diabetes resolved codes."""
    return has_comorbidity(dmres_codes, date)

def has_addisons(date):
    """Addison's disease."""
    return has_comorbidity(addis_codes, date)

def has_gestational_diabetes(date):
    """Gestational diabetes."""
    return has_comorbidity(gdiab_codes, date)

def has_pregnancy(date):
    """Pregnancy codes."""
    return has_comorbidity(preg_codes, date)

def has_pregnancy_delivery(date):
    """Pregnancy delivery codes."""
    return has_comorbidity(pregdel_codes, date)

def has_severe_mental_illness(date):
    """Severe mental illness (PRIMIS)."""
    return has_comorbidity(sev_mental_codes, date)

def has_smi_resolved(date):
    """Severe mental illness resolved codes."""
    return has_comorbidity(smhres_codes, date)

def has_cns_disease(date):
    """Chronic neurological disease (PRIMIS)."""
    return has_comorbidity(cns_codes, date)

def has_immunosuppression_diagnosis(date):
    """Immunosuppression diagnosis (PRIMIS)."""
    return has_comorbidity(immdx_codes, date)

def has_immunosuppression_medication(date):
    """Immunosuppression medication codes."""
    return has_comorbidity(immrx_codes, date)

def has_immunosuppression_admin(date):
    """Immunosuppression admin codes."""
    return has_comorbidity(immunosuppression_admin_codes, date)

def has_chemotherapy(date):
    """Chemotherapy / radiotherapy."""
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
# COMPOSITE / DERIVED RISK FLAGS
# =====================================================================

def get_multimorbidity_count(date):
    """
    Count of Bristol multimorbidity conditions (out of 16).
    Returns an integer.
    """
    conditions = [
        has_copd(date),
        has_alcohol_problems(date),
        has_atrial_fibrillation(date),
        has_cancer(date),
        has_ckd(date),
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
    # Sum boolean values (True=1, False=0)
    count = conditions[0].as_int()
    for cond in conditions[1:]:
        count = count + cond.as_int()
    return count


def get_multimorbidity_band(date):
    """
    Multimorbidity grouping: 0, 1, 2, 3+.
    """
    count = get_multimorbidity_count(date)
    return case(
        when(count == 0).then("0"),
        when(count == 1).then("1"),
        when(count == 2).then("2"),
        when(count >= 3).then("3+"),
        otherwise="unknown",
    )
