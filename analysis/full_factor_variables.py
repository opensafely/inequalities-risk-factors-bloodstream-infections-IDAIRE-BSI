######################################################################
# Additional clinical-history variables for the full risk-factor forest.
#
# Definitions combine curated primary-care codelists with ICD-10 prefixes
# from prior admitted-patient records where both are available. Hospital
# diagnoses are restricted to spells before the matched index date.
#
# The existing main cohort definitions are not changed. These helpers are
# used only by two second-pass dataset definitions keyed to the established
# case and inherited-control index dates.
######################################################################

from ehrql.tables.tpp import apcs, clinical_events

from analysis.full_factor_codelists import (
    anxiety_codes,
    bmi_codes,
    breathlessness_codes,
    depression_codes,
    dizziness_codes,
    dyslipidaemia_codes,
    falls_codes,
    fragility_codes_ctv3,
    incontinence_codes,
    multiple_sclerosis_codes,
    osteoarthritis_codes_ctv3,
    peptic_ulcer_codes,
    poor_mobility_codes,
    psoriasis_codes_ctv3,
    sleep_disturbance_codes,
    visual_disturbance_codes,
    weight_loss_codes,
)


def _has_snomed(codelist, date):
    return (
        clinical_events.where(
            clinical_events.snomedct_code.is_in(codelist)
        )
        .where(clinical_events.date.is_before(date))
        .exists_for_patient()
    )


def _has_ctv3(codelist, date):
    return (
        clinical_events.where(
            clinical_events.ctv3_code.is_in(codelist)
        )
        .where(clinical_events.date.is_before(date))
        .exists_for_patient()
    )


def _has_hospital_icd10(prefixes, date):
    diagnoses = apcs.all_diagnoses.contains(prefixes[0])
    for prefix in prefixes[1:]:
        diagnoses = diagnoses | apcs.all_diagnoses.contains(prefix)
    return (
        apcs.where(apcs.admission_date.is_before(date))
        .where(diagnoses)
        .exists_for_patient()
    )


def _combined_history(date, icd10_prefixes, snomed=None, ctv3=None):
    history = _has_hospital_icd10(icd10_prefixes, date)
    if snomed is not None:
        history = history | _has_snomed(snomed, date)
    if ctv3 is not None:
        history = history | _has_ctv3(ctv3, date)
    return history


def get_latest_bmi(date):
    """Most recent valid recorded adult BMI before the index date."""
    return (
        clinical_events.where(
            clinical_events.snomedct_code.is_in(bmi_codes)
        )
        .where(clinical_events.date.is_before(date))
        .where(clinical_events.numeric_value >= 10)
        .where(clinical_events.numeric_value <= 100)
        .sort_by(clinical_events.date)
        .last_for_patient()
        .numeric_value
    )


def has_activity_limitation(date):
    return _has_hospital_icd10(
        ["Z736", "Z740", "Z741", "Z742", "Z743", "Z748", "Z749"],
        date,
    )


def has_anaemia(date):
    return _has_hospital_icd10(
        ["D50", "D51", "D52", "D53", "D55", "D56", "D57", "D58", "D59", "D60", "D61", "D62", "D63", "D64"],
        date,
    )


def has_anorexia_or_bulimia(date):
    return _has_hospital_icd10(["F500", "F501", "F502", "F503"], date)


def has_anxiety(date):
    return _combined_history(
        date,
        ["F40", "F41"],
        snomed=anxiety_codes,
    )


def has_arthritis(date):
    return _combined_history(
        date,
        ["M05", "M06", "M07", "M08", "M09", "M13", "M15", "M16", "M17", "M18", "M19"],
        ctv3=osteoarthritis_codes_ctv3,
    )


def has_autoimmune_disease(date):
    return _has_hospital_icd10(
        [
            "D591", "D690", "G35", "K50", "K51",
            "M30", "M31", "M32", "M33", "M34", "M35", "M36",
        ],
        date,
    )


def has_chronic_sinusitis(date):
    return _has_hospital_icd10(["J32"], date)


def has_depression(date):
    return _combined_history(
        date,
        ["F32", "F33"],
        snomed=depression_codes,
    )


def has_diverticular_disease(date):
    return _has_hospital_icd10(["K57"], date)


def has_dizziness(date):
    return _combined_history(
        date,
        ["R42"],
        snomed=dizziness_codes,
    )


def has_dvt(date):
    return _has_hospital_icd10(
        ["I801", "I802", "I803", "I824", "I825"],
        date,
    )


def has_dyspnoea(date):
    return _combined_history(
        date,
        ["R060"],
        snomed=breathlessness_codes,
    )


def has_falls(date):
    return _combined_history(
        date,
        ["R296", "W0", "W1"],
        snomed=falls_codes,
    )


def has_foot_problems(date):
    return _has_hospital_icd10(
        [
            "L84", "L97",
            "M201", "M202", "M203", "M204", "M205", "M206",
            "M214", "M216", "M773", "M774", "M775",
        ],
        date,
    )


def has_fragility_fracture(date):
    return _combined_history(
        date,
        ["M80"],
        ctv3=fragility_codes_ctv3,
    )


def has_heart_valve_disease(date):
    return _has_hospital_icd10(
        ["I05", "I06", "I07", "I08", "I09", "I34", "I35", "I36", "I37", "I38", "I39"],
        date,
    )


def has_hemiplegia(date):
    return _has_hospital_icd10(["G81"], date)


def has_hyperlipidaemia(date):
    return _combined_history(
        date,
        ["E78"],
        snomed=dyslipidaemia_codes,
    )


def has_hypotension_or_syncope(date):
    return _has_hospital_icd10(["I95", "R55"], date)


def has_memory_or_cognitive_problems(date):
    return _has_hospital_icd10(["R41"], date)


def has_mobility_or_transfer_problems(date):
    return _combined_history(
        date,
        ["R26", "Z740", "Z741", "Z742", "Z743"],
        snomed=poor_mobility_codes,
    )


def has_multiple_sclerosis(date):
    return _combined_history(
        date,
        ["G35"],
        snomed=multiple_sclerosis_codes,
    )


def has_pancreatitis(date):
    return _has_hospital_icd10(
        ["K85", "K860", "K861", "K862", "K863"],
        date,
    )


def has_peptic_ulcer(date):
    return _combined_history(
        date,
        ["K25", "K26", "K27", "K28"],
        snomed=peptic_ulcer_codes,
    )


def has_prostate_disorder(date):
    return _has_hospital_icd10(["N40", "N41", "N42"], date)


def has_psoriasis_or_eczema(date):
    return _combined_history(
        date,
        ["L20", "L21", "L22", "L23", "L24", "L25", "L26", "L27", "L28", "L29", "L30", "L40"],
        ctv3=psoriasis_codes_ctv3,
    )


def has_skin_ulcer(date):
    return _has_hospital_icd10(["L89", "L97", "L984"], date)


def has_sleep_disturbance(date):
    return _combined_history(
        date,
        ["G47"],
        snomed=sleep_disturbance_codes,
    )


def has_social_vulnerability(date):
    return _has_hospital_icd10(
        ["Z55", "Z56", "Z57", "Z58", "Z59", "Z60", "Z61", "Z62", "Z63", "Z64", "Z65"],
        date,
    )


def has_thyroid_disease(date):
    return _has_hospital_icd10(
        ["E00", "E01", "E02", "E03", "E04", "E05", "E06", "E07"],
        date,
    )


def has_urinary_incontinence(date):
    return _combined_history(
        date,
        ["N393", "N394", "R32"],
        snomed=incontinence_codes,
    )


def has_visual_impairment(date):
    return _combined_history(
        date,
        ["H53", "H54"],
        snomed=visual_disturbance_codes,
    )


def has_weight_loss_or_anorexia(date):
    return _combined_history(
        date,
        ["R630", "R634", "R64"],
        snomed=weight_loss_codes,
    )
