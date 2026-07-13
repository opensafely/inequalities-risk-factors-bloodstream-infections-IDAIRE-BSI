######################################################################
# IDAIRE-BSI: Variable Library
#
# Reusable helper functions to define common variables.
# Follows the pattern from opensafely/winter_pressures_inequalities.
######################################################################

from ehrql import case, when, days
from ehrql.tables.tpp import (
    patients,
    practice_registrations,
    clinical_events,
    addresses,
    ethnicity_from_sus,
    sgss_covid_all_tests,
    apcs,
    medications,
    appointments,
)


# =====================================================================
# DEMOGRAPHIC VARIABLES
# =====================================================================

def get_age(date):
    """Return patient age on a given date."""
    return patients.age_on(date)


def get_age_band(date):
    """Return age band (10-year groups) on a given date."""
    age = patients.age_on(date)
    return case(
        when(age < 18).then("0-17"),
        when(age < 30).then("18-29"),
        when(age < 40).then("30-39"),
        when(age < 50).then("40-49"),
        when(age < 60).then("50-59"),
        when(age < 70).then("60-69"),
        when(age < 80).then("70-79"),
        when(age >= 80).then("80+"),
        otherwise="missing",
    )


def get_sex():
    """Return patient sex."""
    return patients.sex


def get_imd_quintile(date):
    """
    Return IMD quintile using the built-in ehrQL property.
    Returns: "1 (most deprived)", "2", "3", "4", "5 (least deprived)", or "unknown".
    See: https://docs.opensafely.org/ehrql/reference/schemas/tpp/
    """
    return addresses.for_patient_on(date).imd_quintile


def get_region(date):
    """Return NUTS1 region from practice registration on a given date."""
    return practice_registrations.for_patient_on(date).practice_nuts1_region_name


def get_ethnicity_gp(ethnicity_codelist, date=None):
    """
    Return ethnicity category number from primary care SNOMED codes.
    Uses to_category() to map SNOMED codes to numeric group.
    If date is provided, only uses events on or before that date.
    """
    events = clinical_events.where(
        clinical_events.snomedct_code.is_in(ethnicity_codelist)
    )
    if date is not None:
        events = events.where(clinical_events.date.is_on_or_before(date))
    return (
        events
        .sort_by(clinical_events.date)
        .last_for_patient()
        .snomedct_code.to_category(ethnicity_codelist)
    )


def get_ethnicity_sus():
    """Return ethnicity from SUS (hospital) data."""
    return ethnicity_from_sus.code


def get_ethnicity_combined_6(ethnicity6_codelist, date=None):
    """
    Return combined ethnicity (6 groups) from GP + SUS data.
    GP data preferred; SUS used as fallback.
    Based on winter_pressures_inequalities pattern.
    """
    gp_ethnicity_num = get_ethnicity_gp(ethnicity6_codelist, date)

    gp_ethnicity = case(
        when(gp_ethnicity_num == "1").then("White"),
        when(gp_ethnicity_num == "2").then("Mixed"),
        when(gp_ethnicity_num == "3").then("Asian or Asian British"),
        when(gp_ethnicity_num == "4").then("Black or Black British"),
        when(gp_ethnicity_num == "5").then("Chinese or Other Ethnic Groups"),
    )

    sus_ethnicity = case(
        when(ethnicity_from_sus.code.is_in(["A", "B", "C"])).then("White"),
        when(ethnicity_from_sus.code.is_in(["D", "E", "F", "G"])).then("Mixed"),
        when(ethnicity_from_sus.code.is_in(["H", "J", "K", "L"])).then(
            "Asian or Asian British"
        ),
        when(ethnicity_from_sus.code.is_in(["M", "N", "P"])).then(
            "Black or Black British"
        ),
        when(ethnicity_from_sus.code.is_in(["R", "S"])).then(
            "Chinese or Other Ethnic Groups"
        ),
    )

    return case(
        when(gp_ethnicity.is_not_null()).then(gp_ethnicity),
        when(gp_ethnicity.is_null() & sus_ethnicity.is_not_null()).then(sus_ethnicity),
        otherwise="Missing",
    )


def get_ethnicity_combined_16(ethnicity16_codelist, date=None):
    """
    Return combined ethnicity (16 groups) from GP + SUS data.
    GP data preferred; SUS used as fallback.
    """
    gp_ethnicity_num = get_ethnicity_gp(ethnicity16_codelist, date)

    gp_ethnicity = case(
        when(gp_ethnicity_num == "1").then("White British"),
        when(gp_ethnicity_num == "2").then("White Irish"),
        when(gp_ethnicity_num == "3").then("Other White"),
        when(gp_ethnicity_num == "4").then("White and Caribbean"),
        when(gp_ethnicity_num == "5").then("White and African"),
        when(gp_ethnicity_num == "6").then("White and Asian"),
        when(gp_ethnicity_num == "7").then("Other Mixed"),
        when(gp_ethnicity_num == "8").then("Indian"),
        when(gp_ethnicity_num == "9").then("Pakistani"),
        when(gp_ethnicity_num == "10").then("Bangladeshi"),
        when(gp_ethnicity_num == "11").then("Other Asian"),
        when(gp_ethnicity_num == "12").then("Caribbean"),
        when(gp_ethnicity_num == "13").then("African"),
        when(gp_ethnicity_num == "14").then("Other Black"),
        when(gp_ethnicity_num == "15").then("Chinese"),
        when(gp_ethnicity_num == "16").then("All other ethnic groups"),
    )

    sus_ethnicity = case(
        when(ethnicity_from_sus.code == "A").then("White British"),
        when(ethnicity_from_sus.code == "B").then("White Irish"),
        when(ethnicity_from_sus.code == "C").then("Other White"),
        when(ethnicity_from_sus.code == "D").then("White and Caribbean"),
        when(ethnicity_from_sus.code == "E").then("White and African"),
        when(ethnicity_from_sus.code == "F").then("White and Asian"),
        when(ethnicity_from_sus.code == "G").then("Other Mixed"),
        when(ethnicity_from_sus.code == "H").then("Indian"),
        when(ethnicity_from_sus.code == "J").then("Pakistani"),
        when(ethnicity_from_sus.code == "K").then("Bangladeshi"),
        when(ethnicity_from_sus.code == "L").then("Other Asian"),
        when(ethnicity_from_sus.code == "M").then("Caribbean"),
        when(ethnicity_from_sus.code == "N").then("African"),
        when(ethnicity_from_sus.code == "P").then("Other Black"),
        when(ethnicity_from_sus.code == "R").then("Chinese"),
        when(ethnicity_from_sus.code == "S").then("All other ethnic groups"),
    )

    return case(
        when(gp_ethnicity.is_not_null()).then(gp_ethnicity),
        when(gp_ethnicity.is_null() & sus_ethnicity.is_not_null()).then(sus_ethnicity),
        otherwise="Missing",
    )


# =====================================================================
# INEQUALITY VARIABLES
# =====================================================================

def has_migration_code(migration_codelist, date):
    """Return whether patient has a migration-related code before date."""
    return (
        clinical_events.where(
            clinical_events.snomedct_code.is_in(migration_codelist)
        )
        .where(clinical_events.date.is_on_or_before(date))
        .exists_for_patient()
    )


def has_english_proficiency_code(proficiency_codelist, date):
    """Return whether patient has an English proficiency code before date."""
    return (
        clinical_events.where(
            clinical_events.snomedct_code.is_in(proficiency_codelist)
        )
        .where(clinical_events.date.is_on_or_before(date))
        .exists_for_patient()
    )


# =====================================================================
# COMORBIDITY FLAG HELPER
# =====================================================================

def has_comorbidity(codelist, date):
    """
    Return True if the patient has any clinical event matching the
    codelist on or before the given date.
    """
    return (
        clinical_events.where(
            clinical_events.snomedct_code.is_in(codelist)
        )
        .where(clinical_events.date.is_on_or_before(date))
        .exists_for_patient()
    )


def latest_comorbidity_date(codelist, date):
    """
    Return the date of the most recent clinical event matching the
    codelist on or before the given date.
    """
    return (
        clinical_events.where(
            clinical_events.snomedct_code.is_in(codelist)
        )
        .where(clinical_events.date.is_on_or_before(date))
        .sort_by(clinical_events.date)
        .last_for_patient()
        .date
    )


# =====================================================================
# SMOKING STATUS
# =====================================================================

def get_smoking_status(smoking_clear_codelist, smoking_unclear_codelist, date):
    """
    Return smoking status: "S" (current), "E" (ex), "N" (never), "M" (missing).
    Uses CTV3 smoking-clear codelist (with S/E/N categories) and
    SNOMED smoking-unclear codelist (for ever-smoked cross-check).
    Standard OpenSAFELY pattern from opensafely/reusable-variables.
    """
    # Most recent clear smoking code (via CTV3)
    latest_clear = (
        clinical_events.where(
            clinical_events.ctv3_code.is_in(smoking_clear_codelist)
        )
        .where(clinical_events.date.is_on_or_before(date))
        .sort_by(clinical_events.date)
        .last_for_patient()
        .ctv3_code.to_category(smoking_clear_codelist)
    )

    # Ever had any smoking-related code (unclear, SNOMED)
    ever_smoked = (
        clinical_events.where(
            clinical_events.snomedct_code.is_in(smoking_unclear_codelist)
        )
        .where(clinical_events.date.is_on_or_before(date))
        .exists_for_patient()
    )

    return case(
        when(latest_clear == "S").then("S"),
        when(latest_clear == "E").then("E"),
        when((latest_clear == "N") & ever_smoked).then("E"),
        when(latest_clear == "N").then("N"),
        when(ever_smoked).then("E"),
        otherwise="M",
    )


# =====================================================================
# CARE HOME STATUS
# =====================================================================

def get_care_home_status(care_home_codelist, date):
    """
    Return True if the patient is in a care home, combining:
    1. PRIMIS longres codelist in clinical_events (SNOMED)
    2. TPP address-based care home flag
    """
    gp_care_home = (
        clinical_events.where(
            clinical_events.snomedct_code.is_in(care_home_codelist)
        )
        .where(clinical_events.date.is_on_or_before(date))
        .exists_for_patient()
    )

    address_care_home = addresses.for_patient_on(date).care_home_is_potential_match

    return gp_care_home | address_care_home


# =====================================================================
# RURAL/URBAN CLASSIFICATION
# =====================================================================

def get_rural_urban(date):
    """
    Return rural/urban classification (1-8) from TPP address data.
    1-4 = Urban, 5-8 = Rural.
    """
    return addresses.for_patient_on(date).rural_urban_classification


def get_rural_urban_group(date):
    """
    Return simplified rural/urban grouping.
    """
    ruc = addresses.for_patient_on(date).rural_urban_classification
    return case(
        when((ruc >= 1) & (ruc <= 4)).then("Urban"),
        when((ruc >= 5) & (ruc <= 8)).then("Rural"),
        otherwise="Unknown",
    )


# =====================================================================
# COVID-19 VARIABLES — multi-source identification
# Sources: SGSS (positive test), primary care (CTV3), hospital (ICD-10)
# =====================================================================

# --- SGSS: positive COVID test ---
def get_covid_positive_sgss_before(date):
    """Return whether patient had positive SGSS COVID test before date."""
    return (
        sgss_covid_all_tests.where(sgss_covid_all_tests.is_positive)
        .where(sgss_covid_all_tests.specimen_taken_date.is_on_or_before(date))
        .exists_for_patient()
    )


def get_first_covid_positive_sgss_date():
    """Return date of first positive SGSS COVID-19 test."""
    return (
        sgss_covid_all_tests.where(sgss_covid_all_tests.is_positive)
        .sort_by(sgss_covid_all_tests.specimen_taken_date)
        .first_for_patient()
        .specimen_taken_date
    )


# --- Primary care: SNOMED CT codes ---
def get_covid_primary_care_before(covid_primary_care_codelist, date):
    """Return whether patient has a COVID primary care SNOMED code before date."""
    return (
        clinical_events.where(
            clinical_events.snomedct_code.is_in(covid_primary_care_codelist)
        )
        .where(clinical_events.date.is_on_or_before(date))
        .exists_for_patient()
    )


def get_first_covid_primary_care_date(covid_primary_care_codelist):
    """Return date of first COVID primary care SNOMED code."""
    return (
        clinical_events.where(
            clinical_events.snomedct_code.is_in(covid_primary_care_codelist)
        )
        .sort_by(clinical_events.date)
        .first_for_patient()
        .date
    )


# --- Hospital: ICD-10 codes in APCS ---
def get_covid_hospital_before(covid_icd10_codelist, date):
    """Return whether patient had a COVID hospital admission before date."""
    return (
        apcs.where(apcs.admission_date.is_on_or_before(date))
        .where(apcs.all_diagnoses.contains_any_of(covid_icd10_codelist))
        .exists_for_patient()
    )


def get_first_covid_hospital_date(covid_icd10_codelist):
    """Return admission date of first COVID hospital spell."""
    return (
        apcs.where(apcs.all_diagnoses.contains_any_of(covid_icd10_codelist))
        .sort_by(apcs.admission_date)
        .first_for_patient()
        .admission_date
    )


# =====================================================================
# COVID-19 — 6-WEEK WINDOW AROUND INDEX DATE
# =====================================================================

def get_covid_within_6w(covid_primary_care_codelist, index_date):
    """
    Return True if the patient had any COVID-19 positive result
    (SGSS or primary care) within +/- 6 weeks of the index date.
    """
    from ehrql import days

    sgss_6w = (
        sgss_covid_all_tests.where(sgss_covid_all_tests.is_positive)
        .where(
            sgss_covid_all_tests.specimen_taken_date.is_on_or_between(
                index_date - days(42),
                index_date + days(42),
            )
        )
        .exists_for_patient()
    )

    gp_6w = (
        clinical_events.where(
            clinical_events.snomedct_code.is_in(covid_primary_care_codelist)
        )
        .where(
            clinical_events.date.is_on_or_between(
                index_date - days(42),
                index_date + days(42),
            )
        )
        .exists_for_patient()
    )

    return sgss_6w | gp_6w


# =====================================================================
# ANTIBIOTIC PRESCRIBING VARIABLES
#
# 4 variables, 2 non-overlapping windows:
#   Recent:    [index - 6 weeks, index - 1 day]
#   Prior year: [index - 6 weeks - 1 year, index - 6 weeks - 1 day]
# =====================================================================

def _abx_in_window(antibiotic_codelist, start, end):
    """Helper: medications matching codelist within [start, end]."""
    return (
        medications.where(medications.dmd_code.is_in(antibiotic_codelist))
        .where(medications.date.is_on_or_between(start, end))
    )


def has_abx_6w(antibiotic_codelist, index_date):
    """Any antibiotic in the 6 weeks before index (excl index day). Yes/No."""
    from ehrql import days
    return _abx_in_window(
        antibiotic_codelist,
        index_date - days(42),
        index_date - days(1),
    ).exists_for_patient()


def get_abx_prior_year_count(antibiotic_codelist, index_date):
    """Count of antibiotic prescriptions in the year before the 6-week window.
    Window: [index - 6w - 1yr, index - 6w - 1d]. No overlap with 6w window."""
    from ehrql import days, years
    return _abx_in_window(
        antibiotic_codelist,
        index_date - days(42) - years(1),
        index_date - days(43),
    ).count_for_patient()


def get_abx_prior_year_cat(antibiotic_codelist, index_date):
    """Categorise prior-year antibiotic count: 0 / 1 / 2-3 / 4+."""
    count = get_abx_prior_year_count(antibiotic_codelist, index_date)
    return case(
        when(count == 0).then("0"),
        when(count == 1).then("1"),
        when((count >= 2) & (count <= 3)).then("2-3"),
        when(count >= 4).then("4+"),
        otherwise="0",
    )


def get_abx_classes_6w(abx_class_codelists, index_date):
    """Count of distinct antibiotic classes in the 6-week window.
    Each class is a boolean (any prescription in that class) → sum."""
    from ehrql import days
    start = index_date - days(42)
    end = index_date - days(1)
    count = None
    for cls_codelist in abx_class_codelists.values():
        has_cls = _abx_in_window(cls_codelist, start, end).exists_for_patient()
        if count is None:
            count = has_cls.as_int()
        else:
            count = count + has_cls.as_int()
    return count


def get_abx_classes_prior_year(abx_class_codelists, index_date):
    """Count of distinct antibiotic classes in the prior-year window."""
    from ehrql import days, years
    start = index_date - days(42) - years(1)
    end = index_date - days(43)
    count = None
    for cls_codelist in abx_class_codelists.values():
        has_cls = _abx_in_window(cls_codelist, start, end).exists_for_patient()
        if count is None:
            count = has_cls.as_int()
        else:
            count = count + has_cls.as_int()
    return count


# =====================================================================
# GENERAL-PRACTICE CONTACT FREQUENCY (additional analysis, July 2026)
# =====================================================================
# Count of ATTENDED general-practice appointments in a fixed window
# before the index date, as a marker of healthcare utilisation.
#
# We use the `appointments` table and filter on appointment status,
# NOT the raw consultations count. Per the OpenSAFELY schema note, a
# consultation in SystmOne is broad (it includes events such as a
# pathology result arriving or an administrative record update), so a
# raw consultation count overstates patient-clinician contact. The
# appointment status lets us restrict to appointments the patient
# actually attended.
#
# "Attended" follows the OpenSAFELY docs' completed-appointment set:
#   Arrived, In Progress, Finished, Visit, Waiting, Patient Walked Out
# The window runs on start_date (the scheduled contact date), over the
# `months` calendar months ending the day before index.

_ATTENDED_STATUS = [
    "Arrived", "In Progress", "Finished", "Visit", "Waiting",
    "Patient Walked Out",
]


def get_attended_gp_contacts(index_date, months):
    """Count attended GP appointments in the `months` before index_date."""
    window_start = index_date - days(round(30.4375 * months))
    return (
        appointments.where(appointments.status.is_in(_ATTENDED_STATUS))
        .where(
            appointments.start_date.is_on_or_between(
                window_start, index_date - days(1)
            )
        )
        .count_for_patient()
    )


def get_gp_contact_cat(index_date, months=12):
    """Categorised attended-contact count (0 / 1-2 / 3-5 / 6+)."""
    n = get_attended_gp_contacts(index_date, months)
    return case(
        when(n == 0).then("0"),
        when(n <= 2).then("1-2"),
        when(n <= 5).then("3-5"),
        otherwise="6+",
    )
