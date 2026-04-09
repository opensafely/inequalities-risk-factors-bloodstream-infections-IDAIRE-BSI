######################################################################
# IDAIRE-BSI: Variable Library
#
# Reusable helper functions to define common variables.
# Follows the pattern from opensafely/winter_pressures_inequalities.
######################################################################

from ehrql import case, when
from ehrql.tables.tpp import (
    patients,
    practice_registrations,
    clinical_events,
    addresses,
    ethnicity_from_sus,
    sgss_covid_all_tests,
    apcs,
    medications,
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


def get_imd(date):
    """Return IMD (rounded) for the patient's address on a given date."""
    return addresses.for_patient_on(date).imd_rounded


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
# =====================================================================

def has_antibiotic_past_month(antibiotic_codelist, index_date):
    """
    Return True if the patient had any antibiotic prescription in
    the 1 month before the index date (index_date - 1 month to index_date).
    """
    from ehrql import months
    return (
        medications.where(
            medications.dmd_code.is_in(antibiotic_codelist)
        )
        .where(
            medications.date.is_on_or_between(
                index_date - months(1),
                index_date,
            )
        )
        .exists_for_patient()
    )


def get_antibiotic_count_past_year(antibiotic_codelist, index_date):
    """
    Count antibiotic prescriptions in the year BEFORE the recent month,
    i.e. from (index_date - 1 month - 1 year) to (index_date - 1 month).
    This avoids double-counting with the 1-month window.
    """
    from ehrql import months, years
    return (
        medications.where(
            medications.dmd_code.is_in(antibiotic_codelist)
        )
        .where(
            medications.date.is_on_or_between(
                index_date - months(1) - years(1),
                index_date - months(1),
            )
        )
        .count_for_patient()
    )


def get_antibiotic_category_past_year(antibiotic_codelist, index_date):
    """
    Categorise the number of antibiotic prescriptions in the year
    before the recent month into: "0", "1", "2-3", "4+".
    """
    count = get_antibiotic_count_past_year(antibiotic_codelist, index_date)
    return case(
        when(count == 0).then("0"),
        when(count == 1).then("1"),
        when((count >= 2) & (count <= 3)).then("2-3"),
        when(count >= 4).then("4+"),
        otherwise="0",
    )
