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
    """Return IMD quintile (1=most deprived, 5=least deprived)."""
    imd = addresses.for_patient_on(date).imd_rounded
    return case(
        when((imd >= 0) & (imd < 32844 * 1 / 5)).then("1 (most deprived)"),
        when(imd < 32844 * 2 / 5).then("2"),
        when(imd < 32844 * 3 / 5).then("3"),
        when(imd < 32844 * 4 / 5).then("4"),
        when(imd >= 32844 * 4 / 5).then("5 (least deprived)"),
        otherwise="unknown",
    )


def get_region(date):
    """Return NUTS1 region from practice registration on a given date."""
    return practice_registrations.for_patient_on(date).nuts1_region_name


def get_ethnicity_6_groups(ethnicity_codelist):
    """
    Return ethnicity in 6 groups from primary care SNOMED codes.
    Uses the categorised ethnicity codelist with Grouping_16 column.
    """
    return (
        clinical_events.where(
            clinical_events.snomedct_code.is_in(ethnicity_codelist)
        )
        .sort_by(clinical_events.date)
        .last_for_patient()
        .snomedct_code.to_category(ethnicity_codelist)
    )


def get_ethnicity_sus():
    """Return ethnicity from SUS (hospital) data."""
    return ethnicity_from_sus.code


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
# COVID-19 VARIABLES
# =====================================================================

def get_covid_positive_before(date):
    """Return whether patient had positive COVID test before date."""
    return (
        sgss_covid_all_tests.where(sgss_covid_all_tests.is_positive)
        .where(sgss_covid_all_tests.specimen_taken_date.is_on_or_before(date))
        .exists_for_patient()
    )


def get_first_covid_positive_date():
    """Return date of first positive COVID-19 test."""
    return (
        sgss_covid_all_tests.where(sgss_covid_all_tests.is_positive)
        .sort_by(sgss_covid_all_tests.specimen_taken_date)
        .first_for_patient()
        .specimen_taken_date
    )
