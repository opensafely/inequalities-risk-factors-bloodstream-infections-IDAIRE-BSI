######################################################################
# IDAIRE-BSI: age-specific monthly BSI measures for standardisation
#
# Event definitions:
#   monthly_unique: one person per month, classified from the first
#                   qualifying spell in that month.
#   first_recorded: first BSI in all APCS history available to the
#                   backend. A person leaves the denominator after BSI.
#
# Outcomes:
#   all BSI and resistance-coded BSI.
#
# Acquisition:
#   all, CA, and HA. CA and HA are mutually exclusive within every
#   outcome and event definition.
#
# These age and IMD-specific measures remain inside the SDE. The R action
# emits directly standardised monthly rates and model estimates.
######################################################################

import datetime

from ehrql import (
    INTERVAL,
    Measures,
    case,
    get_parameter,
    minimum_of,
    months,
    when,
    years,
)
from ehrql.tables.tpp import (
    addresses,
    apcs,
    ons_deaths,
    patients,
    practice_registrations,
)

from analysis.bsi_acquisition import classify_bsi_acquisition
from analysis.codelists import amr_icd10_codes, sepsis_icd10_codes


measures = Measures()
measures.configure_dummy_data(population_size=5000)

# The real-data action is partitioned into shorter contiguous date windows.
# This keeps each database job well below the platform time limit while
# preserving a single shared definition for all periods.
start_date = datetime.date.fromisoformat(
    get_parameter("start_date", default="2017-06-01")
)
n_months = get_parameter("n_months", type=int, default=97)
intervals = months(n_months).starting_on(start_date)


registered_1yr = (
    practice_registrations.where(
        practice_registrations.start_date.is_on_or_before(
            INTERVAL.start_date - years(1)
        )
    )
    .except_where(
        practice_registrations.end_date.is_on_or_before(INTERVAL.start_date)
    )
    .exists_for_patient()
)

death_date = minimum_of(patients.date_of_death, ons_deaths.date)
alive = death_date.is_after(INTERVAL.start_date) | death_date.is_null()
age = patients.age_on(INTERVAL.start_date)
valid_age = (age >= 0) & (age <= 110)
registered_population = registered_1yr & alive & valid_age


age_band = case(
    when(age < 5).then("0-4"),
    when(age < 10).then("5-9"),
    when(age < 15).then("10-14"),
    when(age < 20).then("15-19"),
    when(age < 25).then("20-24"),
    when(age < 30).then("25-29"),
    when(age < 35).then("30-34"),
    when(age < 40).then("35-39"),
    when(age < 45).then("40-44"),
    when(age < 50).then("45-49"),
    when(age < 55).then("50-54"),
    when(age < 60).then("55-59"),
    when(age < 65).then("60-64"),
    when(age < 70).then("65-69"),
    when(age < 75).then("70-74"),
    when(age < 80).then("75-79"),
    when(age < 85).then("80-84"),
    when(age < 90).then("85-89"),
    otherwise="90+",
)
imd_quintile = addresses.for_patient_on(INTERVAL.start_date).imd_quintile
age_groups = {"age_band": age_band}
age_imd_groups = {"age_band": age_band, "imd_quintile": imd_quintile}


bsi_in_interval = (
    apcs.where(apcs.admission_date.is_during(INTERVAL))
    .where(apcs.all_diagnoses.contains_any_of(sepsis_icd10_codes))
)
first_bsi_in_interval = bsi_in_interval.sort_by(
    apcs.admission_date, apcs.apcs_ident
).first_for_patient()

resistant_bsi_in_interval = bsi_in_interval.where(
    apcs.all_diagnoses.contains_any_of(amr_icd10_codes)
)
first_resistant_bsi_in_interval = resistant_bsi_in_interval.sort_by(
    apcs.admission_date, apcs.apcs_ident
).first_for_patient()

prior_bsi = (
    apcs.where(apcs.admission_date.is_before(INTERVAL.start_date))
    .where(apcs.all_diagnoses.contains_any_of(sepsis_icd10_codes))
    .exists_for_patient()
)
first_recorded_population = registered_population & ~prior_bsi


monthly_bsi = first_bsi_in_interval.exists_for_patient()
monthly_resistant_bsi = first_resistant_bsi_in_interval.exists_for_patient()
first_recorded_bsi = monthly_bsi & ~prior_bsi
first_recorded_resistant_bsi = (
    first_recorded_bsi
    & first_bsi_in_interval.all_diagnoses.contains_any_of(amr_icd10_codes)
)

monthly_bsi_acquisition = classify_bsi_acquisition(first_bsi_in_interval)
monthly_resistant_acquisition = classify_bsi_acquisition(
    first_resistant_bsi_in_interval
)
first_recorded_acquisition = classify_bsi_acquisition(first_bsi_in_interval)


def define_three_acquisition_measures(
    stem,
    numerator,
    acquisition,
    denominator,
):
    measures.define_measure(
        name=f"{stem}_all",
        numerator=numerator,
        denominator=denominator,
        group_by=age_groups,
        intervals=intervals,
    )
    measures.define_measure(
        name=f"{stem}_all_imd",
        numerator=numerator,
        denominator=denominator,
        group_by=age_imd_groups,
        intervals=intervals,
    )
    measures.define_measure(
        name=f"{stem}_ca",
        numerator=numerator & (acquisition == "CA"),
        denominator=denominator,
        group_by=age_groups,
        intervals=intervals,
    )
    measures.define_measure(
        name=f"{stem}_ha",
        numerator=numerator & (acquisition == "HA"),
        denominator=denominator,
        group_by=age_groups,
        intervals=intervals,
    )


define_three_acquisition_measures(
    "monthly_unique_bsi",
    monthly_bsi,
    monthly_bsi_acquisition,
    registered_population,
)
define_three_acquisition_measures(
    "monthly_unique_resistant_bsi",
    monthly_resistant_bsi,
    monthly_resistant_acquisition,
    registered_population,
)
define_three_acquisition_measures(
    "first_recorded_bsi",
    first_recorded_bsi,
    first_recorded_acquisition,
    first_recorded_population,
)
define_three_acquisition_measures(
    "first_recorded_resistant_bsi",
    first_recorded_resistant_bsi,
    first_recorded_acquisition,
    first_recorded_population,
)
