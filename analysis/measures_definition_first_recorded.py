######################################################################
# IDAIRE-BSI: first-recorded BSI monthly measures
#
# This is a separate sensitivity analysis and does not alter the existing
# recurrent-burden measures. A patient contributes a first-recorded event
# only if no qualifying BSI is present in the available APCS history before
# the start of that month. The denominator applies the same prior-BSI
# exclusion, so it represents the registered population still at risk.
#
# "First recorded" is used deliberately. APCS is not a lifetime clinical
# record, so these measures cannot establish a person's lifetime first BSI.
######################################################################

import datetime

from ehrql import INTERVAL, Measures, months, years, minimum_of
from ehrql.tables.tpp import (
    addresses,
    apcs,
    ons_deaths,
    patients,
    practice_registrations,
)

from analysis.codelists import amr_icd10_codes, sepsis_icd10_codes


measures = Measures()
measures.configure_dummy_data(population_size=5000)

start_date = datetime.date(2017, 1, 1)
n_intervals = 108
intervals = months(n_intervals).starting_on(start_date)


# Registered for at least one year and alive at the start of each month.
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
is_alive = death_date.is_after(INTERVAL.start_date) | death_date.is_null()
age = patients.age_on(INTERVAL.start_date)
valid_age = (age >= 0) & (age <= 110)


# Any BSI before the current interval removes the patient from the risk set.
# No lower date bound is imposed, so all APCS history visible to the backend
# is used as lookback.
prior_bsi = (
    apcs.where(apcs.admission_date.is_before(INTERVAL.start_date))
    .where(apcs.all_diagnoses.contains_any_of(sepsis_icd10_codes))
    .exists_for_patient()
)

at_risk = registered_1yr & is_alive & valid_age & ~prior_bsi


# Identify the first qualifying BSI spell within the current month. The AMR
# flag is taken from that spell itself. This prevents a later resistant spell
# in the same month from being misclassified as the first BSI.
bsi_in_interval = (
    apcs.where(apcs.admission_date.is_during(INTERVAL))
    .where(apcs.all_diagnoses.contains_any_of(sepsis_icd10_codes))
)
first_bsi_in_interval = (
    bsi_in_interval.sort_by(apcs.admission_date).first_for_patient()
)

has_first_recorded_bsi = first_bsi_in_interval.exists_for_patient() & ~prior_bsi
has_first_recorded_resistant_bsi = (
    has_first_recorded_bsi
    & first_bsi_in_interval.all_diagnoses.contains_any_of(amr_icd10_codes)
)


imd_quintile = addresses.for_patient_on(INTERVAL.start_date).imd_quintile


measures.define_measure(
    name="first_recorded_bsi_rate",
    numerator=has_first_recorded_bsi,
    denominator=at_risk,
    intervals=intervals,
)

measures.define_measure(
    name="first_recorded_resistant_bsi_rate",
    numerator=has_first_recorded_resistant_bsi,
    denominator=at_risk,
    intervals=intervals,
)

measures.define_measure(
    name="first_recorded_bsi_rate_by_imd",
    numerator=has_first_recorded_bsi,
    denominator=at_risk,
    group_by={"imd_quintile": imd_quintile},
    intervals=intervals,
)

measures.define_measure(
    name="first_recorded_resistant_bsi_rate_by_imd",
    numerator=has_first_recorded_resistant_bsi,
    denominator=at_risk,
    group_by={"imd_quintile": imd_quintile},
    intervals=intervals,
)
