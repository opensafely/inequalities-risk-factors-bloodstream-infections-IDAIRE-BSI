######################################################################
# IDAIRE-BSI Study — Measures Definition
#
# Calculates monthly BSI and resistant BSI rates per registered
# population, using the OpenSAFELY measures framework.
#
# Denominator: all patients registered >= 1 year at INTERVAL start,
#              alive, aged 0-110.
# Numerator:   patients with a BSI admission during the INTERVAL.
#
# Grouped by: IMD quintile, region, age band, sex.
#
# Study period: Jan 2017 to Dec 2025 (monthly intervals).
######################################################################

from ehrql import INTERVAL, Measures, months, years, minimum_of
from ehrql.tables.tpp import (
    patients,
    practice_registrations,
    addresses,
    apcs,
    ons_deaths,
)

import datetime

from analysis.codelists import sepsis_icd10_codes, amr_icd10_codes


# =====================================================================
# MEASURES
# =====================================================================
measures = Measures()
measures.configure_dummy_data(population_size=5000)

start_date = datetime.date(2017, 1, 1)
# 9 years × 12 months = 108 monthly intervals (Jan 2017 – Dec 2025)
n_intervals = 108

# --- Denominator: registered >= 1yr, alive ---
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

# Use earliest of GP and ONS death date for eligibility. `minimum_of`
# ignores nulls unless all inputs are null.
_death_date = minimum_of(patients.date_of_death, ons_deaths.date)
is_alive = (
    _death_date.is_after(INTERVAL.start_date)
    | _death_date.is_null()
)

_age = patients.age_on(INTERVAL.start_date)
is_adult = (_age >= 0) & (_age <= 110)

denominator = registered_1yr & is_alive & is_adult

# --- Numerator: BSI admission during INTERVAL ---
has_bsi_in_interval = (
    apcs.where(
        apcs.admission_date.is_during(INTERVAL)
    )
    .where(
        apcs.all_diagnoses.contains_any_of(sepsis_icd10_codes)
    )
    .exists_for_patient()
)

# Resistant BSI in INTERVAL
has_resistant_bsi_in_interval = (
    apcs.where(
        apcs.admission_date.is_during(INTERVAL)
    )
    .where(
        apcs.all_diagnoses.contains_any_of(sepsis_icd10_codes)
    )
    .where(
        apcs.all_diagnoses.contains_any_of(amr_icd10_codes)
    )
    .exists_for_patient()
)

# --- Grouping variables ---
imd_quintile = addresses.for_patient_on(INTERVAL.start_date).imd_quintile

region = practice_registrations.for_patient_on(
    INTERVAL.start_date
).practice_nuts1_region_name

age = patients.age_on(INTERVAL.start_date)
from ehrql import case, when
age_band = case(
    when(age < 18).then("0-17"),
    when(age < 40).then("18-39"),
    when(age < 60).then("40-59"),
    when(age < 70).then("60-69"),
    when(age < 80).then("70-79"),
    when(age >= 80).then("80+"),
    otherwise="missing",
)

sex = patients.sex


# =====================================================================
# DEFINE MEASURES
# =====================================================================

intervals = months(n_intervals).starting_on(start_date)

# Overall BSI rate
measures.define_measure(
    name="bsi_rate",
    numerator=has_bsi_in_interval,
    denominator=denominator,
    intervals=intervals,
)

# Resistant BSI rate
measures.define_measure(
    name="resistant_bsi_rate",
    numerator=has_resistant_bsi_in_interval,
    denominator=denominator,
    intervals=intervals,
)

# BSI rate by IMD
measures.define_measure(
    name="bsi_rate_by_imd",
    numerator=has_bsi_in_interval,
    denominator=denominator,
    group_by={"imd_quintile": imd_quintile},
    intervals=intervals,
)

# Resistant BSI rate by IMD
measures.define_measure(
    name="resistant_bsi_rate_by_imd",
    numerator=has_resistant_bsi_in_interval,
    denominator=denominator,
    group_by={"imd_quintile": imd_quintile},
    intervals=intervals,
)

# BSI rate by region
measures.define_measure(
    name="bsi_rate_by_region",
    numerator=has_bsi_in_interval,
    denominator=denominator,
    group_by={"region": region},
    intervals=intervals,
)

# BSI rate by age band
measures.define_measure(
    name="bsi_rate_by_age",
    numerator=has_bsi_in_interval,
    denominator=denominator,
    group_by={"age_band": age_band},
    intervals=intervals,
)

# BSI rate by sex
measures.define_measure(
    name="bsi_rate_by_sex",
    numerator=has_bsi_in_interval,
    denominator=denominator,
    group_by={"sex": sex},
    intervals=intervals,
)

# Resistant BSI rate by region (for by-factor ITS panels)
measures.define_measure(
    name="resistant_bsi_rate_by_region",
    numerator=has_resistant_bsi_in_interval,
    denominator=denominator,
    group_by={"region": region},
    intervals=intervals,
)

# Resistant BSI rate by age band (for by-factor ITS panels)
measures.define_measure(
    name="resistant_bsi_rate_by_age",
    numerator=has_resistant_bsi_in_interval,
    denominator=denominator,
    group_by={"age_band": age_band},
    intervals=intervals,
)

# Resistant BSI rate by sex (for by-factor ITS panels)
measures.define_measure(
    name="resistant_bsi_rate_by_sex",
    numerator=has_resistant_bsi_in_interval,
    denominator=denominator,
    group_by={"sex": sex},
    intervals=intervals,
)
