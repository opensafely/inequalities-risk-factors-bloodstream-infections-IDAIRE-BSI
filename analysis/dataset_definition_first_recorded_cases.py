######################################################################
# IDAIRE-BSI: exact first-recorded BSI cases for incidence analyses
#
# The established case dataset identifies the first qualifying BSI from
# 1 January 2017 onwards. This second-pass action removes patients with
# an earlier qualifying BSI anywhere in APCS history available to the
# backend. It does not change the matched case-control cohort.
#
# Patient-level output remains inside the SDE. The downstream R action
# aggregates exact numerators before applying disclosure control.
######################################################################

import datetime

from ehrql import create_dataset, table_from_file
from ehrql.tables.tpp import apcs

from analysis.codelists import sepsis_icd10_codes


established_cases = table_from_file(
    "output/dataset.csv.gz",
    columns={
        "index_date": datetime.date,
        "age": int,
        "sex": str,
        "imd_quintile": str,
        "bsi_acquisition": str,
        "has_amr": bool,
    },
)

prior_bsi = (
    apcs.where(apcs.admission_date.is_before(established_cases.index_date))
    .where(apcs.all_diagnoses.contains_any_of(sepsis_icd10_codes))
    .exists_for_patient()
)

dataset = create_dataset()
dataset.configure_dummy_data(population_size=1000)
dataset.define_population(established_cases.exists_for_patient() & ~prior_bsi)

dataset.index_date = established_cases.index_date
dataset.age = established_cases.age
dataset.sex = established_cases.sex
dataset.imd_quintile = established_cases.imd_quintile
dataset.bsi_acquisition = established_cases.bsi_acquisition
dataset.has_amr = established_cases.has_amr
