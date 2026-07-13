######################################################################
# IDAIRE-BSI Study — General-practice contact frequency (cohort side)
#
# Additional analysis agreed at the July 2026 team meeting. A NEW
# variable (attended GP contacts before index) mapped back onto the
# EXISTING cohort WITHOUT re-running case-control matching.
#
# This extraction reads the already-generated bloodstream infection
# cohort (`output/dataset.csv.gz`, one row per BSI patient with the
# case index_date) via `table_from_file`, and extracts only the two
# contact-count columns at each patient's index date. Because it reads
# the existing cohort file and does not modify dataset_definition.py,
# neither generate_dataset nor the matching chain is re-run; the new
# column is joined back in R by patient_id.
#
# The matched controls' contact counts are extracted in the inherited
# controls pass (dataset_definition_controls_inherited.py).
#
# Output: `output/dataset_contact_cohort.csv.gz`
#         (one row per BSI patient: patient_id, gp_contact_12m,
#          gp_contact_6m, gp_contact_cat)
######################################################################

import datetime

from ehrql import create_dataset, table_from_file, claim_permissions
from analysis.variable_lib import (
    get_attended_gp_contacts,
    get_gp_contact_cat,
)

# The appointments table requires a permission claim (same mechanism as
# sgss_covid_all_tests). This lets the code run against dummy data; the
# project must also hold the permission on the real backend to run for
# real (flagged with the OpenSAFELY team, per the July 2026 meeting).
claim_permissions("appointments")

# Driver frame: the existing BSI cohort with its case index dates.
cohort = table_from_file(
    "output/dataset.csv.gz",
    columns={"index_date": datetime.date},
)
index_date = cohort.index_date

dataset = create_dataset()
dataset.configure_dummy_data(population_size=2000)
dataset.define_population(cohort.exists_for_patient())

dataset.index_date     = index_date
dataset.gp_contact_12m = get_attended_gp_contacts(index_date, 12)
dataset.gp_contact_6m  = get_attended_gp_contacts(index_date, 6)
dataset.gp_contact_cat = get_gp_contact_cat(index_date, 12)
