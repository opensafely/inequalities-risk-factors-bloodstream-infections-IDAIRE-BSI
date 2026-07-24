######################################################################
# IDAIRE-BSI: additional full-forest variables for matched controls
#
# This second-pass definition is anchored to each control's inherited
# case index date from dataset_definition_controls_inherited.py. It adds
# only variables that are absent from the established matched dataset.
######################################################################

import datetime

from ehrql import create_dataset, table_from_file

from analysis.full_factor_variables import (
    get_latest_bmi,
    has_activity_limitation,
    has_anaemia,
    has_anorexia_or_bulimia,
    has_anxiety,
    has_arthritis,
    has_autoimmune_disease,
    has_chronic_sinusitis,
    has_depression,
    has_diverticular_disease,
    has_dizziness,
    has_dvt,
    has_dyspnoea,
    has_falls,
    has_foot_problems,
    has_fragility_fracture,
    has_heart_valve_disease,
    has_hemiplegia,
    has_hyperlipidaemia,
    has_hypotension_or_syncope,
    has_memory_or_cognitive_problems,
    has_mobility_or_transfer_problems,
    has_multiple_sclerosis,
    has_pancreatitis,
    has_peptic_ulcer,
    has_prostate_disorder,
    has_psoriasis_or_eczema,
    has_skin_ulcer,
    has_sleep_disturbance,
    has_social_vulnerability,
    has_thyroid_disease,
    has_urinary_incontinence,
    has_visual_impairment,
    has_weight_loss_or_anorexia,
)


established_controls = table_from_file(
    "output/dataset_controls_inherited.csv.gz",
    columns={
        "set_id": int,
        "index_date": datetime.date,
    },
)
index_date = established_controls.index_date

dataset = create_dataset()
dataset.configure_dummy_data(population_size=2000)
dataset.define_population(established_controls.exists_for_patient())

dataset.set_id = established_controls.set_id
dataset.index_date = index_date
dataset.bmi = get_latest_bmi(index_date)
dataset.activity_limitation = has_activity_limitation(index_date)
dataset.anaemia = has_anaemia(index_date)
dataset.anorexia_bulimia = has_anorexia_or_bulimia(index_date)
dataset.anxiety = has_anxiety(index_date)
dataset.arthritis = has_arthritis(index_date)
dataset.autoimmune_disease = has_autoimmune_disease(index_date)
dataset.chronic_sinusitis = has_chronic_sinusitis(index_date)
dataset.depression = has_depression(index_date)
dataset.diverticular_disease = has_diverticular_disease(index_date)
dataset.dizziness = has_dizziness(index_date)
dataset.dvt = has_dvt(index_date)
dataset.dyspnoea = has_dyspnoea(index_date)
dataset.falls = has_falls(index_date)
dataset.foot_problems = has_foot_problems(index_date)
dataset.fragility_fracture = has_fragility_fracture(index_date)
dataset.heart_valve_disease = has_heart_valve_disease(index_date)
dataset.hemiplegia = has_hemiplegia(index_date)
dataset.hyperlipidaemia = has_hyperlipidaemia(index_date)
dataset.hypotension_syncope = has_hypotension_or_syncope(index_date)
dataset.memory_cognitive_problems = has_memory_or_cognitive_problems(index_date)
dataset.mobility_transfer_problems = has_mobility_or_transfer_problems(index_date)
dataset.multiple_sclerosis = has_multiple_sclerosis(index_date)
dataset.pancreatitis = has_pancreatitis(index_date)
dataset.peptic_ulcer = has_peptic_ulcer(index_date)
dataset.prostate_disorder = has_prostate_disorder(index_date)
dataset.psoriasis_eczema = has_psoriasis_or_eczema(index_date)
dataset.skin_ulcer = has_skin_ulcer(index_date)
dataset.sleep_disturbance = has_sleep_disturbance(index_date)
dataset.social_vulnerability = has_social_vulnerability(index_date)
dataset.thyroid_disease = has_thyroid_disease(index_date)
dataset.urinary_incontinence = has_urinary_incontinence(index_date)
dataset.visual_impairment = has_visual_impairment(index_date)
dataset.weight_loss_anorexia = has_weight_loss_or_anorexia(index_date)
