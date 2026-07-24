######################################################################
# Codelists used only by the full risk-factor forest sensitivity analysis.
#
# These are kept separate from analysis/codelists.py so the established
# primary pipeline remains unchanged.
######################################################################

from ehrql import codelist_from_csv


# SNOMED CT codelists
bmi_codes = codelist_from_csv(
    "codelists/nhsd-primary-care-domain-refsets-bmi_cod.csv",
    column="code",
)

depression_codes = codelist_from_csv(
    "codelists/nhsd-primary-care-domain-refsets-depr_cod.csv",
    column="code",
)

falls_codes = codelist_from_csv(
    "codelists/nhsd-primary-care-domain-refsets-falls_cod.csv",
    column="code",
)

multiple_sclerosis_codes = codelist_from_csv(
    "codelists/nhsd-primary-care-domain-refsets-ms_cod.csv",
    column="code",
)

peptic_ulcer_codes = codelist_from_csv(
    "codelists/nhsd-primary-care-domain-refsets-pepticulcer_cod.csv",
    column="code",
)

anxiety_codes = codelist_from_csv(
    "codelists/opensafely-anxiety-disorders.csv",
    column="code",
)

dyslipidaemia_codes = codelist_from_csv(
    "codelists/opensafely-dyslipidemia.csv",
    column="code",
)

breathlessness_codes = codelist_from_csv(
    "codelists/opensafely-symptoms-breathlessness-new.csv",
    column="code",
)

dizziness_codes = codelist_from_csv(
    "codelists/opensafely-symptoms-dizzy.csv",
    column="code",
)

sleep_disturbance_codes = codelist_from_csv(
    "codelists/opensafely-symptoms-sleep-disturbance.csv",
    column="code",
)

visual_disturbance_codes = codelist_from_csv(
    "codelists/opensafely-symptoms-visual-disturbance.csv",
    column="code",
)

weight_loss_codes = codelist_from_csv(
    "codelists/opensafely-symptoms-weight-loss-and-reduced-appetite.csv",
    column="code",
)

incontinence_codes = codelist_from_csv(
    "codelists/user-tom-nichols-qt-incontinence.csv",
    column="code",
)

poor_mobility_codes = codelist_from_csv(
    "codelists/user-tom-nichols-qt-poor-mobility-or-housebound.csv",
    column="code",
)


# CTV3 codelists
fragility_codes_ctv3 = codelist_from_csv(
    "codelists/opensafely-fragility.csv",
    column="CTV3Code",
)

osteoarthritis_codes_ctv3 = codelist_from_csv(
    "codelists/opensafely-osteoarthritis.csv",
    column="CTV3ID",
)

psoriasis_codes_ctv3 = codelist_from_csv(
    "codelists/opensafely-psoriasis.csv",
    column="code",
)
