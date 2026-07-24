######################################################################
# IDAIRE-BSI: community-acquired and hospital-acquired classification
#
# APCS is spell-level and does not contain a specimen or infection-onset
# date. The classification therefore uses admission timing, admission
# method, and diagnosis position in a fixed priority order that assigns
# every qualifying BSI spell to exactly one category.
######################################################################

from ehrql import case, days, when
from ehrql.tables.tpp import apcs

from analysis.codelists import sepsis_icd10_codes


TRANSFER_ADMISSION_METHODS = ["2B", "81"]
EMERGENCY_NON_TRANSFER_METHODS = [
    "21",
    "22",
    "23",
    "24",
    "25",
    "28",
    "2A",
    "2D",
]
ELECTIVE_ADMISSION_METHODS = ["11", "12", "13"]


def has_other_admission_in_lookback_window(index_spell):
    """Any separate APCS spell overlapping index date minus 2 days to index."""
    # The index spell itself always intersects this window. A count of 2
    # or more therefore establishes that a separate spell also intersects
    # it, without relying on cross-frame comparison of APCS identifiers.
    intersecting_spells = apcs.where(
        apcs.discharge_date.is_on_or_between(
            index_spell.admission_date - days(2),
            index_spell.admission_date,
        )
        | apcs.admission_date.is_on_or_between(
            index_spell.admission_date - days(2),
            index_spell.admission_date,
        )
        | (
            apcs.admission_date.is_before(
                index_spell.admission_date - days(2)
            )
            & (
                apcs.discharge_date.is_on_or_after(
                    index_spell.admission_date
                )
                | apcs.discharge_date.is_null()
            )
        )
    )
    return intersecting_spells.count_for_patient() >= 2


def bsi_in_primary_diagnosis(index_spell):
    return index_spell.primary_diagnosis.is_in(sepsis_icd10_codes)


def admission_method_group(index_spell):
    return case(
        when(index_spell.admission_method.is_in(TRANSFER_ADMISSION_METHODS)).then(
            "transfer"
        ),
        when(
            index_spell.admission_method.is_in(
                EMERGENCY_NON_TRANSFER_METHODS
            )
        ).then("emergency_non_transfer"),
        when(index_spell.admission_method.is_in(ELECTIVE_ADMISSION_METHODS)).then(
            "elective"
        ),
        otherwise="other_or_missing",
    )


def classify_bsi_acquisition(index_spell):
    recent_or_overlapping = has_other_admission_in_lookback_window(index_spell)
    primary = bsi_in_primary_diagnosis(index_spell)
    transfer = index_spell.admission_method.is_in(TRANSFER_ADMISSION_METHODS)
    emergency = index_spell.admission_method.is_in(
        EMERGENCY_NON_TRANSFER_METHODS
    )
    elective = index_spell.admission_method.is_in(
        ELECTIVE_ADMISSION_METHODS
    )

    return case(
        when(recent_or_overlapping).then("HA"),
        when(transfer).then("HA"),
        when(emergency).then("CA"),
        when(elective & primary).then("CA"),
        when(elective & ~primary).then("HA"),
        when(primary).then("CA"),
        otherwise="HA",
    )


def acquisition_basis(index_spell):
    recent_or_overlapping = has_other_admission_in_lookback_window(index_spell)
    primary = bsi_in_primary_diagnosis(index_spell)
    transfer = index_spell.admission_method.is_in(TRANSFER_ADMISSION_METHODS)
    emergency = index_spell.admission_method.is_in(
        EMERGENCY_NON_TRANSFER_METHODS
    )
    elective = index_spell.admission_method.is_in(
        ELECTIVE_ADMISSION_METHODS
    )

    return case(
        when(recent_or_overlapping).then("other_admission_within_2d_or_overlapping"),
        when(transfer).then("transfer_admission"),
        when(emergency).then("emergency_non_transfer"),
        when(elective & primary).then("elective_primary_bsi"),
        when(elective & ~primary).then("elective_non_primary_bsi"),
        when(primary).then("other_method_primary_bsi"),
        otherwise="other_method_non_primary_bsi",
    )
