from __future__ import annotations

from fractions import Fraction

from theory_preflight.rule_reversal_local_certificate.src.certification import (
    ANCHOR_FROM_PREVIOUS_STAGE,
    INTERIOR_ANCHOR,
    LOCAL_BOX,
    reconstruct_anchor,
    state_partition_slacks,
)
from theory_preflight.rule_reversal_local_certificate.src.corrected_numeric import direct_expected_operating_costs
from theory_preflight.rule_reversal_local_certificate.src.exact_closed_forms import (
    full_service_cost,
    priority_unit_2_common_cost,
    unpooled_private_cost,
)
from theory_preflight.rule_reversal_local_certificate.src.models import ParameterPoint
from theory_preflight.rule_reversal_local_certificate.src.unimodal import eta_bar_from_margin, triangular_uniform_tv


def test_corrected_previous_anchor_classification():
    diag = reconstruct_anchor(ANCHOR_FROM_PREVIOUS_STAGE)
    assert diag.equilibria == {
        "proportional": ["CC"],
        "priority": ["CL"],
        "pooled": ["CC"],
        "unpooled": ["CC"],
    }
    assert diag.planners["pooled"] == ["CL", "LC"]


def test_interior_anchor_classification():
    diag = reconstruct_anchor(INTERIOR_ANCHOR)
    assert diag.equilibria == {
        "proportional": ["CC"],
        "priority": ["CL"],
        "pooled": ["CC"],
        "unpooled": ["CC"],
    }
    assert diag.planners["proportional"] == ["CC"]
    assert diag.planners["priority"] == ["CL"]
    assert diag.planners["pooled"] == ["CL", "LC"]
    assert diag.planners["unpooled"] == ["CC"]


def test_closed_form_crosschecks():
    p = INTERIOR_ANCHOR
    a_c = p.a_common
    unpooled_numeric = direct_expected_operating_costs("unpooled", p, "CC", n_common=120, n_independent=60)[0]
    assert abs(float(unpooled_private_cost(a_c, p.K)) - unpooled_numeric) < 1e-6
    priority_unit1_numeric = direct_expected_operating_costs("priority", p, "CC", n_common=120, n_independent=60)[0]
    assert abs(float(full_service_cost(a_c, p.gamma)) - priority_unit1_numeric) < 5e-6
    pure_common = ParameterPoint(
        a=p.a,
        gamma=p.gamma,
        kappa=p.kappa,
        K=p.K,
        lambda_cc=Fraction(1, 1),
        lambda_d=p.lambda_d,
        delta=p.delta,
    )
    priority_unit2_numeric = direct_expected_operating_costs("priority", pure_common, "CC", n_common=120, n_independent=60)[1]
    assert abs(float(priority_unit_2_common_cost(a_c, a_c, p.K)) - priority_unit2_numeric) < 5e-4


def test_positive_state_partition_slacks_and_box_volume():
    slacks = state_partition_slacks(INTERIOR_ANCHOR)
    assert all(value > 0 for value in slacks.values())
    assert LOCAL_BOX.volume > 0
    assert LOCAL_BOX.gamma_L > 0
    assert LOCAL_BOX.d_L > 0
    assert LOCAL_BOX.c_U < 1


def test_unimodal_margin_radius_is_positive():
    assert triangular_uniform_tv() == Fraction(1, 4)
    assert eta_bar_from_margin(Fraction(1, 4000)) == Fraction(1, 1000)
