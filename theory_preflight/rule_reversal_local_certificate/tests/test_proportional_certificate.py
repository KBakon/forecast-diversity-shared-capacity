from __future__ import annotations

from theory_preflight.rule_reversal_local_certificate.src.certification import INTERIOR_ANCHOR, reconstruct_anchor
from theory_preflight.rule_reversal_local_certificate.src.corrected_numeric import total_costs_by_profile
from theory_preflight.rule_reversal_local_certificate.src.models import ParameterPoint
from theory_preflight.rule_reversal_local_certificate.src.proportional_exact import (
    FINAL_BOX,
    affine_endpoint_choices,
    cl_lc_symmetry_statement,
    coefficient_intervals,
    common_branch_cost,
    final_scales,
    partition_slack_intervals,
    symbolic_gap_intervals,
)
from theory_preflight.rule_reversal_local_certificate.src.proportional_validated import (
    validated_independent_gap_cl,
    validated_independent_gap_ll,
)


def test_proportional_cl_lc_symmetry_statement_and_anchor_values():
    assert "J_S^P(CL) = J_S^P(LC)" in cl_lc_symmetry_statement()
    costs = total_costs_by_profile(INTERIOR_ANCHOR, n_common=120, n_independent=60)["proportional"]
    assert abs(costs["CL"].system_total - costs["LC"].system_total) < 1e-10


def test_affine_coefficient_signs_and_endpoint_choices():
    coeffs = coefficient_intervals()
    assert coeffs["gcl_kappa"].a > 0
    assert coeffs["gll_kappa"].a > 0
    assert coeffs["gcl_gamma"].a > 0
    assert coeffs["gll_gamma"].a > 0
    assert coeffs["gcl_lambda_d"].a > 0
    assert coeffs["gll_lambda_d"].a > 0
    assert coeffs["gcl_lambda_cc"].b < 0
    assert coeffs["gll_lambda_cc"].b < 0
    choices = affine_endpoint_choices(FINAL_BOX)
    assert choices["gamma_choice"] == FINAL_BOX.gamma_L
    assert choices["lambda_d_choice"] == FINAL_BOX.d_L
    assert choices["lambda_cc_choice"] == FINAL_BOX.c_U


def test_partition_invariance_slacks_positive():
    slacks = partition_slack_intervals()
    for value in slacks.values():
        assert value.a > 0


def test_symbolic_and_validated_enclosures_overlap_and_are_positive():
    symbolic = symbolic_gap_intervals()
    validated_cl = validated_independent_gap_cl()
    validated_ll = validated_independent_gap_ll()
    assert symbolic["G_CL"].a > 0
    assert symbolic["G_LL"].a > 0
    assert validated_cl.lower > 0
    assert validated_ll.lower > 0
    assert symbolic["G_CL"].a <= validated_cl.upper
    assert validated_cl.lower <= symbolic["G_CL"].b
    assert symbolic["G_LL"].a <= validated_ll.upper
    assert validated_ll.lower <= symbolic["G_LL"].b


def test_common_branch_formula_matches_direct_common_case():
    pure_common = ParameterPoint(
        a=INTERIOR_ANCHOR.a,
        gamma=INTERIOR_ANCHOR.gamma,
        kappa=INTERIOR_ANCHOR.kappa,
        K=INTERIOR_ANCHOR.K,
        lambda_cc=1,
        lambda_d=INTERIOR_ANCHOR.lambda_d,
        delta=INTERIOR_ANCHOR.delta,
    )
    costs = total_costs_by_profile(pure_common, n_common=120, n_independent=60)["proportional"]["CC"]
    s_c = pure_common.a_common
    m = 2 - pure_common.K
    exact = common_branch_cost(float(s_c), float(s_c), float(m))
    assert abs(float(costs.system_total) - float(exact)) < 5e-4


def test_priority_planner_tie_removed():
    diag = reconstruct_anchor(INTERIOR_ANCHOR)
    assert diag.planners["priority"] == ["CL"]

