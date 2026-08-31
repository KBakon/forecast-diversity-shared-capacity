from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction

from theory_preflight.rule_reversal_local_certificate.src.corrected_numeric import (
    classify_equilibria,
    planner_margins,
    total_costs_by_profile,
    unilateral_margins,
)
from theory_preflight.rule_reversal_local_certificate.src.interval_certificate import (
    all_profile_cost_intervals,
    margin_bounds,
    planner_margin_bounds,
)
from theory_preflight.rule_reversal_local_certificate.src.models import ParameterBox, ParameterPoint, RULES


ANCHOR_FROM_PREVIOUS_STAGE = ParameterPoint(
    a=Fraction(3, 20),
    gamma=Fraction(0, 1),
    kappa=Fraction(3, 500),
    K=Fraction(367, 200),
    lambda_cc=Fraction(9, 10),
    lambda_d=Fraction(1, 10),
    delta=Fraction(1, 100),
)


INTERIOR_ANCHOR = ParameterPoint(
    a=Fraction(3, 20),
    gamma=Fraction(1, 200),
    kappa=Fraction(13, 2000),
    K=Fraction(1837, 1000),
    lambda_cc=Fraction(9, 10),
    lambda_d=Fraction(1, 10),
    delta=Fraction(1, 100),
)


LOCAL_BOX = ParameterBox(
    a_L=Fraction(1499, 10000),
    a_U=Fraction(1501, 10000),
    gamma_L=Fraction(1, 250),
    gamma_U=Fraction(1, 200),
    kappa_L=Fraction(129, 20000),
    kappa_U=Fraction(131, 20000),
    K_L=Fraction(18369, 10000),
    K_U=Fraction(18371, 10000),
    c_L=Fraction(899, 1000),
    c_U=Fraction(901, 1000),
    d_L=Fraction(99, 1000),
    d_U=Fraction(101, 1000),
    delta_L=Fraction(9, 1000),
    delta_U=Fraction(11, 1000),
)


@dataclass(frozen=True)
class AnchorDiagnostics:
    point: ParameterPoint
    equilibria: dict
    planners: dict
    unilateral: dict
    planner_margins: dict
    costs: dict


def reconstruct_anchor(point: ParameterPoint) -> AnchorDiagnostics:
    costs = total_costs_by_profile(point)
    equilibria, planners = classify_equilibria(costs)
    return AnchorDiagnostics(
        point=point,
        equilibria=equilibria,
        planners=planners,
        unilateral=unilateral_margins(costs),
        planner_margins=planner_margins(costs),
        costs=costs,
    )


def state_partition_slacks(point: ParameterPoint):
    a_c = point.a_common
    m = Fraction(2, 1) - point.K
    t = point.K / 2 - 1
    return {
        "priority_unit1_full_local": point.K - (1 + point.a),
        "priority_unit1_full_common": point.K - (1 + a_c),
        "reservation_inside_local_support": point.a + t,
        "reservation_inside_common_support": a_c + t,
        "pooled_shortage_is_below_one_local": m - point.a,
        "pooled_shortage_is_below_one_common": m - a_c,
        "proportional_shortage_boundary_inside_CL": point.a + a_c - m,
        "proportional_shortage_boundary_inside_LL": 2 * point.a - m,
        "positive_dependence_gap": point.lambda_cc - point.lambda_d,
        "positive_accuracy_advantage": point.delta,
    }


def certify_local_box():
    cost_intervals = all_profile_cost_intervals(LOCAL_BOX)
    br_bounds = margin_bounds(cost_intervals)
    pl_bounds = planner_margin_bounds(cost_intervals)
    return cost_intervals, br_bounds, pl_bounds

