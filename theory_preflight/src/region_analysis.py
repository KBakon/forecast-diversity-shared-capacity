from __future__ import annotations

from fractions import Fraction

import sympy as sp

from theory_preflight.src.primitives import ARCHITECTURE_PROFILES, ModelParameters, a, gamma, kappa, K
from theory_preflight.src.state_enumeration import expected_private_costs_from_enumeration


def pooled_wedge_region() -> dict[str, object]:
    lower = sp.simplify((K - 2 + 2 * a) / 8)
    upper = sp.simplify((K - 2 + 2 * a) / 4)
    return {
        "name": "pooled interior-slack wedge",
        "rule": "pooled",
        "assumptions": [
            sp.StrictGreaterThan(a, 0),
            sp.StrictLessThan(a, 1),
            sp.StrictGreaterThan(gamma, 0),
            sp.StrictGreaterThan(K, 2 * (1 - a)),
            sp.StrictLessThan(K, 2 - a),
            sp.StrictGreaterThan(kappa, lower),
            sp.StrictLessThan(kappa, upper),
        ],
        "derived_thresholds": {
            "private_threshold": lower,
            "planner_threshold": upper,
        },
    }


def pooled_wedge_witness() -> ModelParameters:
    return ModelParameters(
        demand=sp.Integer(1),
        error_magnitude=sp.Rational(2, 5),
        shortage_cost=sp.Integer(1),
        holding_cost=sp.Rational(1, 10),
        local_cost=sp.Rational(1, 20),
        capacity=sp.Rational(3, 2),
    )


def allocation_reversal_region() -> dict[str, object]:
    lower = sp.simplify((a * (2 - K) - gamma * (K * (1 + a) - 2)) / 8)
    upper = sp.simplify((K - 2 + 2 * a) / 8)
    return {
        "name": "allocation-rule reversal",
        "assumptions": [
            sp.StrictGreaterThan(a, 0),
            sp.StrictLessThan(a, 1),
            sp.StrictGreaterThan(gamma, 0),
            sp.StrictGreaterThan(K, sp.Rational(2, 1) / (1 + a)),
            sp.StrictLessThan(K, 2 - a),
            sp.StrictGreaterThan(kappa, lower),
            sp.StrictLessThan(kappa, upper),
        ],
        "derived_thresholds": {
            "proportional_CC_threshold": lower,
            "pooled_diversity_threshold": upper,
            "priority_CL_threshold": sp.simplify((K - 2 + 2 * a) / 4),
        },
    }


def allocation_reversal_witness() -> ModelParameters:
    return ModelParameters(
        demand=sp.Integer(1),
        error_magnitude=sp.Rational(1, 10),
        shortage_cost=sp.Integer(1),
        holding_cost=sp.Rational(1, 20),
        local_cost=sp.Rational(3, 1000),
        capacity=sp.Rational(73, 40),
    )


def substitution_map(params: ModelParameters) -> dict[sp.Symbol, sp.Expr]:
    return {
        a: params.error_magnitude,
        gamma: params.holding_cost,
        kappa: params.local_cost,
        K: params.capacity,
    }


def inequality_slacks(assumptions: list[sp.Rel], params: ModelParameters) -> list[tuple[str, sp.Expr]]:
    subs = substitution_map(params)
    slacks: list[tuple[str, sp.Expr]] = []
    for relation in assumptions:
        if relation is True or relation == True:
            continue
        if isinstance(relation, sp.StrictGreaterThan):
            value = sp.simplify(relation.lhs.subs(subs) - relation.rhs.subs(subs))
        elif isinstance(relation, sp.StrictLessThan):
            value = sp.simplify(relation.rhs.subs(subs) - relation.lhs.subs(subs))
        else:
            raise TypeError(f"Unsupported relation: {relation!r}")
        slacks.append((str(relation), value))
    return slacks


def boundary_results() -> list[tuple[str, str, str]]:
    return [
        (
            "K >= 2(1+a) eliminates the dependence-based wedge.",
            "theorem",
            "All four states are fully fulfilled under every rule, so architecture changes only fixed local costs.",
        ),
        (
            "K/2 <= 1-a eliminates pooling under equal reservations.",
            "theorem",
            "Both orders exceed or meet their own reservations in every state, so pooled and unpooled reservations coincide statewise.",
        ),
        (
            "Unpooled reservations make the operating game separable.",
            "theorem",
            "Each unit's shipment is min(q_i, K/2), so the operating cost depends only on its own order.",
        ),
        (
            "Architecture-independent joint errors eliminate the concentration externality.",
            "theorem",
            "If architecture does not change the joint order law, all profiles share the same operating distribution up to local architecture costs.",
        ),
        (
            "One downstream unit eliminates the externality.",
            "corollary",
            "No cross-unit allocation spillover remains when there is only one unit.",
        ),
        (
            "Charging each unit its exact unilateral external cost makes total system cost an exact potential.",
            "corollary",
            "The unilateral charged payoff difference matches the planner's unilateral total-cost difference.",
        ),
        (
            "A constant-price, allocation-neutral emergency-supply benchmark eliminates the dependence effect.",
            "theorem",
            "Replacing shortage rationing with linear emergency supply removes the state-dependent cross-unit allocation nonlinearity.",
        ),
    ]


def gate_decision() -> str:
    return "GO TO CONTINUOUS-DISTRIBUTION ROBUSTNESS"
