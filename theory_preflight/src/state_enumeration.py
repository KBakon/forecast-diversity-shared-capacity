from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction

import sympy as sp

from theory_preflight.src.allocation_rules import get_rule, max_expr
from theory_preflight.src.primitives import ModelParameters, state_space, unit_architecture_cost


@dataclass(frozen=True)
class StateRow:
    profile: str
    rule: str
    state_label: str
    probability: Fraction | sp.Expr
    q1: Fraction | sp.Expr
    q2: Fraction | sp.Expr
    x1: Fraction | sp.Expr
    x2: Fraction | sp.Expr
    operating_cost_1: Fraction | sp.Expr
    operating_cost_2: Fraction | sp.Expr


def positive_part(expr):
    if isinstance(expr, sp.Basic):
        return sp.Max(expr, 0)
    return expr if expr > 0 else 0


def operating_cost(
    shipment,
    *,
    demand,
    shortage_cost,
    holding_cost,
):
    return holding_cost * positive_part(shipment - demand) + shortage_cost * positive_part(demand - shipment)


def enumerate_state_rows(
    profile: str,
    rule: str,
    params: ModelParameters,
) -> list[StateRow]:
    allocator = get_rule(rule)
    rows: list[StateRow] = []
    for state_label, q1, q2, probability in state_space(profile, params.demand, params.error_magnitude):
        x1, x2 = allocator(q1, q2, params.capacity)
        rows.append(
            StateRow(
                profile=profile,
                rule=rule,
                state_label=state_label,
                probability=probability,
                q1=q1,
                q2=q2,
                x1=x1,
                x2=x2,
                operating_cost_1=operating_cost(
                    x1,
                    demand=params.demand,
                    shortage_cost=params.shortage_cost,
                    holding_cost=params.holding_cost,
                ),
                operating_cost_2=operating_cost(
                    x2,
                    demand=params.demand,
                    shortage_cost=params.shortage_cost,
                    holding_cost=params.holding_cost,
                ),
            )
        )
    return rows


def expected_private_costs_from_enumeration(
    profile: str,
    rule: str,
    params: ModelParameters,
):
    rows = enumerate_state_rows(profile, rule, params)
    total_1 = unit_architecture_cost(profile, 0, params.local_cost)
    total_2 = unit_architecture_cost(profile, 1, params.local_cost)
    for row in rows:
        total_1 += row.probability * row.operating_cost_1
        total_2 += row.probability * row.operating_cost_2
    return sp.simplify(total_1), sp.simplify(total_2)


def expected_system_cost_from_enumeration(
    profile: str,
    rule: str,
    params: ModelParameters,
):
    cost_1, cost_2 = expected_private_costs_from_enumeration(profile, rule, params)
    return sp.simplify(cost_1 + cost_2)
