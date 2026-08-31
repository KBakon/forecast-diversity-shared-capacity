from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from typing import Callable

import sympy as sp


def _is_symbolic(value: object) -> bool:
    return isinstance(value, sp.Basic)


def min_expr(left, right):
    if _is_symbolic(left) or _is_symbolic(right):
        return sp.Min(left, right)
    return left if left <= right else right


def max_expr(left, right):
    if _is_symbolic(left) or _is_symbolic(right):
        return sp.Max(left, right)
    return left if left >= right else right


@dataclass(frozen=True)
class PooledAllocationDetails:
    r1: Fraction | sp.Expr
    r2: Fraction | sp.Expr
    x1_base: Fraction | sp.Expr
    x2_base: Fraction | sp.Expr
    unused_1: Fraction | sp.Expr
    unused_2: Fraction | sp.Expr
    excess_1: Fraction | sp.Expr
    excess_2: Fraction | sp.Expr
    total_unused: Fraction | sp.Expr
    total_excess: Fraction | sp.Expr
    transfer: Fraction | sp.Expr
    x1: Fraction | sp.Expr
    x2: Fraction | sp.Expr


def proportional_rationing(q1, q2, capacity):
    total = q1 + q2
    if _is_symbolic(total) or _is_symbolic(capacity):
        return (
            sp.Piecewise((q1, total <= capacity), (capacity * q1 / total, True)),
            sp.Piecewise((q2, total <= capacity), (capacity * q2 / total, True)),
        )
    if total <= capacity:
        return q1, q2
    return capacity * q1 / total, capacity * q2 / total


def fixed_priority_unit_1_first(q1, q2, capacity):
    x1 = min_expr(q1, capacity)
    residual = max_expr(capacity - x1, 0)
    x2 = min_expr(q2, residual)
    return x1, x2


def equal_reservations_with_pooling(q1, q2, capacity, *, return_details: bool = False):
    r1 = capacity / 2
    r2 = capacity / 2
    x1_base = min_expr(q1, r1)
    x2_base = min_expr(q2, r2)
    unused_1 = max_expr(r1 - q1, 0)
    unused_2 = max_expr(r2 - q2, 0)
    excess_1 = max_expr(q1 - r1, 0)
    excess_2 = max_expr(q2 - r2, 0)
    total_unused = unused_1 + unused_2
    total_excess = excess_1 + excess_2
    transfer = min_expr(total_unused, total_excess)

    if _is_symbolic(total_excess):
        x1 = sp.Piecewise(
            (x1_base, sp.Eq(total_excess, 0)),
            (x1_base + excess_1 * transfer / total_excess, True),
        )
        x2 = sp.Piecewise(
            (x2_base, sp.Eq(total_excess, 0)),
            (x2_base + excess_2 * transfer / total_excess, True),
        )
    else:
        if total_excess == 0:
            x1, x2 = x1_base, x2_base
        else:
            x1 = x1_base + excess_1 * transfer / total_excess
            x2 = x2_base + excess_2 * transfer / total_excess

    if not return_details:
        return x1, x2
    return PooledAllocationDetails(
        r1=r1,
        r2=r2,
        x1_base=x1_base,
        x2_base=x2_base,
        unused_1=unused_1,
        unused_2=unused_2,
        excess_1=excess_1,
        excess_2=excess_2,
        total_unused=total_unused,
        total_excess=total_excess,
        transfer=transfer,
        x1=x1,
        x2=x2,
    )


def equal_reservations_without_pooling(q1, q2, capacity):
    reservation = capacity / 2
    return min_expr(q1, reservation), min_expr(q2, reservation)


def get_rule(rule: str) -> Callable:
    mapping = {
        "proportional": proportional_rationing,
        "priority": fixed_priority_unit_1_first,
        "pooled": equal_reservations_with_pooling,
        "unpooled": equal_reservations_without_pooling,
    }
    return mapping[rule]

