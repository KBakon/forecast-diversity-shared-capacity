from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from typing import Iterable

import sympy as sp

ARCHITECTURE_PROFILES = ("CC", "CL", "LC", "LL")
RULES = ("proportional", "priority", "pooled", "unpooled")
STATE_LABELS = ("HH", "HL", "LH", "LL")

a, gamma, kappa, K = sp.symbols("a gamma kappa K", positive=True)


@dataclass(frozen=True)
class ModelParameters:
    demand: Fraction | sp.Expr
    error_magnitude: Fraction | sp.Expr
    shortage_cost: Fraction | sp.Expr
    holding_cost: Fraction | sp.Expr
    local_cost: Fraction | sp.Expr
    capacity: Fraction | sp.Expr

    @property
    def q_low(self) -> Fraction | sp.Expr:
        return self.demand - self.error_magnitude

    @property
    def q_high(self) -> Fraction | sp.Expr:
        return self.demand + self.error_magnitude


def normalized_parameters(
    capacity: Fraction | sp.Expr,
    *,
    error_magnitude: Fraction | sp.Expr = a,
    holding_cost: Fraction | sp.Expr = gamma,
    local_cost: Fraction | sp.Expr = kappa,
) -> ModelParameters:
    return ModelParameters(
        demand=sp.Integer(1),
        error_magnitude=error_magnitude,
        shortage_cost=sp.Integer(1),
        holding_cost=holding_cost,
        local_cost=local_cost,
        capacity=capacity,
    )


def unit_architecture_cost(
    profile: str,
    unit_index: int,
    local_cost: Fraction | sp.Expr,
) -> Fraction | sp.Expr:
    if profile[unit_index] == "L":
        return local_cost
    return sp.Integer(0)


def state_space(
    profile: str,
    demand: Fraction | sp.Expr = sp.Integer(1),
    error_magnitude: Fraction | sp.Expr = a,
) -> list[tuple[str, Fraction | sp.Expr, Fraction | sp.Expr, Fraction | sp.Expr]]:
    low = demand - error_magnitude
    high = demand + error_magnitude
    if profile == "CC":
        return [
            ("HH", high, high, sp.Rational(1, 2)),
            ("LL", low, low, sp.Rational(1, 2)),
        ]
    return [
        ("HH", high, high, sp.Rational(1, 4)),
        ("HL", high, low, sp.Rational(1, 4)),
        ("LH", low, high, sp.Rational(1, 4)),
        ("LL", low, low, sp.Rational(1, 4)),
    ]


def non_cc_profiles() -> Iterable[str]:
    return ("CL", "LC", "LL")

