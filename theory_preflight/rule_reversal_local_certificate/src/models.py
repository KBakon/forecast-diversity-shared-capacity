from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction


RULES = ("proportional", "priority", "pooled", "unpooled")
PROFILES = ("CC", "CL", "LC", "LL")


def as_fraction(value) -> Fraction:
    if isinstance(value, Fraction):
        return value
    return Fraction(value)


@dataclass(frozen=True)
class ParameterPoint:
    a: Fraction
    gamma: Fraction
    kappa: Fraction
    K: Fraction
    lambda_cc: Fraction
    lambda_d: Fraction
    delta: Fraction
    demand: Fraction = Fraction(1, 1)
    shortage_cost: Fraction = Fraction(1, 1)

    @property
    def a_common(self) -> Fraction:
        return self.a * (Fraction(1, 1) - self.delta)


@dataclass(frozen=True)
class ParameterBox:
    a_L: Fraction
    a_U: Fraction
    gamma_L: Fraction
    gamma_U: Fraction
    kappa_L: Fraction
    kappa_U: Fraction
    K_L: Fraction
    K_U: Fraction
    c_L: Fraction
    c_U: Fraction
    d_L: Fraction
    d_U: Fraction
    delta_L: Fraction
    delta_U: Fraction
    demand: Fraction = Fraction(1, 1)
    shortage_cost: Fraction = Fraction(1, 1)

    @property
    def midpoint(self) -> ParameterPoint:
        return ParameterPoint(
            a=(self.a_L + self.a_U) / 2,
            gamma=(self.gamma_L + self.gamma_U) / 2,
            kappa=(self.kappa_L + self.kappa_U) / 2,
            K=(self.K_L + self.K_U) / 2,
            lambda_cc=(self.c_L + self.c_U) / 2,
            lambda_d=(self.d_L + self.d_U) / 2,
            delta=(self.delta_L + self.delta_U) / 2,
            demand=self.demand,
            shortage_cost=self.shortage_cost,
        )

    @property
    def volume(self) -> Fraction:
        return (
            (self.a_U - self.a_L)
            * (self.gamma_U - self.gamma_L)
            * (self.kappa_U - self.kappa_L)
            * (self.K_U - self.K_L)
            * (self.c_U - self.c_L)
            * (self.d_U - self.d_L)
            * (self.delta_U - self.delta_L)
        )

