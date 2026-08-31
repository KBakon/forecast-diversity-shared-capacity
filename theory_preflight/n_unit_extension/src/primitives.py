from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction


Rational = Fraction


def as_fraction(value: int | str | Fraction) -> Fraction:
    if isinstance(value, Fraction):
        return value
    return Fraction(value)


@dataclass(frozen=True)
class NUnitParameters:
    num_units: int
    a: Fraction
    delta: Fraction
    gamma: Fraction
    kappa: Fraction
    capacity: Fraction
    lambda_cc: Fraction
    lambda_d: Fraction
    demand: Fraction = Fraction(1, 1)
    shortage_cost: Fraction = Fraction(1, 1)

    def __post_init__(self) -> None:
        if self.num_units < 2:
            raise ValueError("num_units must be at least 2")
        if not (Fraction(0, 1) < self.a < Fraction(1, 1)):
            raise ValueError("a must lie in (0, 1)")
        if not (Fraction(0, 1) < self.delta < Fraction(1, 1)):
            raise ValueError("delta must lie in (0, 1)")
        if self.gamma <= 0:
            raise ValueError("gamma must be positive")
        if self.kappa <= 0:
            raise ValueError("kappa must be positive")
        if self.capacity <= 0:
            raise ValueError("capacity must be positive")
        if not (Fraction(0, 1) < self.lambda_d < self.lambda_cc < Fraction(1, 1)):
            raise ValueError("require 0 < lambda_d < lambda_cc < 1")

    @property
    def reservation(self) -> Fraction:
        return self.capacity / self.num_units

    @property
    def scale_common(self) -> Fraction:
        return (Fraction(1, 1) - self.delta) * self.a

    @property
    def scale_local(self) -> Fraction:
        return self.a

    @property
    def q_common_high(self) -> Fraction:
        return self.demand + self.scale_common

    @property
    def q_common_low(self) -> Fraction:
        return self.demand - self.scale_common

    @property
    def q_local_high(self) -> Fraction:
        return self.demand + self.scale_local

    @property
    def q_local_low(self) -> Fraction:
        return self.demand - self.scale_local


def anchor_parameters(num_units: int) -> NUnitParameters:
    return NUnitParameters(
        num_units=num_units,
        a=Fraction(3, 20),
        delta=Fraction(1, 100),
        gamma=Fraction(1, 200),
        kappa=Fraction(9, 500),
        capacity=Fraction(1837 * num_units, 2000),
        lambda_cc=Fraction(9, 10),
        lambda_d=Fraction(1, 10),
    )
