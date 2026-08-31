from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction

import sympy as sp


@dataclass(frozen=True)
class RationalInterval:
    lower: Fraction
    upper: Fraction

    def __post_init__(self) -> None:
        if self.lower > self.upper:
            raise ValueError("lower bound exceeds upper bound")

    def __add__(self, other: "RationalInterval") -> "RationalInterval":
        return RationalInterval(self.lower + other.lower, self.upper + other.upper)

    def __sub__(self, other: "RationalInterval") -> "RationalInterval":
        return RationalInterval(self.lower - other.upper, self.upper - other.lower)

    def __neg__(self) -> "RationalInterval":
        return RationalInterval(-self.upper, -self.lower)

    def __mul__(self, other: "RationalInterval") -> "RationalInterval":
        candidates = (
            self.lower * other.lower,
            self.lower * other.upper,
            self.upper * other.lower,
            self.upper * other.upper,
        )
        return RationalInterval(min(candidates), max(candidates))

    def reciprocal(self) -> "RationalInterval":
        if self.lower <= 0 <= self.upper:
            raise ZeroDivisionError("interval contains zero")
        candidates = (Fraction(1, 1) / self.lower, Fraction(1, 1) / self.upper)
        return RationalInterval(min(candidates), max(candidates))

    def __truediv__(self, other: "RationalInterval") -> "RationalInterval":
        return self * other.reciprocal()

    def strictly_positive(self) -> bool:
        return self.lower > 0

    def strictly_negative(self) -> bool:
        return self.upper < 0

    def contains_zero(self) -> bool:
        return self.lower <= 0 <= self.upper

    def midpoint(self) -> Fraction:
        return (self.lower + self.upper) / 2


def as_interval(value: Fraction | int) -> RationalInterval:
    if isinstance(value, int):
        value = Fraction(value, 1)
    return RationalInterval(value, value)


def interval_pow(base: RationalInterval, exponent: int) -> RationalInterval:
    if exponent == 0:
        return as_interval(1)
    if exponent < 0:
        return interval_pow(base, -exponent).reciprocal()
    result = as_interval(1)
    factor = base
    power = exponent
    while power > 0:
        if power & 1:
            result = result * factor
        factor = factor * factor
        power >>= 1
    return result


def _fraction_from_sympy(value: sp.Basic) -> Fraction:
    num, den = sp.fraction(sp.nsimplify(value))
    return Fraction(int(num), int(den))


def interval_eval(expr: sp.Basic, box: dict[sp.Symbol, RationalInterval]) -> RationalInterval:
    if expr.is_Number:
        return as_interval(_fraction_from_sympy(expr))
    if expr.is_Symbol:
        return box[expr]
    if isinstance(expr, sp.Add):
        total = as_interval(0)
        for arg in expr.args:
            total = total + interval_eval(arg, box)
        return total
    if isinstance(expr, sp.Mul):
        total = as_interval(1)
        for arg in expr.args:
            total = total * interval_eval(arg, box)
        return total
    if isinstance(expr, sp.Pow):
        if not expr.exp.is_Integer:
            raise TypeError(f"unsupported non-integer exponent: {expr}")
        return interval_pow(interval_eval(expr.base, box), int(expr.exp))
    raise TypeError(f"unsupported expression: {expr}")
