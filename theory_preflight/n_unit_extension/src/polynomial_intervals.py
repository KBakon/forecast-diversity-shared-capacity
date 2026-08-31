from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction

import sympy as sp

from .intervals import RationalInterval, as_interval, interval_pow


def _fraction_from_sympy(value: sp.Basic) -> Fraction:
    num, den = sp.fraction(sp.nsimplify(value))
    return Fraction(int(num), int(den))


@dataclass(frozen=True)
class RationalFunctionIntervalModel:
    variables: tuple[sp.Symbol, ...]
    numerator_terms: tuple[tuple[Fraction, tuple[int, ...]], ...]
    denominator_terms: tuple[tuple[Fraction, tuple[int, ...]], ...]


def _poly_terms(expr: sp.Expr, variables: tuple[sp.Symbol, ...]) -> tuple[tuple[Fraction, tuple[int, ...]], ...]:
    poly = sp.Poly(sp.expand(expr), *variables, domain="QQ")
    return tuple(
        (_fraction_from_sympy(coeff), tuple(int(power) for power in powers))
        for powers, coeff in zip(poly.monoms(), poly.coeffs(), strict=True)
    )


def build_rational_function(expr: sp.Expr, variables: tuple[sp.Symbol, ...]) -> RationalFunctionIntervalModel:
    canceled = sp.cancel(sp.expand(expr))
    numerator, denominator = sp.fraction(canceled)
    return RationalFunctionIntervalModel(
        variables=variables,
        numerator_terms=_poly_terms(numerator, variables),
        denominator_terms=_poly_terms(denominator, variables),
    )


def _evaluate_terms(
    terms: tuple[tuple[Fraction, tuple[int, ...]], ...],
    variables: tuple[sp.Symbol, ...],
    box: dict[sp.Symbol, RationalInterval],
) -> RationalInterval:
    total = as_interval(0)
    for coefficient, powers in terms:
        term = as_interval(coefficient)
        for symbol, power in zip(variables, powers, strict=True):
            if power:
                term = term * interval_pow(box[symbol], power)
        total = total + term
    return total


def evaluate_rational_function(
    model: RationalFunctionIntervalModel,
    box: dict[sp.Symbol, RationalInterval],
) -> RationalInterval:
    numerator = _evaluate_terms(model.numerator_terms, model.variables, box)
    denominator = _evaluate_terms(model.denominator_terms, model.variables, box)
    return numerator / denominator
