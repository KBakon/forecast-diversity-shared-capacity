from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from itertools import product

import sympy as sp

from .intervals import RationalInterval
from .n3_symbolic import a, delta, gap_formulas, gamma, kappa, lambda_cc, lambda_d, r
from .polynomial_intervals import RationalFunctionIntervalModel, build_rational_function, evaluate_rational_function


sC, sL, r_scale = sp.symbols("sC sL r_scale", positive=True)
NONLINEAR_SCALE_SYMBOLS = (sC, sL, r_scale)
AFFINE_SYMBOLS = (gamma, kappa, lambda_cc, lambda_d)


def scale_box() -> dict[sp.Symbol, RationalInterval]:
    return {
        sC: RationalInterval(Fraction(147361, 1000000), Fraction(149641, 1000000)),
        sL: RationalInterval(Fraction(149, 1000), Fraction(151, 1000)),
        r_scale: RationalInterval(Fraction(1833, 2000), Fraction(1841, 2000)),
    }


def affine_box() -> dict[sp.Symbol, RationalInterval]:
    return {
        gamma: RationalInterval(Fraction(1, 250), Fraction(3, 500)),
        kappa: RationalInterval(Fraction(17, 1000), Fraction(19, 1000)),
        lambda_cc: RationalInterval(Fraction(89, 100), Fraction(91, 100)),
        lambda_d: RationalInterval(Fraction(9, 100), Fraction(11, 100)),
    }


def scale_substituted_expression(expr: sp.Expr) -> sp.Expr:
    return sp.simplify(sp.expand(expr.subs({a: sL, delta: 1 - sC / sL, r: r_scale})))


def scaled_gap_expressions() -> dict[str, sp.Expr]:
    raw = gap_formulas()
    scaled = {name: scale_substituted_expression(expr) for name, expr in raw.items()}
    scaled["wedge_kappa_minus_GP"] = sp.simplify(sp.expand(kappa - scaled["wedge_G_P_3"]))
    scaled["wedge_GS_minus_kappa"] = sp.simplify(sp.expand(scaled["wedge_G_S_3"] - kappa))
    return scaled


def affine_corner_models(expr: sp.Expr) -> list[RationalFunctionIntervalModel]:
    models: list[RationalFunctionIntervalModel] = []
    aff_box = affine_box()
    for values in product(*[(aff_box[symbol].lower, aff_box[symbol].upper) for symbol in AFFINE_SYMBOLS]):
        reduced = expr
        for symbol, value in zip(AFFINE_SYMBOLS, values, strict=True):
            reduced = sp.simplify(sp.expand(reduced.subs(symbol, sp.Rational(value.numerator, value.denominator))))
        models.append(build_rational_function(reduced, NONLINEAR_SCALE_SYMBOLS))
    return models


@dataclass(frozen=True)
class SubdivisionNode:
    depth: int
    bounds: dict[sp.Symbol, RationalInterval]
    passed: bool
    intervals: tuple[RationalInterval, ...]
    split_symbol: str | None = None


def _split_interval(interval: RationalInterval) -> tuple[RationalInterval, RationalInterval]:
    midpoint = (interval.lower + interval.upper) / 2
    return RationalInterval(interval.lower, midpoint), RationalInterval(midpoint, interval.upper)


def certify_models_by_subdivision(
    models: list[RationalFunctionIntervalModel],
    *,
    target_sign: int,
    bounds: dict[sp.Symbol, RationalInterval] | None = None,
    max_depth: int = 18,
) -> tuple[bool, list[SubdivisionNode]]:
    current_bounds = dict(scale_box() if bounds is None else bounds)
    intervals = tuple(evaluate_rational_function(model, current_bounds) for model in models)
    passed = all(interval.lower > 0 for interval in intervals) if target_sign > 0 else all(interval.upper < 0 for interval in intervals)
    if passed:
        return True, [SubdivisionNode(depth=0, bounds=current_bounds, passed=True, intervals=intervals)]
    if max_depth == 0:
        return False, [SubdivisionNode(depth=0, bounds=current_bounds, passed=False, intervals=intervals)]
    split_symbol = max(
        NONLINEAR_SCALE_SYMBOLS,
        key=lambda symbol: current_bounds[symbol].upper - current_bounds[symbol].lower,
    )
    left, right = _split_interval(current_bounds[split_symbol])
    nodes: list[SubdivisionNode] = [
        SubdivisionNode(depth=0, bounds=current_bounds, passed=False, intervals=intervals, split_symbol=str(split_symbol))
    ]
    for subinterval in (left, right):
        child_bounds = dict(current_bounds)
        child_bounds[split_symbol] = subinterval
        child_ok, child_nodes = certify_models_by_subdivision(
            models,
            target_sign=target_sign,
            bounds=child_bounds,
            max_depth=max_depth - 1,
        )
        nodes.extend(
            SubdivisionNode(
                depth=node.depth + 1,
                bounds=node.bounds,
                passed=node.passed,
                intervals=node.intervals,
                split_symbol=node.split_symbol,
            )
            for node in child_nodes
        )
        if not child_ok:
            return False, nodes
    return True, nodes
