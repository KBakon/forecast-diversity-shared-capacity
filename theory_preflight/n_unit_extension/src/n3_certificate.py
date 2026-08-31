from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from typing import Iterable

import sympy as sp

from .intervals import RationalInterval, interval_eval
from .n3_symbolic import (
    ALL_SYMBOLS,
    AFFINE_SYMBOLS,
    NONLINEAR_SYMBOLS,
    a,
    coefficient_map,
    delta,
    gap_formulas,
    gamma,
    kappa,
    lambda_cc,
    lambda_d,
    r,
    s_common,
    s_local,
    state_formula,
)


@dataclass(frozen=True)
class SymbolBox:
    bounds: dict[sp.Symbol, RationalInterval]

    def interval(self, symbol: sp.Symbol) -> RationalInterval:
        return self.bounds[symbol]


def candidate_n3_box() -> SymbolBox:
    return SymbolBox(
        bounds={
            a: RationalInterval(Fraction(149, 1000), Fraction(151, 1000)),
            delta: RationalInterval(Fraction(9, 1000), Fraction(11, 1000)),
            gamma: RationalInterval(Fraction(1, 250), Fraction(3, 500)),
            kappa: RationalInterval(Fraction(17, 1000), Fraction(19, 1000)),
            r: RationalInterval(Fraction(1833, 2000), Fraction(1841, 2000)),
            lambda_cc: RationalInterval(Fraction(89, 100), Fraction(91, 100)),
            lambda_d: RationalInterval(Fraction(9, 100), Fraction(11, 100)),
        }
    )


def interval_box(box: SymbolBox) -> dict[sp.Symbol, RationalInterval]:
    return box.bounds


def substitute_affine_endpoint(expr: sp.Expr, symbol: sp.Symbol, box: SymbolBox) -> tuple[sp.Expr, str, RationalInterval]:
    coefficient, _ = coefficient_map(expr, symbol)
    coefficient_interval = interval_eval(coefficient, interval_box(box))
    if coefficient_interval.strictly_positive():
        endpoint = box.interval(symbol).lower
        direction = "lower"
    elif coefficient_interval.strictly_negative():
        endpoint = box.interval(symbol).upper
        direction = "upper"
    else:
        raise ValueError(f"coefficient sign changes for {symbol}: {coefficient_interval}")
    return sp.simplify(sp.expand(expr.subs(symbol, sp.Rational(endpoint.numerator, endpoint.denominator)))), direction, coefficient_interval


def affine_reduce_gap(expr: sp.Expr, box: SymbolBox) -> dict[str, object]:
    reduced = expr
    decisions: list[dict[str, object]] = []
    for symbol in AFFINE_SYMBOLS:
        reduced, direction, coefficient_interval = substitute_affine_endpoint(reduced, symbol, box)
        decisions.append(
            {
                "symbol": str(symbol),
                "endpoint": direction,
                "coefficient_interval": coefficient_interval,
            }
        )
    return {"reduced_expr": sp.simplify(sp.expand(reduced)), "decisions": decisions}


def certify_sign(expr: sp.Expr, box: SymbolBox) -> RationalInterval:
    return interval_eval(sp.simplify(sp.expand(expr)), interval_box(box))


def certify_reduced_sign(expr: sp.Expr, box: SymbolBox) -> dict[str, object]:
    reduced = affine_reduce_gap(expr, box)
    reduced_expr = reduced["reduced_expr"]
    nonlinear_box = {symbol: box.interval(symbol) for symbol in NONLINEAR_SYMBOLS}
    interval = interval_eval(reduced_expr, nonlinear_box)
    return {"interval": interval, "reduced_expr": reduced_expr, "decisions": reduced["decisions"]}


def state_branch_audit(box: SymbolBox) -> list[dict[str, object]]:
    audit: list[dict[str, object]] = []
    full_box = interval_box(box)
    for common_load in range(4):
        for h_common in range(common_load + 1):
            for h_local in range(4 - common_load):
                state = state_formula(common_load, h_common, h_local)
                shipments_minus_one = {
                    label: interval_eval(sp.simplify(expr - 1), full_box)
                    for label, expr in state.shipments.items()
                    if state.counts[label] > 0
                }
                audit.append(
                    {
                        "m": common_load,
                        "h_common": h_common,
                        "h_local": h_local,
                        "counts": state.counts,
                        "probability": state.probability,
                        "U_interval": interval_eval(state.total_unused, full_box),
                        "V_interval": interval_eval(state.total_excess, full_box),
                        "V_minus_U_interval": interval_eval(state.gap_v_minus_u, full_box),
                        "branch_class": state.branch_class,
                        "shipments_minus_one": shipments_minus_one,
                        "shipments": state.shipments,
                        "operating_costs": state.operating_costs,
                        "system_operating_cost": state.system_operating_cost,
                    }
                )
    return audit


def required_gap_certificate(box: SymbolBox) -> dict[str, object]:
    formulas = gap_formulas()
    signed_intervals: dict[str, object] = {}
    for name, expr in formulas.items():
        signed_intervals[name] = certify_reduced_sign(expr, box)
    return signed_intervals


def min_gap_lower_bound(certificates: dict[str, object], names: Iterable[str]) -> Fraction:
    lowers = [certificates[name]["interval"].lower for name in names]
    return min(lowers)


def branch_margin_lower_bound(audit: list[dict[str, object]]) -> Fraction:
    lower_bounds: list[Fraction] = []
    for entry in audit:
        branch_class = entry["branch_class"]
        if branch_class == "u_lt_v":
            lower_bounds.append(entry["V_minus_U_interval"].lower)
        if branch_class != "no_donor":
            lower_bounds.append(entry["V_interval"].lower)
        if branch_class != "no_receiver":
            lower_bounds.append(entry["U_interval"].lower)
    return min(lower_bounds)


def image_interval_of_scale_common(box: SymbolBox) -> RationalInterval:
    return interval_eval(s_common, interval_box(box))


def image_interval_of_scale_local(box: SymbolBox) -> RationalInterval:
    return interval_eval(s_local, interval_box(box))
