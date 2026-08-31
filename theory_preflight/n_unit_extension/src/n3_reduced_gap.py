from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction

import sympy as sp

from .intervals import RationalInterval, interval_eval
from .n3_symbolic import a, delta, gamma, gap_formulas, kappa, lambda_cc, lambda_d, r


tau = sp.symbols("tau", positive=True)
h = sp.symbols("h", positive=True)

s_L_expr = a
s_C_expr = (sp.Integer(1) - delta) * a
tau_expr = sp.Integer(1) - r
S_expr = s_L_expr + s_C_expr + 2 * tau_expr
h_expr = lambda_cc - lambda_d


def reduced_nc_to_l3_identity() -> sp.Expr:
    s_l = s_L_expr
    s_c = s_C_expr
    tau_local = tau_expr
    S = S_expr
    h_local = h_expr
    return sp.simplify(
        kappa
        + ((s_l - s_c) * (4 * s_l + 3 * s_c + 9 * tau_local)) / (8 * S)
        + (
            h_local * (s_l * s_c - 3 * s_l * tau_local - s_c**2 - s_c * tau_local - 4 * tau_local**2)
            + lambda_d * (s_l - s_c) * (s_c - tau_local)
        )
        / (8 * S)
        + gamma * h_local * (2 * s_c - 3 * tau_local) / 4
    )


def original_nc_to_l3_formula() -> sp.Expr:
    return gap_formulas()["eq_no_C_to_L_m3"]


def reduced_identity_difference() -> sp.Expr:
    return sp.simplify(sp.expand(original_nc_to_l3_formula() - reduced_nc_to_l3_identity()))


def reduced_identity_in_reparameterized_variables() -> sp.Expr:
    s_l, s_c, tau_var, h_var, lam_d = sp.symbols("s_L s_C tau h lambda_D", positive=True)
    return sp.simplify(
        kappa
        + ((s_l - s_c) * (4 * s_l + 3 * s_c + 9 * tau_var)) / (8 * (s_l + s_c + 2 * tau_var))
        + (
            h_var * (s_l * s_c - 3 * s_l * tau_var - s_c**2 - s_c * tau_var - 4 * tau_var**2)
            + lam_d * (s_l - s_c) * (s_c - tau_var)
        )
        / (8 * (s_l + s_c + 2 * tau_var))
        + gamma * h_var * (2 * s_c - 3 * tau_var) / 4
    )


@dataclass(frozen=True)
class ReducedDomainBox:
    a: RationalInterval
    delta: RationalInterval
    tau: RationalInterval
    gamma: RationalInterval
    kappa: RationalInterval
    lambda_cc: RationalInterval
    lambda_d: RationalInterval


def candidate_reduced_box() -> ReducedDomainBox:
    return ReducedDomainBox(
        a=RationalInterval(Fraction(149, 1000), Fraction(151, 1000)),
        delta=RationalInterval(Fraction(9, 1000), Fraction(11, 1000)),
        tau=RationalInterval(Fraction(159, 2000), Fraction(167, 2000)),
        gamma=RationalInterval(Fraction(1, 250), Fraction(3, 500)),
        kappa=RationalInterval(Fraction(17, 1000), Fraction(19, 1000)),
        lambda_cc=RationalInterval(Fraction(89, 100), Fraction(91, 100)),
        lambda_d=RationalInterval(Fraction(9, 100), Fraction(11, 100)),
    )


def reduced_interval_box(box: ReducedDomainBox) -> dict[sp.Symbol, RationalInterval]:
    return {
        a: box.a,
        delta: box.delta,
        tau: box.tau,
        gamma: box.gamma,
        kappa: box.kappa,
        lambda_cc: box.lambda_cc,
        lambda_d: box.lambda_d,
    }


def derived_geometry_expressions() -> dict[str, sp.Expr]:
    s_l = s_L_expr
    s_c = s_C_expr
    tau_local = tau_expr
    return {
        "s_L": s_l,
        "s_C": s_c,
        "s_L_minus_s_C": sp.expand(s_l - s_c),
        "s_C_minus_tau": sp.expand(s_c - tau_local),
        "tau": tau_local,
        "h": h_expr,
        "S": sp.expand(s_l + s_c + 2 * tau_local),
        "two_s_C_minus_three_tau": sp.expand(2 * s_c - 3 * tau_local),
    }


def affine_coefficients() -> dict[str, sp.Expr]:
    s_l = s_L_expr
    s_c = s_C_expr
    tau_local = tau_expr
    S = S_expr
    A = s_l * s_c - 3 * s_l * tau_local - s_c**2 - s_c * tau_local - 4 * tau_local**2
    B = (s_l - s_c) * (s_c - tau_local)
    C = 2 * s_c - 3 * tau_local
    return {
        "coef_kappa": sp.Integer(1),
        "coef_gamma": sp.expand(h_expr * C / 4),
        "partial_lambda_cc": sp.simplify(A / (8 * S) + gamma * C / 4),
        "partial_lambda_d": sp.simplify((B - A) / (8 * S) - gamma * C / 4),
        "partial_lambda_d_simplified": sp.simplify(tau_local / 4 - gamma * C / 4),
    }


def minimizing_affine_corner_substitution() -> dict[sp.Symbol, sp.Rational]:
    return {
        gamma: sp.Rational(1, 250),
        kappa: sp.Rational(17, 1000),
        lambda_cc: sp.Rational(91, 100),
        lambda_d: sp.Rational(9, 100),
    }


def minimized_three_variable_function() -> sp.Expr:
    return sp.simplify(
        reduced_nc_to_l3_identity()
        .subs(minimizing_affine_corner_substitution())
        .subs({r: 1 - tau})
    )


def minimized_function_derivatives() -> dict[str, sp.Expr]:
    target = minimized_three_variable_function()
    return {
        "dF_da": sp.simplify(sp.diff(target, a)),
        "dF_ddelta": sp.simplify(sp.diff(target, delta)),
        "dF_dtau": sp.simplify(sp.diff(target, tau)),
    }


def derivative_numerators() -> dict[str, sp.Expr]:
    derivatives = minimized_function_derivatives()
    result: dict[str, sp.Expr] = {}
    for name, derivative in derivatives.items():
        numerator, _ = sp.fraction(sp.simplify(derivative))
        result[name] = sp.expand(numerator)
    return result


def exact_global_minimum_substitution() -> dict[sp.Symbol, sp.Rational]:
    return {
        a: sp.Rational(149, 1000),
        delta: sp.Rational(9, 1000),
        tau: sp.Rational(167, 2000),
        gamma: sp.Rational(1, 250),
        kappa: sp.Rational(17, 1000),
        lambda_cc: sp.Rational(91, 100),
        lambda_d: sp.Rational(9, 100),
        r: sp.Rational(1833, 2000),
    }


def exact_global_minimum_value() -> sp.Expr:
    return sp.simplify(original_nc_to_l3_formula().subs(exact_global_minimum_substitution()))


def reduced_m1_failure_formula() -> sp.Expr:
    expr = gap_formulas()["eq_no_L_to_C_m1"]
    return sp.simplify(
        expr.subs(
            {
                gamma: sp.Rational(1, 250),
                kappa: sp.Rational(17, 1000),
                lambda_cc: sp.Rational(91, 100),
                lambda_d: sp.Rational(9, 100),
                r: 1 - tau,
            }
        )
    )


def reduced_m1_failure_derivatives() -> dict[str, sp.Expr]:
    expr = reduced_m1_failure_formula()
    return {
        "dM1_da": sp.simplify(sp.diff(expr, a)),
        "dM1_ddelta": sp.simplify(sp.diff(expr, delta)),
        "dM1_dtau": sp.simplify(sp.diff(expr, tau)),
    }


def reduced_m0_failure_formula() -> sp.Expr:
    expr = gap_formulas()["eq_no_L_to_C_m0"]
    return sp.simplify(
        expr.subs(
            {
                gamma: sp.Rational(3, 500),
                kappa: sp.Rational(17, 1000),
                lambda_cc: sp.Rational(91, 100),
                lambda_d: sp.Rational(9, 100),
                r: 1 - tau,
            }
        )
    )


def reduced_m0_failure_derivatives() -> dict[str, sp.Expr]:
    expr = reduced_m0_failure_formula()
    return {
        "dM0_da": sp.simplify(sp.diff(expr, a)),
        "dM0_ddelta": sp.simplify(sp.diff(expr, delta)),
        "dM0_dtau": sp.simplify(sp.diff(expr, tau)),
    }


def geometry_interval_bounds(box: ReducedDomainBox) -> dict[str, RationalInterval]:
    interval_box = reduced_interval_box(box)
    return {
        name: interval_eval(sp.simplify(sp.expand(expr.subs({r: 1 - tau}))), interval_box)
        for name, expr in derived_geometry_expressions().items()
    }


def tau_substituted(expr: sp.Expr) -> sp.Expr:
    return sp.simplify(sp.expand(expr.subs({r: 1 - tau})))
