"""Read-only verification helpers extracted from the governing N=3 certificate.

This module computes the frozen certificate bounds but deliberately performs no
artifact regeneration and creates no superseded-certificate files.
"""
from __future__ import annotations

from fractions import Fraction

import sympy as sp

from theory_preflight.n_unit_extension.src.intervals import RationalInterval, interval_eval
from theory_preflight.n_unit_extension.src.n3_certificate import candidate_n3_box, state_branch_audit
from theory_preflight.n_unit_extension.src.n3_reduced_gap import (
    affine_coefficients,
    candidate_reduced_box,
    exact_global_minimum_value,
    geometry_interval_bounds,
    reduced_m0_failure_derivatives,
    reduced_m0_failure_formula,
    reduced_m1_failure_derivatives,
    reduced_m1_failure_formula,
    tau,
    tau_substituted,
)
from theory_preflight.n_unit_extension.src.n3_symbolic import a, delta, gamma, kappa, lambda_cc, lambda_d, r


BOX = candidate_reduced_box()
GEOMETRY_INTERVALS = geometry_interval_bounds(BOX)
AFFINE_COEFFS = affine_coefficients()
GLOBAL_MIN_VALUE = sp.simplify(exact_global_minimum_value())
M0_EXPR = reduced_m0_failure_formula()
M1_EXPR = reduced_m1_failure_formula()


def _as_fraction(value: sp.Expr) -> Fraction:
    numerator, denominator = sp.fraction(sp.nsimplify(value))
    return Fraction(int(numerator), int(denominator))


def _corner_records(name: str) -> list[dict[str, str]]:
    from theory_preflight.n_unit_extension.src.n3_symbolic import gap_formulas

    expr = sp.simplify(sp.expand(gap_formulas()[name].subs({r: 1 - tau})))
    box = {a: BOX.a, delta: BOX.delta, tau: BOX.tau}
    records: list[dict[str, str]] = []
    for gamma_value in (BOX.gamma.lower, BOX.gamma.upper):
        for kappa_value in (BOX.kappa.lower, BOX.kappa.upper):
            for lambda_cc_value in (BOX.lambda_cc.lower, BOX.lambda_cc.upper):
                for lambda_d_value in (BOX.lambda_d.lower, BOX.lambda_d.upper):
                    interval = interval_eval(
                        sp.expand(expr.subs({
                            gamma: sp.Rational(gamma_value.numerator, gamma_value.denominator),
                            kappa: sp.Rational(kappa_value.numerator, kappa_value.denominator),
                            lambda_cc: sp.Rational(lambda_cc_value.numerator, lambda_cc_value.denominator),
                            lambda_d: sp.Rational(lambda_d_value.numerator, lambda_d_value.denominator),
                        })),
                        box,
                    )
                    records.append({"lower": str(interval.lower), "upper": str(interval.upper)})
    return records


def corner_bounds(name: str) -> RationalInterval:
    records = _corner_records(name)
    return RationalInterval(
        min(Fraction(record["lower"]) for record in records),
        max(Fraction(record["upper"]) for record in records),
    )


def coefficient_intervals() -> dict[str, RationalInterval]:
    return {
        "coef_kappa": RationalInterval(Fraction(1), Fraction(1)),
        "coef_gamma": RationalInterval(
            GEOMETRY_INTERVALS["h"].lower * GEOMETRY_INTERVALS["two_s_C_minus_three_tau"].lower / 4,
            GEOMETRY_INTERVALS["h"].upper * GEOMETRY_INTERVALS["two_s_C_minus_three_tau"].upper / 4,
        ),
        "partial_lambda_cc": interval_eval(
            tau_substituted(AFFINE_COEFFS["partial_lambda_cc"]),
            {a: BOX.a, delta: BOX.delta, tau: BOX.tau, gamma: BOX.gamma},
        ),
        "partial_lambda_d": interval_eval(
            tau_substituted(AFFINE_COEFFS["partial_lambda_d_simplified"]),
            {a: BOX.a, delta: BOX.delta, tau: BOX.tau, gamma: BOX.gamma},
        ),
    }


def global_minimum_value() -> Fraction:
    return _as_fraction(GLOBAL_MIN_VALUE)


def _m0_corner_value() -> Fraction:
    return _as_fraction(M0_EXPR.subs({a: sp.Rational(151, 1000), delta: sp.Rational(11, 1000), tau: sp.Rational(159, 2000)}))


def _m1_corner_value() -> Fraction:
    return _as_fraction(M1_EXPR.subs({a: sp.Rational(149, 1000), delta: sp.Rational(9, 1000), tau: sp.Rational(167, 2000)}))


def final_gap_bounds() -> dict[str, Fraction]:
    return {
        "N_L_to_C_0_upper": _m0_corner_value(),
        "N_L_to_C_1_upper": _m1_corner_value(),
        "N_C_to_L_3_lower": global_minimum_value(),
        "P_0_lower": corner_bounds("planner_P0").lower,
        "P_1_lower": corner_bounds("planner_P1").lower,
        "P_3_lower": corner_bounds("planner_P3").lower,
    }


def _branch_margins() -> dict[str, Fraction]:
    audit = state_branch_audit(candidate_n3_box())
    return {
        "donor_margin": min(row["U_interval"].lower for row in audit if row["branch_class"] != "no_donor"),
        "receiver_margin": min(row["V_interval"].lower for row in audit if row["branch_class"] != "no_receiver"),
        "mixed_v_minus_u": min(row["V_minus_U_interval"].lower for row in audit if row["branch_class"] == "u_lt_v"),
    }


def continuous_certificate() -> dict[str, Fraction]:
    margins = _branch_margins()
    a_upper = Fraction(151, 1000)
    epsilon_cell = min(
        margins["donor_margin"] / (6 * a_upper),
        margins["receiver_margin"] / (6 * a_upper),
        margins["mixed_v_minus_u"] / (12 * a_upper),
    )
    private_unit = 6 * a_upper
    planner_gap = 6 * private_unit
    epsilon_gap = global_minimum_value() / planner_gap
    return {
        **margins,
        "epsilon_cell": epsilon_cell,
        "L_private_unit": private_unit,
        "L_private_gap": 2 * private_unit,
        "L_system_cost": 3 * private_unit,
        "L_planner_gap": planner_gap,
        "L_externality": 4 * private_unit,
        "minimum_strict_gap": global_minimum_value(),
        "epsilon_gap": epsilon_gap,
        "epsilon_bar": min(epsilon_cell, epsilon_gap),
    }
