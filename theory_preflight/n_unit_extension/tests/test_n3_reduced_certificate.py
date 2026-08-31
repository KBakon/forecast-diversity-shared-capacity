from __future__ import annotations

from fractions import Fraction

import sympy as sp

from theory_preflight.n_unit_extension.scripts.n3_verification import (
    coefficient_intervals,
    continuous_certificate,
    corner_bounds,
    final_gap_bounds,
    global_minimum_value,
)
from theory_preflight.n_unit_extension.src.n3_reduced_gap import (
    affine_coefficients,
    reduced_identity_difference,
    reduced_nc_to_l3_identity,
)
from theory_preflight.n_unit_extension.src.n3_reduced_gap import (
    minimized_function_derivatives,
    reduced_m0_failure_derivatives,
    reduced_m1_failure_derivatives,
)
from theory_preflight.n_unit_extension.src.n3_symbolic import gap_formulas
from theory_preflight.n_unit_extension.src.intervals import interval_eval
from theory_preflight.n_unit_extension.src.n3_reduced_gap import candidate_reduced_box, tau, a, delta


BOX = candidate_reduced_box()
THREE_D_BOX = {a: BOX.a, delta: BOX.delta, tau: BOX.tau}


def test_reduced_identity_matches_original_symbolically() -> None:
    assert sp.simplify(reduced_identity_difference()) == 0
    assert sp.simplify(reduced_nc_to_l3_identity() - gap_formulas()["eq_no_C_to_L_m3"]) == 0


def test_h_and_lambda_d_handling_is_exact() -> None:
    coeffs = affine_coefficients()
    assert sp.simplify(coeffs["partial_lambda_d"] - coeffs["partial_lambda_d_simplified"]) == 0


def test_affine_coefficient_signs_hold_on_full_box() -> None:
    coeffs = coefficient_intervals()
    assert coeffs["coef_kappa"].lower > 0
    assert coeffs["coef_gamma"].lower > 0
    assert coeffs["partial_lambda_cc"].upper < 0
    assert coeffs["partial_lambda_d"].lower > 0


def test_derivative_signs_hold_on_full_box() -> None:
    derivatives = minimized_function_derivatives()
    assert interval_eval(derivatives["dF_da"], THREE_D_BOX).lower > 0
    assert interval_eval(derivatives["dF_ddelta"], THREE_D_BOX).lower > 0
    assert interval_eval(derivatives["dF_dtau"], THREE_D_BOX).upper < 0
    for expr in reduced_m0_failure_derivatives().values():
        assert interval_eval(expr, THREE_D_BOX).upper < 0
    d_m1 = reduced_m1_failure_derivatives()
    assert interval_eval(d_m1["dM1_da"], THREE_D_BOX).upper < 0
    assert interval_eval(d_m1["dM1_ddelta"], THREE_D_BOX).upper < 0
    assert interval_eval(d_m1["dM1_dtau"], THREE_D_BOX).lower > 0


def test_exact_global_minimum_value_matches_certificate() -> None:
    assert global_minimum_value() == Fraction(9082510963903, 15455300000000000)


def test_unique_equilibrium_and_planner_gap_bounds() -> None:
    gaps = final_gap_bounds()
    assert gaps["N_L_to_C_0_upper"] < 0
    assert gaps["N_L_to_C_1_upper"] < 0
    assert gaps["N_C_to_L_3_lower"] > 0
    assert gaps["P_0_lower"] > 0
    assert gaps["P_1_lower"] > 0
    assert gaps["P_3_lower"] > 0


def test_externality_lower_bound_is_positive() -> None:
    assert global_minimum_value() + corner_bounds("planner_P3").lower > 0


def test_continuous_epsilon_certificate_is_positive_and_deterministic() -> None:
    cert = continuous_certificate()
    assert cert["epsilon_cell"] > 0
    assert cert["epsilon_gap"] > 0
    assert cert["epsilon_bar"] == Fraction(9082510963903, 84015010800000000)

