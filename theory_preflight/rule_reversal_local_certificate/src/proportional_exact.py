from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache

import mpmath as mp
import sympy as sp

from theory_preflight.rule_reversal_local_certificate.src.models import ParameterBox


mp.iv.dps = 80


def iv(lo, hi=None):
    if hi is None:
        hi = lo
    return mp.iv.mpf([str(lo), str(hi)])


@dataclass(frozen=True)
class ReducedBox:
    a_L: Fraction
    a_U: Fraction
    K_L: Fraction
    K_U: Fraction
    delta_L: Fraction
    delta_U: Fraction


FINAL_BOX = ParameterBox(
    a_L=Fraction(1499999, 10000000),
    a_U=Fraction(1500001, 10000000),
    gamma_L=Fraction(1, 250),
    gamma_U=Fraction(1, 200),
    kappa_L=Fraction(129, 20000),
    kappa_U=Fraction(131, 20000),
    K_L=Fraction(18369999, 10000000),
    K_U=Fraction(18370001, 10000000),
    c_L=Fraction(899, 1000),
    c_U=Fraction(901, 1000),
    d_L=Fraction(99, 1000),
    d_U=Fraction(101, 1000),
    delta_L=Fraction(9999, 1000000),
    delta_U=Fraction(10001, 1000000),
)


def common_branch_cost(s1, s2, m):
    return (s1 + s2) / 4 + m / 2 + m * m / (4 * (s1 + s2))


def _piece_base(s1, s2, m):
    F = m**3 / 3 - m**2 * s1 / 2 - m**2 * s2 / 2 + s1**3 / 6 + s1**2 * s2 / 2 + s1 * s2**2 / 2 + s2**3 / 6
    R2_no = m * (2 * m * (m - 2) * (-m + s1 - s2 * (m - 1)) + s1**2 * (2 - m) + (m - 2) * (m + s2 * (m - 1)) ** 2) / (2 * (m - 1))
    R2_ov_base = (
        -s1**2
        + s1 * (m**2 * s2 + m**2 - m * s2 - m + 2)
        + (m - 1)
        * (
            s1 * (m * s1 - 2 * m - 2 * s1 + 4) * mp.iv.log((-m + s1 + (2 - s1) * (m - 1)) / (m - 1))
            - s1 * (m * s1 - 2 * m - 2 * s1 + 4) * mp.iv.log(-s1 + s2 + 2)
            + s2 * (m * s2 + 2 * m - 2 * s2 - 4) * mp.iv.log(-s1 + s2 + 2)
            - s2 * (m * s2 + 2 * m - 2 * s2 - 4) * mp.iv.log(-m * s2 - m + 2 * s2 + 2)
            + (m - 2) * mp.iv.log(1 - s1)
            - (m - 2) * mp.iv.log(-m * s2 - m + s2 + 1)
        )
        + (m + s2 * (m - 1)) ** 2
        - (m + s2 * (m - 1)) * (m**2 * s2 + m**2 - m * s2 - m + 2)
    ) / (2 * (m - 1))
    Rmid_neg = m**2 * s2**2 * (4 - m) / 2
    Rcenter = 2 * m * s2 * (m - 2) * (m - s2) / (m - 1)
    R1_no = m * (s1 * (m - 1) * (2 * m + s1 * (m - 1) + 2 * s2) - (m - s2) ** 2 + 2 * (m - s2) * (m + s2)) / (2 * (m - 1))
    R1_ov_base = (
        (m - 1) ** 2
        * (
            s1**2 * (-m**2 + 2 * m - 1)
            - s1 * (2 * m**2 - m * s2 - 3 * m + 2)
            + s1 * (m * s1 + 2 * m - 2 * s1 - 4) * mp.iv.log(s1 - s2 + 2)
            - s1 * (m * s1 + 2 * m - 2 * s1 - 4) * mp.iv.log(-m - s1 * (m - 1) + s1 + 2)
            + s2 * (m * s2 - 2 * m - 2 * s2 + 4) * mp.iv.log((-m * s2 + m + 2 * s2 - 2) / (m - 1))
            - s2 * (m * s2 - 2 * m - 2 * s2 + 4) * mp.iv.log(s1 - s2 + 2)
            + (m - 2) * mp.iv.log((s2 - 1) / (m - 1))
            - (m - 2) * mp.iv.log(s1 + 1)
        )
        - (m - 1) * (m - s2) * (2 * m**2 - m * s2 - 3 * m + 2)
        + (m - s2) ** 2 * (m**2 - 2 * m + 1)
    ) / (2 * (m - 1) ** 2)
    return (F + R2_no + R2_ov_base + Rmid_neg + Rcenter + R1_no + R1_ov_base) / (4 * s1 * s2)


def _piece_gamma(s1, s2, m):
    R2_ov_gamma = (
        s1**2 / 2
        - s1 * (m * s2 + m + 2) / 2
        + s1 * (m * s1 - 2 * m - 2 * s1 + 4) * mp.iv.log((-m + s1 + (2 - s1) * (m - 1)) / (m - 1)) / 2
        - s1 * (m * s1 - 2 * m - 2 * s1 + 4) * mp.iv.log(-s1 + s2 + 2) / 2
        + s2 * (m * s2 + 2 * m - 2 * s2 - 4) * mp.iv.log(-s1 + s2 + 2) / 2
        - s2 * (m * s2 + 2 * m - 2 * s2 - 4) * mp.iv.log(-m * s2 - m + 2 * s2 + 2) / 2
        + (m - 2) * mp.iv.log(1 - s1) / 2
        - (m - 2) * mp.iv.log(-m * s2 - m + s2 + 1) / 2
        - (m + s2 * (m - 1)) ** 2 / 2
        + (m + s2 * (m - 1)) * (m * s2 + m + 2) / 2
    )
    R1_ov_gamma = (
        (m - 1)
        * (
            s1**2 * (m - 1)
            - s1 * (m * s2 - 3 * m + 2)
            + s1 * (m * s1 + 2 * m - 2 * s1 - 4) * mp.iv.log(s1 - s2 + 2)
            - s1 * (m * s1 + 2 * m - 2 * s1 - 4) * mp.iv.log(-m - s1 * (m - 1) + s1 + 2)
            + s2 * (m * s2 - 2 * m - 2 * s2 + 4) * mp.iv.log((-m * s2 + m + 2 * s2 - 2) / (m - 1))
            - s2 * (m * s2 - 2 * m - 2 * s2 + 4) * mp.iv.log(s1 - s2 + 2)
            + (m - 2) * mp.iv.log((s2 - 1) / (m - 1))
            - (m - 2) * mp.iv.log(s1 + 1)
        )
        - (m - s2) ** 2
        - (m - s2) * (m * s2 - 3 * m + 2)
    ) / (2 * (m - 1))
    return (R2_ov_gamma + R1_ov_gamma) / (4 * s1 * s2)


def independent_branch_base(s1, s2, m):
    return _piece_base(s1, s2, m)


def independent_branch_gamma_coeff(s1, s2, m):
    return _piece_gamma(s1, s2, m)


def independent_branch_cost(s1, s2, m, gamma):
    return independent_branch_base(s1, s2, m) + gamma * independent_branch_gamma_coeff(s1, s2, m)


def affine_endpoint_choices(box: ParameterBox):
    return {
        "gamma_choice": box.gamma_L,
        "kappa_cl_choice": box.kappa_L,
        "kappa_ll_choice": 2 * box.kappa_L,
        "lambda_d_choice": box.d_L,
        "lambda_cc_choice": box.c_U,
    }


def final_box_reduced():
    return ReducedBox(
        a_L=FINAL_BOX.a_L,
        a_U=FINAL_BOX.a_U,
        K_L=FINAL_BOX.K_L,
        K_U=FINAL_BOX.K_U,
        delta_L=FINAL_BOX.delta_L,
        delta_U=FINAL_BOX.delta_U,
    )


def final_box_intervals():
    return {
        "a": iv(float(FINAL_BOX.a_L), float(FINAL_BOX.a_U)),
        "K": iv(float(FINAL_BOX.K_L), float(FINAL_BOX.K_U)),
        "delta": iv(float(FINAL_BOX.delta_L), float(FINAL_BOX.delta_U)),
    }


def final_scales():
    params = final_box_intervals()
    s_l = params["a"]
    s_c = (1 - params["delta"]) * params["a"]
    m = 2 - params["K"]
    return s_c, s_l, m


def partition_slack_intervals():
    s_c, s_l, m = final_scales()
    p = 1 - m
    return {
        "local_cell_s_order": s_l - s_c,
        "m_above_s_l": m - s_l,
        "sum_above_m": s_c + s_l - m,
        "left_boundary_order": p * s_l - m + s_c,
        "full_exit_before_zero": m - s_l,
        "right_overage_entry_after_zero": (m - s_l) / p,
        "right_overage_entry_before_s_c": s_c - (m - s_l) / p,
        "dependence_gap": iv(float(FINAL_BOX.c_L - FINAL_BOX.d_U)),
        "positive_delta": iv(float(FINAL_BOX.delta_L)),
    }


def coefficient_intervals():
    s_c, s_l, m = final_scales()
    gamma = float(FINAL_BOX.gamma_L)
    lambda_d = float(FINAL_BOX.d_L)
    lambda_cc = float(FINAL_BOX.c_U)
    return {
        "gcl_kappa": iv(1),
        "gll_kappa": iv(2),
        "gcl_lambda_d": common_branch_cost(s_c, s_l, m) - independent_branch_cost(s_c, s_l, m, gamma),
        "gcl_lambda_cc": independent_branch_cost(s_c, s_c, m, gamma) - common_branch_cost(s_c, s_c, m),
        "gll_lambda_d": common_branch_cost(s_l, s_l, m) - independent_branch_cost(s_l, s_l, m, gamma),
        "gll_lambda_cc": independent_branch_cost(s_c, s_c, m, gamma) - common_branch_cost(s_c, s_c, m),
        "gcl_gamma": (1 - lambda_d) * independent_branch_gamma_coeff(s_c, s_l, m) - (1 - lambda_cc) * independent_branch_gamma_coeff(s_c, s_c, m),
        "gll_gamma": (1 - lambda_d) * independent_branch_gamma_coeff(s_l, s_l, m) - (1 - lambda_cc) * independent_branch_gamma_coeff(s_c, s_c, m),
    }


def symbolic_gap_intervals():
    s_c, s_l, m = final_scales()
    choices = affine_endpoint_choices(FINAL_BOX)
    gamma = float(choices["gamma_choice"])
    lambda_d = float(choices["lambda_d_choice"])
    lambda_cc = float(choices["lambda_cc_choice"])
    g_cl = (
        float(choices["kappa_cl_choice"])
        + lambda_d * common_branch_cost(s_c, s_l, m)
        + (1 - lambda_d) * independent_branch_cost(s_c, s_l, m, gamma)
        - lambda_cc * common_branch_cost(s_c, s_c, m)
        - (1 - lambda_cc) * independent_branch_cost(s_c, s_c, m, gamma)
    )
    g_ll = (
        float(choices["kappa_ll_choice"])
        + lambda_d * common_branch_cost(s_l, s_l, m)
        + (1 - lambda_d) * independent_branch_cost(s_l, s_l, m, gamma)
        - lambda_cc * common_branch_cost(s_c, s_c, m)
        - (1 - lambda_cc) * independent_branch_cost(s_c, s_c, m, gamma)
    )
    return {"G_CL": g_cl, "G_LL": g_ll}


def cl_lc_symmetry_statement() -> str:
    return (
        "The proportional allocation rule and the social operating cost are invariant under the swap "
        "(e_1, e_2, s_1, s_2) -> (e_2, e_1, s_2, s_1). Therefore J_S^P(CL) = J_S^P(LC)."
    )
