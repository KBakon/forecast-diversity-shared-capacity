from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache

import mpmath as mp

from theory_preflight.rule_reversal_local_certificate.src.proportional_exact import FINAL_BOX, iv


mp.iv.dps = 80


@dataclass(frozen=True)
class ValidatedGapResult:
    lower: float
    upper: float
    steps: int


def hull_many(values):
    return mp.iv.mpf([min(float(value.a) for value in values), max(float(value.b) for value in values)])


def proportional_social_cost_interval(e1, e2, K, gamma):
    u = 2 + e1 + e2
    m = 2 - K
    c1 = (K - 1) * e1 - e2 - m
    c2 = (K - 1) * e2 - e1 - m
    full = -(e1 + e2)
    constant = m
    over_1 = m + (1 + gamma) * c1 / u
    over_2 = m + (1 + gamma) * c2 / u
    if u.b <= K.a:
        return full
    if u.a >= K.b:
        if c1.b <= 0 and c2.b <= 0:
            return constant
        if c1.a >= 0 and c2.b <= 0:
            return over_1
        if c2.a >= 0 and c1.b <= 0:
            return over_2
        values = [constant]
        if c1.b > 0:
            values.append(over_1)
        if c2.b > 0:
            values.append(over_2)
        return hull_many(values)
    values = [full, constant]
    if c1.b > 0:
        values.append(over_1)
    if c2.b > 0:
        values.append(over_2)
    return hull_many(values)


def common_branch_weighted_gap(s_c, s_l, K, lambda_d, lambda_cc):
    m = 2 - K
    return lambda_d * ((s_c + s_l) / 4 + m / 2 + m * m / (4 * (s_c + s_l))) - lambda_cc * ((s_c + s_c) / 4 + m / 2 + m * m / (8 * s_c))


@lru_cache(maxsize=None)
def validated_independent_gap_cl(steps: int = 120):
    a = iv(float(FINAL_BOX.a_L), float(FINAL_BOX.a_U))
    K = iv(float(FINAL_BOX.K_L), float(FINAL_BOX.K_U))
    delta = iv(float(FINAL_BOX.delta_L), float(FINAL_BOX.delta_U))
    s_c = (1 - delta) * a
    s_l = a
    gamma = iv(float(FINAL_BOX.gamma_L))
    lambda_d = iv(float(FINAL_BOX.d_L))
    lambda_cc = iv(float(FINAL_BOX.c_U))
    total = iv(0)
    weight = (2 / steps) * (2 / steps) / 4
    for i in range(steps):
        z1 = iv(-1 + 2 * i / steps, -1 + 2 * (i + 1) / steps)
        for j in range(steps):
            z2 = iv(-1 + 2 * j / steps, -1 + 2 * (j + 1) / steps)
            total += (
                (1 - lambda_d) * proportional_social_cost_interval(s_c * z1, s_l * z2, K, gamma)
                - (1 - lambda_cc) * proportional_social_cost_interval(s_c * z1, s_c * z2, K, gamma)
            ) * iv(weight)
    common = common_branch_weighted_gap(s_c, s_l, K, lambda_d, lambda_cc)
    gap = iv(float(FINAL_BOX.kappa_L)) + common + total
    return ValidatedGapResult(lower=float(gap.a), upper=float(gap.b), steps=steps)


@lru_cache(maxsize=None)
def validated_independent_gap_ll(steps: int = 120):
    a = iv(float(FINAL_BOX.a_L), float(FINAL_BOX.a_U))
    K = iv(float(FINAL_BOX.K_L), float(FINAL_BOX.K_U))
    delta = iv(float(FINAL_BOX.delta_L), float(FINAL_BOX.delta_U))
    s_c = (1 - delta) * a
    s_l = a
    gamma = iv(float(FINAL_BOX.gamma_L))
    lambda_d = iv(float(FINAL_BOX.d_L))
    lambda_cc = iv(float(FINAL_BOX.c_U))
    total = iv(0)
    weight = (2 / steps) * (2 / steps) / 4
    for i in range(steps):
        z1 = iv(-1 + 2 * i / steps, -1 + 2 * (i + 1) / steps)
        for j in range(steps):
            z2 = iv(-1 + 2 * j / steps, -1 + 2 * (j + 1) / steps)
            total += (
                (1 - lambda_d) * proportional_social_cost_interval(s_l * z1, s_l * z2, K, gamma)
                - (1 - lambda_cc) * proportional_social_cost_interval(s_c * z1, s_c * z2, K, gamma)
            ) * iv(weight)
    common = lambda_d * ((s_l + s_l) / 4 + (2 - K) / 2 + (2 - K) * (2 - K) / (8 * s_l)) - lambda_cc * ((s_c + s_c) / 4 + (2 - K) / 2 + (2 - K) * (2 - K) / (8 * s_c))
    gap = 2 * iv(float(FINAL_BOX.kappa_L)) + common + total
    return ValidatedGapResult(lower=float(gap.a), upper=float(gap.b), steps=steps)
