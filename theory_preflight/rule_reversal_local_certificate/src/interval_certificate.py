from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path
from typing import Callable

import mpmath as mp

from theory_preflight.rule_reversal_local_certificate.src.models import PROFILES, RULES, ParameterBox


mp.iv.dps = 50


@dataclass(frozen=True)
class IntervalCostProfile:
    unit_1_total: tuple[float, float]
    unit_2_total: tuple[float, float]

    @property
    def system_total(self) -> tuple[float, float]:
        return (self.unit_1_total[0] + self.unit_2_total[0], self.unit_1_total[1] + self.unit_2_total[1])


def iv(value_lo, value_hi=None):
    if value_hi is None:
        value_hi = value_lo
    return mp.iv.mpf([str(float(value_lo)), str(float(value_hi))])


def endpoints(interval_value):
    return (float(interval_value.a), float(interval_value.b))


def hull(left, right):
    return mp.iv.mpf([min(float(left.a), float(right.a)), max(float(left.b), float(right.b))])


def box_intervals(box: ParameterBox):
    return {
        "a": iv(box.a_L, box.a_U),
        "gamma": iv(box.gamma_L, box.gamma_U),
        "kappa": iv(box.kappa_L, box.kappa_U),
        "K": iv(box.K_L, box.K_U),
        "lambda_cc": iv(box.c_L, box.c_U),
        "lambda_d": iv(box.d_L, box.d_U),
        "delta": iv(box.delta_L, box.delta_U),
    }


def profile_scale_intervals(params, profile: str):
    a = params["a"]
    delta = params["delta"]
    a_common = a * (1 - delta)
    if profile == "CC":
        return a_common, a_common, params["lambda_cc"]
    if profile == "CL":
        return a_common, a, params["lambda_d"]
    if profile == "LC":
        return a, a_common, params["lambda_d"]
    return a, a, params["lambda_d"]


def interval_min(left, right):
    if left.b <= right.a:
        return left
    if right.b <= left.a:
        return right
    return hull(left, right)


def interval_max(left, right):
    if left.a >= right.b:
        return left
    if right.a >= left.b:
        return right
    return hull(left, right)


def interval_operating_cost(x, gamma):
    one = iv(1)
    if x.b <= 1.0:
        return one - x
    if x.a >= 1.0:
        return gamma * (x - one)
    return hull(one - x, gamma * (x - one))


def pointwise_interval(rule: str, params, profile: str, z1, z2):
    s1, s2, _ = profile_scale_intervals(params, profile)
    gamma = params["gamma"]
    K = params["K"]
    one = iv(1)
    e1 = s1 * z1
    e2 = s2 * z2
    q1 = one + e1
    q2 = one + e2
    total = q1 + q2
    if rule == "unpooled":
        r = K / 2
        x1 = interval_min(q1, r)
        x2 = interval_min(q2, r)
        return interval_operating_cost(x1, gamma), interval_operating_cost(x2, gamma)
    if rule == "priority":
        x1 = q1
        residual = K - q1
        x2 = interval_min(q2, interval_max(residual, iv(0)))
        return interval_operating_cost(x1, gamma), interval_operating_cost(x2, gamma)
    if rule == "proportional":
        full_x1 = q1
        full_x2 = q2
        rat_x1 = K * q1 / total
        rat_x2 = K * q2 / total
        if total.b <= K.a:
            return interval_operating_cost(full_x1, gamma), interval_operating_cost(full_x2, gamma)
        if total.a >= K.b:
            return interval_operating_cost(rat_x1, gamma), interval_operating_cost(rat_x2, gamma)
        return (
            hull(interval_operating_cost(full_x1, gamma), interval_operating_cost(rat_x1, gamma)),
            hull(interval_operating_cost(full_x2, gamma), interval_operating_cost(rat_x2, gamma)),
        )
    r = K / 2
    low1 = q1.b <= r.a
    high1 = q1.a >= r.b
    low2 = q2.b <= r.a
    high2 = q2.a >= r.b
    full_x1 = q1
    full_x2 = q2
    high_x1 = r
    high_x2 = r
    swap_x1 = K - q2
    swap_x2 = K - q1
    if low1 and low2:
        return interval_operating_cost(full_x1, gamma), interval_operating_cost(full_x2, gamma)
    if high1 and high2:
        return interval_operating_cost(high_x1, gamma), interval_operating_cost(high_x2, gamma)
    if high1 and low2:
        if total.b <= K.a:
            return interval_operating_cost(full_x1, gamma), interval_operating_cost(full_x2, gamma)
        if total.a >= K.b:
            return interval_operating_cost(swap_x1, gamma), interval_operating_cost(full_x2, gamma)
        return (
            hull(interval_operating_cost(full_x1, gamma), interval_operating_cost(swap_x1, gamma)),
            interval_operating_cost(full_x2, gamma),
        )
    if low1 and high2:
        if total.b <= K.a:
            return interval_operating_cost(full_x1, gamma), interval_operating_cost(full_x2, gamma)
        if total.a >= K.b:
            return interval_operating_cost(full_x1, gamma), interval_operating_cost(swap_x2, gamma)
        return (
            interval_operating_cost(full_x1, gamma),
            hull(interval_operating_cost(full_x2, gamma), interval_operating_cost(swap_x2, gamma)),
        )
    return (
        hull(interval_operating_cost(full_x1, gamma), interval_operating_cost(high_x1, gamma),),
        hull(interval_operating_cost(full_x2, gamma), interval_operating_cost(high_x2, gamma),),
    )


def common_expectation_interval(rule: str, params, profile: str, *, steps: int = 256):
    total_1 = iv(0)
    total_2 = iv(0)
    for index in range(steps):
        left = -1 + 2 * index / steps
        right = -1 + 2 * (index + 1) / steps
        z = iv(left, right)
        c1, c2 = pointwise_interval(rule, params, profile, z, z)
        weight = iv(right - left) / 2
        total_1 += c1 * weight
        total_2 += c2 * weight
    return total_1, total_2


def independent_expectation_interval(rule: str, params, profile: str, *, steps: int = 64):
    total_1 = iv(0)
    total_2 = iv(0)
    for i in range(steps):
        left_1 = -1 + 2 * i / steps
        right_1 = -1 + 2 * (i + 1) / steps
        z1 = iv(left_1, right_1)
        for j in range(steps):
            left_2 = -1 + 2 * j / steps
            right_2 = -1 + 2 * (j + 1) / steps
            z2 = iv(left_2, right_2)
            c1, c2 = pointwise_interval(rule, params, profile, z1, z2)
            weight = iv((right_1 - left_1) * (right_2 - left_2) / 4)
            total_1 += c1 * weight
            total_2 += c2 * weight
    return total_1, total_2


def all_profile_cost_intervals(box: ParameterBox, *, common_steps: int = 256, independent_steps: int = 64):
    params = box_intervals(box)
    output = {}
    for rule in RULES:
        rule_costs = {}
        for profile in PROFILES:
            _, _, lam = profile_scale_intervals(params, profile)
            common_1, common_2 = common_expectation_interval(rule, params, profile, steps=common_steps)
            indep_1, indep_2 = independent_expectation_interval(rule, params, profile, steps=independent_steps)
            total_1 = lam * common_1 + (iv(1) - lam) * indep_1
            total_2 = lam * common_2 + (iv(1) - lam) * indep_2
            if profile[0] == "L":
                total_1 += params["kappa"]
            if profile[1] == "L":
                total_2 += params["kappa"]
            rule_costs[profile] = IntervalCostProfile(
                unit_1_total=endpoints(total_1),
                unit_2_total=endpoints(total_2),
            )
        output[rule] = rule_costs
    return output


def margin_bounds(cost_intervals):
    bounds = {}
    for rule, rule_costs in cost_intervals.items():
        row = {}
        for profile, values in rule_costs.items():
            d1 = ("L" if profile[0] == "C" else "C") + profile[1]
            d2 = profile[0] + ("L" if profile[1] == "C" else "C")
            row[(profile, "unit1")] = (
                rule_costs[d1].unit_1_total[0] - values.unit_1_total[1],
                rule_costs[d1].unit_1_total[1] - values.unit_1_total[0],
            )
            row[(profile, "unit2")] = (
                rule_costs[d2].unit_2_total[0] - values.unit_2_total[1],
                rule_costs[d2].unit_2_total[1] - values.unit_2_total[0],
            )
        bounds[rule] = row
    return bounds


def planner_margin_bounds(cost_intervals):
    bounds = {}
    for rule, rule_costs in cost_intervals.items():
        row = {}
        for profile, values in rule_costs.items():
            system_low = values.system_total[0]
            system_high = values.system_total[1]
            for rival, other in rule_costs.items():
                if rival == profile:
                    continue
                row[(profile, rival)] = (
                    other.system_total[0] - system_high,
                    other.system_total[1] - system_low,
                )
        bounds[rule] = row
    return bounds
