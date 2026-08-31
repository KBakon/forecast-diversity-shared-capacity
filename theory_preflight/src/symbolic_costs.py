from __future__ import annotations

from functools import lru_cache

import sympy as sp

from theory_preflight.src.primitives import ARCHITECTURE_PROFILES, RULES, a, gamma, kappa, K


def _pw(*branches):
    return sp.Piecewise(*branches)


@lru_cache(maxsize=None)
def high_state_cost():
    return _pw(
        (1 - K / 2, K < 2),
        (gamma * (K / 2 - 1), K < 2 * (1 + a)),
        (gamma * a, True),
    )


@lru_cache(maxsize=None)
def low_state_cost():
    return _pw(
        (1 - K / 2, K < 2 * (1 - a)),
        (a, True),
    )


@lru_cache(maxsize=None)
def pooled_mixed_high_cost():
    return _pw(
        (1 - K / 2, K < 2 * (1 - a)),
        (2 - a - K, K < 2 - a),
        (gamma * (K - 2 + a), K < 2),
        (gamma * a, True),
    )


@lru_cache(maxsize=None)
def pooled_mixed_low_cost():
    return low_state_cost()


@lru_cache(maxsize=None)
def proportional_mixed_high_cost():
    return _pw(
        (1 - K * (1 + a) / 2, K < sp.Rational(2, 1) / (1 + a)),
        (gamma * (K * (1 + a) / 2 - 1), K < 2),
        (gamma * a, True),
    )


@lru_cache(maxsize=None)
def proportional_mixed_low_cost():
    return _pw(
        (1 - K * (1 - a) / 2, K < 2),
        (a, True),
    )


@lru_cache(maxsize=None)
def priority_unit_1_high_cost():
    return _pw(
        (1 - K, K < 1),
        (gamma * (K - 1), K < 1 + a),
        (gamma * a, True),
    )


@lru_cache(maxsize=None)
def priority_unit_1_low_cost():
    return _pw(
        (1 - K, K < 1 - a),
        (a, True),
    )


@lru_cache(maxsize=None)
def priority_unit_2_hh_cost():
    return _pw(
        (1, K < 1 + a),
        (2 + a - K, K < 2 + a),
        (gamma * (K - 2 - a), K < 2 * (1 + a)),
        (gamma * a, True),
    )


@lru_cache(maxsize=None)
def priority_unit_2_hl_cost():
    return _pw(
        (1, K < 1 + a),
        (2 + a - K, K < 2),
        (a, True),
    )


@lru_cache(maxsize=None)
def priority_unit_2_lh_cost():
    return _pw(
        (1, K < 1 - a),
        (2 - a - K, K < 2 - a),
        (gamma * (K - 2 + a), K < 2),
        (gamma * a, True),
    )


@lru_cache(maxsize=None)
def priority_unit_2_ll_cost():
    return _pw(
        (1, K < 1 - a),
        (2 - a - K, K < 2 * (1 - a)),
        (a, True),
    )


@lru_cache(maxsize=None)
def rule_breakpoints(rule: str) -> list[sp.Expr]:
    if rule == "proportional":
        return [2 * (1 - a), sp.Rational(2, 1) / (1 + a), sp.Integer(2), 2 * (1 + a)]
    if rule == "priority":
        return [1 - a, 1, 1 + a, 2 * (1 - a), 2 - a, 2, 2 + a, 2 * (1 + a)]
    if rule == "pooled":
        return [2 * (1 - a), 2 - a, 2, 2 * (1 + a)]
    if rule == "unpooled":
        return [2 * (1 - a), 2, 2 * (1 + a)]
    raise KeyError(rule)


@lru_cache(maxsize=None)
def normalized_operating_costs(rule: str) -> dict[str, tuple[sp.Expr, sp.Expr]]:
    if rule == "unpooled":
        cc = sp.simplify((high_state_cost() + low_state_cost()) / 2)
        non_cc = cc
        return {"CC": (cc, cc), "NONCC": (non_cc, non_cc)}

    if rule == "pooled":
        cc = sp.simplify((high_state_cost() + low_state_cost()) / 2)
        non_cc = sp.simplify(
            (high_state_cost() + pooled_mixed_high_cost() + pooled_mixed_low_cost() + low_state_cost()) / 4
        )
        return {"CC": (cc, cc), "NONCC": (non_cc, non_cc)}

    if rule == "proportional":
        cc = sp.simplify((high_state_cost() + low_state_cost()) / 2)
        non_cc = sp.simplify(
            (
                high_state_cost()
                + proportional_mixed_high_cost()
                + proportional_mixed_low_cost()
                + low_state_cost()
            )
            / 4
        )
        return {"CC": (cc, cc), "NONCC": (non_cc, non_cc)}

    if rule == "priority":
        unit_1_cc = sp.simplify((priority_unit_1_high_cost() + priority_unit_1_low_cost()) / 2)
        unit_2_cc = sp.simplify((priority_unit_2_hh_cost() + priority_unit_2_ll_cost()) / 2)
        unit_1_non_cc = unit_1_cc
        unit_2_non_cc = sp.simplify(
            (
                priority_unit_2_hh_cost()
                + priority_unit_2_hl_cost()
                + priority_unit_2_lh_cost()
                + priority_unit_2_ll_cost()
            )
            / 4
        )
        return {"CC": (unit_1_cc, unit_2_cc), "NONCC": (unit_1_non_cc, unit_2_non_cc)}

    raise KeyError(rule)


@lru_cache(maxsize=None)
def normalized_private_costs(rule: str, profile: str) -> tuple[sp.Expr, sp.Expr]:
    operating = normalized_operating_costs(rule)
    if profile == "CC":
        return operating["CC"]
    non_1, non_2 = operating["NONCC"]
    return (
        sp.simplify(non_1 + (kappa if profile[0] == "L" else 0)),
        sp.simplify(non_2 + (kappa if profile[1] == "L" else 0)),
    )


@lru_cache(maxsize=None)
def normalized_system_cost(rule: str, profile: str) -> sp.Expr:
    private_1, private_2 = normalized_private_costs(rule, profile)
    return sp.simplify(private_1 + private_2)


@lru_cache(maxsize=None)
def normalized_cost_matrix(rule: str) -> dict[str, tuple[sp.Expr, sp.Expr]]:
    return {profile: normalized_private_costs(rule, profile) for profile in ARCHITECTURE_PROFILES}


@lru_cache(maxsize=None)
def normalized_system_costs(rule: str) -> dict[str, sp.Expr]:
    return {profile: normalized_system_cost(rule, profile) for profile in ARCHITECTURE_PROFILES}
