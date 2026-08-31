from __future__ import annotations

from dataclasses import dataclass

import sympy as sp

from theory_preflight.src.primitives import ARCHITECTURE_PROFILES, ModelParameters, unit_architecture_cost
from theory_preflight.src.state_enumeration import expected_private_costs_from_enumeration
from theory_preflight.src.symbolic_costs import normalized_cost_matrix, normalized_system_costs


def unilateral_deviation(profile: str, unit_index: int) -> str:
    replacement = "L" if profile[unit_index] == "C" else "C"
    if unit_index == 0:
        return replacement + profile[1]
    return profile[0] + replacement


def pure_nash_conditions(rule: str) -> dict[str, list[tuple[str, sp.Expr, sp.Expr]]]:
    cost_matrix = normalized_cost_matrix(rule)
    conditions: dict[str, list[tuple[str, sp.Expr, sp.Expr]]] = {}
    for profile in ARCHITECTURE_PROFILES:
        profile_conditions: list[tuple[str, sp.Expr, sp.Expr]] = []
        for unit_index in (0, 1):
            deviation = unilateral_deviation(profile, unit_index)
            lhs = cost_matrix[profile][unit_index]
            rhs = cost_matrix[deviation][unit_index]
            label = f"Unit {unit_index + 1}: {profile} <= {deviation}"
            profile_conditions.append((label, lhs, rhs))
        conditions[profile] = profile_conditions
    return conditions


def planner_conditions(rule: str) -> dict[str, list[tuple[str, sp.Expr, sp.Expr]]]:
    costs = normalized_system_costs(rule)
    conditions: dict[str, list[tuple[str, sp.Expr, sp.Expr]]] = {}
    for profile in ARCHITECTURE_PROFILES:
        profile_conditions: list[tuple[str, sp.Expr, sp.Expr]] = []
        for rival in ARCHITECTURE_PROFILES:
            if rival == profile:
                continue
            profile_conditions.append((f"{profile} <= {rival}", costs[profile], costs[rival]))
        conditions[profile] = profile_conditions
    return conditions


def classify_pure_equilibria(rule: str, params: ModelParameters) -> dict[str, object]:
    costs = {
        profile: expected_private_costs_from_enumeration(profile, rule, params)
        for profile in ARCHITECTURE_PROFILES
    }
    equilibria: list[str] = []
    strict_equilibria: list[str] = []
    for profile in ARCHITECTURE_PROFILES:
        weak_ok = True
        strict_ok = True
        for unit_index in (0, 1):
            deviation = unilateral_deviation(profile, unit_index)
            current = costs[profile][unit_index]
            deviating = costs[deviation][unit_index]
            diff = sp.simplify(deviating - current)
            if diff.is_number:
                if diff < 0:
                    weak_ok = False
                if diff <= 0:
                    strict_ok = False
            else:
                raise ValueError("Numerical classification requires numeric parameters.")
        if weak_ok:
            equilibria.append(profile)
        if strict_ok:
            strict_equilibria.append(profile)
    if not equilibria:
        equilibrium_type = "no pure equilibrium"
    elif len(equilibria) == 1:
        equilibrium_type = "unique pure equilibrium"
    else:
        equilibrium_type = "multiple pure equilibria"
    return {
        "equilibria": equilibria,
        "strict_equilibria": strict_equilibria,
        "equilibrium_type": equilibrium_type,
        "costs": costs,
    }


def classify_planner_profiles(rule: str, params: ModelParameters) -> dict[str, object]:
    private = {
        profile: expected_private_costs_from_enumeration(profile, rule, params)
        for profile in ARCHITECTURE_PROFILES
    }
    system = {profile: sp.simplify(costs[0] + costs[1]) for profile, costs in private.items()}
    best_value = min(system.values())
    minimizers = [profile for profile, value in system.items() if value == best_value]
    return {
        "system_costs": system,
        "minimizers": minimizers,
        "unique_minimizer": minimizers[0] if len(minimizers) == 1 else None,
    }

