from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction

from numpy.polynomial.legendre import leggauss

from theory_preflight.rule_reversal_local_certificate.src.models import PROFILES, RULES, ParameterPoint
from theory_preflight.src.allocation_rules import get_rule
from theory_preflight.src.state_enumeration import operating_cost


@dataclass(frozen=True)
class CostProfile:
    unit_1_operating: float
    unit_2_operating: float
    unit_1_total: float
    unit_2_total: float

    @property
    def system_total(self) -> float:
        return self.unit_1_total + self.unit_2_total


def profile_scales(point: ParameterPoint, profile: str):
    if profile == "CC":
        return float(point.a_common), float(point.a_common), float(point.lambda_cc)
    if profile == "CL":
        return float(point.a_common), float(point.a), float(point.lambda_d)
    if profile == "LC":
        return float(point.a), float(point.a_common), float(point.lambda_d)
    return float(point.a), float(point.a), float(point.lambda_d)


def _gauss_nodes(n: int):
    nodes, weights = leggauss(n)
    return nodes.tolist(), weights.tolist()


def direct_expected_operating_costs(
    rule: str,
    point: ParameterPoint,
    profile: str,
    *,
    n_common: int = 80,
    n_independent: int = 40,
):
    s1, s2, lam = profile_scales(point, profile)
    K = float(point.K)
    gamma = float(point.gamma)
    common_1 = 0.0
    common_2 = 0.0
    nodes, weights = _gauss_nodes(n_common)
    for z, w in zip(nodes, weights):
        e1 = s1 * z
        e2 = s2 * z
        x1, x2 = get_rule(rule)(1.0 + e1, 1.0 + e2, K)
        common_1 += 0.5 * w * float(operating_cost(x1, demand=1, shortage_cost=1, holding_cost=gamma))
        common_2 += 0.5 * w * float(operating_cost(x2, demand=1, shortage_cost=1, holding_cost=gamma))
    independent_1 = 0.0
    independent_2 = 0.0
    nodes_i, weights_i = _gauss_nodes(n_independent)
    for z1, w1 in zip(nodes_i, weights_i):
        e1 = s1 * z1
        for z2, w2 in zip(nodes_i, weights_i):
            e2 = s2 * z2
            x1, x2 = get_rule(rule)(1.0 + e1, 1.0 + e2, K)
            independent_1 += 0.25 * w1 * w2 * float(operating_cost(x1, demand=1, shortage_cost=1, holding_cost=gamma))
            independent_2 += 0.25 * w1 * w2 * float(operating_cost(x2, demand=1, shortage_cost=1, holding_cost=gamma))
    return (
        lam * common_1 + (1.0 - lam) * independent_1,
        lam * common_2 + (1.0 - lam) * independent_2,
    )


def total_costs_by_profile(point: ParameterPoint, *, n_common: int = 80, n_independent: int = 40):
    output = {}
    for rule in RULES:
        rule_costs = {}
        for profile in PROFILES:
            c1, c2 = direct_expected_operating_costs(
                rule,
                point,
                profile,
                n_common=n_common,
                n_independent=n_independent,
            )
            k1 = float(point.kappa) if profile[0] == "L" else 0.0
            k2 = float(point.kappa) if profile[1] == "L" else 0.0
            rule_costs[profile] = CostProfile(
                unit_1_operating=c1,
                unit_2_operating=c2,
                unit_1_total=c1 + k1,
                unit_2_total=c2 + k2,
            )
        output[rule] = rule_costs
    return output


def classify_equilibria(costs):
    equilibrium_sets = {}
    planner_sets = {}
    for rule, rule_costs in costs.items():
        equilibria = []
        best_system = min(profile.system_total for profile in rule_costs.values())
        planners = [profile for profile, values in rule_costs.items() if abs(values.system_total - best_system) <= 1e-12]
        for profile, values in rule_costs.items():
            d1 = ("L" if profile[0] == "C" else "C") + profile[1]
            d2 = profile[0] + ("L" if profile[1] == "C" else "C")
            if rule_costs[d1].unit_1_total < values.unit_1_total - 1e-12:
                continue
            if rule_costs[d2].unit_2_total < values.unit_2_total - 1e-12:
                continue
            equilibria.append(profile)
        equilibrium_sets[rule] = equilibria
        planner_sets[rule] = planners
    return equilibrium_sets, planner_sets


def unilateral_margins(costs):
    margins = {}
    for rule, rule_costs in costs.items():
        row = {}
        for profile, values in rule_costs.items():
            d1 = ("L" if profile[0] == "C" else "C") + profile[1]
            d2 = profile[0] + ("L" if profile[1] == "C" else "C")
            row[(profile, "unit1")] = rule_costs[d1].unit_1_total - values.unit_1_total
            row[(profile, "unit2")] = rule_costs[d2].unit_2_total - values.unit_2_total
        margins[rule] = row
    return margins


def planner_margins(costs):
    margins = {}
    for rule, rule_costs in costs.items():
        row = {}
        for profile, values in rule_costs.items():
            for rival, other in rule_costs.items():
                if rival == profile:
                    continue
                row[(profile, rival)] = other.system_total - values.system_total
        margins[rule] = row
    return margins

