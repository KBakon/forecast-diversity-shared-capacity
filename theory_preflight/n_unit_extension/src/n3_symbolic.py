from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from math import comb

import sympy as sp


a, delta, gamma, kappa, r, lambda_cc, lambda_d = sp.symbols(
    "a delta gamma kappa r lambda_cc lambda_d",
    positive=True,
)
s_common = (sp.Integer(1) - delta) * a
s_local = a

NONLINEAR_SYMBOLS = (a, delta, r)
AFFINE_SYMBOLS = (gamma, kappa, lambda_cc, lambda_d)
ALL_SYMBOLS = NONLINEAR_SYMBOLS + AFFINE_SYMBOLS


@dataclass(frozen=True)
class N3StateFormula:
    common_load: int
    h_common: int
    h_local: int
    counts: dict[str, int]
    probability: sp.Expr
    total_unused: sp.Expr
    total_excess: sp.Expr
    gap_v_minus_u: sp.Expr
    branch_class: str
    shipments: dict[str, sp.Expr]
    operating_costs: dict[str, sp.Expr]
    system_operating_cost: sp.Expr


def q_common_high() -> sp.Expr:
    return sp.Integer(1) + s_common


def q_common_low() -> sp.Expr:
    return sp.Integer(1) - s_common


def q_local_high() -> sp.Expr:
    return sp.Integer(1) + s_local


def q_local_low() -> sp.Expr:
    return sp.Integer(1) - s_local


def low_unused(scale: sp.Expr) -> sp.Expr:
    return r - sp.Integer(1) + scale


def high_excess(scale: sp.Expr) -> sp.Expr:
    return sp.Integer(1) + scale - r


def count_probability(common_load: int, h_common: int, h_local: int) -> sp.Expr:
    num_local = 3 - common_load
    probability = sp.Integer(0)
    if (h_common, h_local) == (common_load, num_local):
        probability += lambda_d / 2
    if (h_common, h_local) == (0, 0):
        probability += lambda_d / 2
    if common_load == 0:
        probability += (lambda_cc - lambda_d) * sp.Rational(comb(num_local, h_local), 2**num_local)
    elif h_common in {0, common_load}:
        probability += (lambda_cc - lambda_d) * sp.Rational(1, 2) * sp.Rational(comb(num_local, h_local), 2**num_local)
    probability += (sp.Integer(1) - lambda_cc) * sp.Rational(comb(common_load, h_common), 2**common_load) * sp.Rational(
        comb(num_local, h_local),
        2**num_local,
    )
    return sp.simplify(sp.expand(probability))


def state_counts(common_load: int, h_common: int, h_local: int) -> dict[str, int]:
    return {
        "CH": h_common,
        "CL": common_load - h_common,
        "LH": h_local,
        "LL": 3 - common_load - h_local,
    }


def total_unused_from_counts(counts: dict[str, int]) -> sp.Expr:
    return sp.expand(counts["CL"] * low_unused(s_common) + counts["LL"] * low_unused(s_local))


def total_excess_from_counts(counts: dict[str, int]) -> sp.Expr:
    return sp.expand(counts["CH"] * high_excess(s_common) + counts["LH"] * high_excess(s_local))


def branch_class(common_load: int, h_common: int, h_local: int) -> str:
    counts = state_counts(common_load, h_common, h_local)
    total_high = counts["CH"] + counts["LH"]
    if total_high == 0:
        return "no_receiver"
    if total_high == 3:
        return "no_donor"
    return "u_lt_v"


def shipment_formulas(common_load: int, h_common: int, h_local: int) -> dict[str, sp.Expr]:
    counts = state_counts(common_load, h_common, h_local)
    U = total_unused_from_counts(counts)
    V = total_excess_from_counts(counts)
    q_ch = q_common_high()
    q_cl = q_common_low()
    q_lh = q_local_high()
    q_ll = q_local_low()
    state_branch = branch_class(common_load, h_common, h_local)
    if state_branch == "no_receiver":
        return {"CH": r, "CL": q_cl, "LH": r, "LL": q_ll}
    if state_branch == "no_donor":
        return {"CH": r, "CL": q_cl, "LH": r, "LL": q_ll}
    return {
        "CH": sp.simplify(r + high_excess(s_common) * U / V),
        "CL": q_cl,
        "LH": sp.simplify(r + high_excess(s_local) * U / V),
        "LL": q_ll,
    }


def operating_cost_formulas(common_load: int, h_common: int, h_local: int) -> dict[str, sp.Expr]:
    counts = state_counts(common_load, h_common, h_local)
    shipments = shipment_formulas(common_load, h_common, h_local)
    total_high = counts["CH"] + counts["LH"]
    costs: dict[str, sp.Expr] = {
        "CL": s_common,
        "LL": s_local,
    }
    if total_high == 0:
        costs["CH"] = gamma * (shipments["CH"] - 1)
        costs["LH"] = gamma * (shipments["LH"] - 1)
        return {key: sp.simplify(value) for key, value in costs.items()}
    if total_high == 3:
        shortage = sp.Integer(1) - r
        costs["CH"] = shortage
        costs["LH"] = shortage
        return {key: sp.simplify(value) for key, value in costs.items()}
    if total_high == 1:
        if counts["CH"] == 1:
            costs["CH"] = sp.simplify(gamma * (shipments["CH"] - 1))
            costs["LH"] = sp.Integer(1) - shipments["LH"]
        else:
            costs["CH"] = sp.Integer(1) - shipments["CH"]
            costs["LH"] = sp.simplify(gamma * (shipments["LH"] - 1))
        return {key: sp.simplify(value) for key, value in costs.items()}
    costs["CH"] = sp.simplify(sp.Integer(1) - shipments["CH"])
    costs["LH"] = sp.simplify(sp.Integer(1) - shipments["LH"])
    return costs


def state_formula(common_load: int, h_common: int, h_local: int) -> N3StateFormula:
    counts = state_counts(common_load, h_common, h_local)
    U = total_unused_from_counts(counts)
    V = total_excess_from_counts(counts)
    shipments = shipment_formulas(common_load, h_common, h_local)
    operating_costs = operating_cost_formulas(common_load, h_common, h_local)
    system_cost = sp.simplify(
        counts["CH"] * operating_costs["CH"]
        + counts["CL"] * operating_costs["CL"]
        + counts["LH"] * operating_costs["LH"]
        + counts["LL"] * operating_costs["LL"]
    )
    return N3StateFormula(
        common_load=common_load,
        h_common=h_common,
        h_local=h_local,
        counts=counts,
        probability=count_probability(common_load, h_common, h_local),
        total_unused=sp.simplify(U),
        total_excess=sp.simplify(V),
        gap_v_minus_u=sp.simplify(V - U),
        branch_class=branch_class(common_load, h_common, h_local),
        shipments=shipments,
        operating_costs=operating_costs,
        system_operating_cost=system_cost,
    )


def all_state_formulas() -> list[N3StateFormula]:
    formulas: list[N3StateFormula] = []
    for common_load in range(4):
        for h_common in range(common_load + 1):
            for h_local in range(4 - common_load):
                formulas.append(state_formula(common_load, h_common, h_local))
    return formulas


def expected_cost_formulas(common_load: int) -> dict[str, sp.Expr]:
    c_total = sp.Integer(0)
    l_total = sp.Integer(0)
    total_operating = sp.Integer(0)
    num_local = 3 - common_load
    for h_common in range(common_load + 1):
        for h_local in range(num_local + 1):
            state = state_formula(common_load, h_common, h_local)
            if common_load > 0:
                c_total += state.probability * (
                    h_common * state.operating_costs["CH"] + (common_load - h_common) * state.operating_costs["CL"]
                ) / common_load
            if num_local > 0:
                l_total += state.probability * (
                    h_local * state.operating_costs["LH"] + (num_local - h_local) * state.operating_costs["LL"]
                ) / num_local
            total_operating += state.probability * state.system_operating_cost
    result = {
        "total_operating": sp.simplify(sp.expand(total_operating)),
        "system_cost": sp.simplify(sp.expand(total_operating + num_local * kappa)),
    }
    if common_load > 0:
        result["c_cost"] = sp.simplify(sp.expand(c_total))
    if num_local > 0:
        result["l_cost"] = sp.simplify(sp.expand(l_total))
    return result


def gap_formulas() -> dict[str, sp.Expr]:
    loads = {m: expected_cost_formulas(m) for m in range(4)}
    formulas: dict[str, sp.Expr] = {}
    for m in range(4):
        if m > 0:
            formulas[f"eq_no_C_to_L_m{m}"] = sp.simplify(sp.expand(kappa + loads[m - 1]["l_cost"] - loads[m]["c_cost"]))
        if m < 3:
            formulas[f"eq_no_L_to_C_m{m}"] = sp.simplify(sp.expand(loads[m + 1]["c_cost"] - (kappa + loads[m]["l_cost"])))
    for m in (0, 1, 3):
        formulas[f"planner_P{m}"] = sp.simplify(sp.expand(loads[m]["system_cost"] - loads[2]["system_cost"]))
    formulas["wedge_G_P_3"] = sp.simplify(sp.expand(loads[3]["c_cost"] - loads[2]["l_cost"]))
    formulas["wedge_G_S_3"] = sp.simplify(sp.expand(3 * loads[3]["c_cost"] - (2 * loads[2]["c_cost"] + loads[2]["l_cost"])))
    formulas["wedge_E_3"] = sp.simplify(sp.expand(formulas["wedge_G_S_3"] - formulas["wedge_G_P_3"]))
    return formulas


def coefficient_map(expr: sp.Expr, variable: sp.Symbol) -> tuple[sp.Expr, sp.Expr]:
    expanded = sp.expand(expr)
    coefficient = sp.diff(expanded, variable)
    remainder = sp.simplify(sp.expand(expanded.subs(variable, 0)))
    return sp.simplify(sp.expand(coefficient)), remainder
