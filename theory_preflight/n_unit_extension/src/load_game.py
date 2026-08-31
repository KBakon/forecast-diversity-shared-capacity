from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction

from .count_formulas import expected_costs_by_load, expected_unpooled_costs_by_load, private_social_gains_at_all_common
from .primitives import NUnitParameters


@dataclass(frozen=True)
class LoadSummary:
    common_load: int
    c_cost: Fraction | None
    l_cost: Fraction | None
    total_operating: Fraction
    system_cost: Fraction


def load_summaries(params: NUnitParameters, *, pooled: bool = True) -> list[LoadSummary]:
    rows: list[LoadSummary] = []
    for common_load in range(params.num_units + 1):
        costs = expected_costs_by_load(params, common_load) if pooled else expected_unpooled_costs_by_load(params, common_load)
        rows.append(
            LoadSummary(
                common_load=common_load,
                c_cost=costs.get("c_cost"),
                l_cost=costs.get("l_cost"),
                total_operating=costs["total_operating"],
                system_cost=costs["system_cost"],
            )
        )
    return rows


def equilibrium_loads(params: NUnitParameters, *, pooled: bool = True) -> list[int]:
    summaries = {row.common_load: row for row in load_summaries(params, pooled=pooled)}
    equilibria: list[int] = []
    for common_load in range(params.num_units + 1):
        left_ok = True
        right_ok = True
        if common_load > 0:
            current_c = summaries[common_load].c_cost
            dev_l = summaries[common_load - 1].l_cost
            assert current_c is not None
            assert dev_l is not None
            left_ok = current_c <= params.kappa + dev_l
        if common_load < params.num_units:
            current_l = summaries[common_load].l_cost
            dev_c = summaries[common_load + 1].c_cost
            assert current_l is not None
            assert dev_c is not None
            right_ok = params.kappa + current_l <= dev_c
        if left_ok and right_ok:
            equilibria.append(common_load)
    return equilibria


def planner_loads(params: NUnitParameters, *, pooled: bool = True) -> list[int]:
    rows = load_summaries(params, pooled=pooled)
    best = min(row.system_cost for row in rows)
    return [row.common_load for row in rows if row.system_cost == best]


def adjacent_planner_difference(params: NUnitParameters, common_load: int, *, pooled: bool = True) -> Fraction:
    rows = {row.common_load: row for row in load_summaries(params, pooled=pooled)}
    if common_load <= 0 or common_load > params.num_units:
        raise ValueError("common_load must lie in {1, ..., N}")
    return rows[common_load - 1].system_cost - rows[common_load].system_cost


def all_common_private_social_gains(params: NUnitParameters, *, pooled: bool = True) -> dict[str, Fraction]:
    return private_social_gains_at_all_common(params, pooled=pooled)
