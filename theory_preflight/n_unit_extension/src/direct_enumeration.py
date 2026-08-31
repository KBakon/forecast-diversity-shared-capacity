from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from itertools import product

from .allocation import pooled_allocation_from_type_counts
from .count_formulas import operating_cost, type_orders
from .primitives import NUnitParameters


@dataclass(frozen=True)
class DirectStateRow:
    branch: str
    standardized_draws: tuple[int, ...]
    probability: Fraction
    shipments: tuple[Fraction, ...]
    operating_costs: tuple[Fraction, ...]


def _pooled_unit_costs(params: NUnitParameters, is_common: list[bool], signs: tuple[int, ...]) -> tuple[Fraction, ...]:
    orders_by_unit: list[Fraction] = []
    counts = {"CH": 0, "CL": 0, "LH": 0, "LL": 0}
    for common, sign in zip(is_common, signs, strict=True):
        if common:
            label = "CH" if sign > 0 else "CL"
        else:
            label = "LH" if sign > 0 else "LL"
        counts[label] += 1
        orders_by_unit.append(type_orders(params)[label])
    allocation = pooled_allocation_from_type_counts(
        reservation=params.reservation,
        counts=counts,
        orders=type_orders(params),
    )
    shipments: list[Fraction] = []
    operating_costs: list[Fraction] = []
    for common, sign in zip(is_common, signs, strict=True):
        if common:
            label = "CH" if sign > 0 else "CL"
        else:
            label = "LH" if sign > 0 else "LL"
        shipment = allocation.by_type[label].shipment
        shipments.append(shipment)
        operating_costs.append(operating_cost(shipment, params.gamma))
    return tuple(shipments), tuple(operating_costs)


def direct_state_rows(params: NUnitParameters, common_load: int) -> list[DirectStateRow]:
    num_local = params.num_units - common_load
    is_common = [True] * common_load + [False] * num_local
    rows: list[DirectStateRow] = []

    for sign in (-1, 1):
        signs = tuple([sign] * params.num_units)
        shipments, operating_costs = _pooled_unit_costs(params, is_common, signs)
        rows.append(
            DirectStateRow(
                branch="global_common",
                standardized_draws=signs,
                probability=params.lambda_d / 2,
                shipments=shipments,
                operating_costs=operating_costs,
            )
        )

    c_common_weight = params.lambda_cc - params.lambda_d
    for c_sign in (-1, 1):
        for local_signs in product((-1, 1), repeat=num_local):
            signs = tuple([c_sign] * common_load + list(local_signs))
            shipments, operating_costs = _pooled_unit_costs(params, is_common, signs)
            rows.append(
                DirectStateRow(
                    branch="c_common_only",
                    standardized_draws=signs,
                    probability=c_common_weight / Fraction(2 ** (num_local + 1), 1),
                    shipments=shipments,
                    operating_costs=operating_costs,
                )
            )

    independent_weight = Fraction(1, 1) - params.lambda_cc
    for signs in product((-1, 1), repeat=params.num_units):
        shipments, operating_costs = _pooled_unit_costs(params, is_common, signs)
        rows.append(
            DirectStateRow(
                branch="fully_independent",
                standardized_draws=tuple(signs),
                probability=independent_weight / Fraction(2**params.num_units, 1),
                shipments=shipments,
                operating_costs=operating_costs,
            )
        )

    return rows


def direct_expected_costs_by_load(params: NUnitParameters, common_load: int) -> dict[str, Fraction]:
    rows = direct_state_rows(params, common_load)
    total_probability = sum(row.probability for row in rows)
    if total_probability != Fraction(1, 1):
        raise ValueError("direct rows do not sum to one")
    total_operating = Fraction(0, 1)
    common_operating = Fraction(0, 1)
    local_operating = Fraction(0, 1)
    num_local = params.num_units - common_load
    for row in rows:
        total_operating += row.probability * sum(row.operating_costs)
        if common_load > 0:
            common_operating += row.probability * sum(row.operating_costs[:common_load]) / common_load
        if num_local > 0:
            local_operating += row.probability * sum(row.operating_costs[common_load:]) / num_local
    result = {
        "total_operating": total_operating,
        "system_cost": total_operating + num_local * params.kappa,
    }
    if common_load > 0:
        result["c_cost"] = common_operating
    if num_local > 0:
        result["l_cost"] = local_operating
    return result
