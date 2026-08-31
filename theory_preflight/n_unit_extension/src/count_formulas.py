from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from itertools import product

from .allocation import pooled_allocation_from_type_counts, positive_part, unpooled_shipments
from .dependence import binomial_probability, branch_weights
from .primitives import NUnitParameters


@dataclass(frozen=True)
class CountState:
    branch: str
    h_common: int
    h_local: int
    probability: Fraction


@dataclass(frozen=True)
class CountOutcome:
    state: CountState
    counts: dict[str, int]
    shipments: dict[str, Fraction]
    operating_costs: dict[str, Fraction]
    total_operating_cost: Fraction


def operating_cost(shipment: Fraction, gamma: Fraction) -> Fraction:
    return gamma * positive_part(shipment - Fraction(1, 1)) + positive_part(Fraction(1, 1) - shipment)


def type_orders(params: NUnitParameters) -> dict[str, Fraction]:
    return {
        "CH": params.q_common_high,
        "CL": params.q_common_low,
        "LH": params.q_local_high,
        "LL": params.q_local_low,
    }


def pooled_count_outcome(params: NUnitParameters, common_load: int, h_common: int, h_local: int) -> CountOutcome:
    num_local = params.num_units - common_load
    counts = {
        "CH": h_common,
        "CL": common_load - h_common,
        "LH": h_local,
        "LL": num_local - h_local,
    }
    allocation = pooled_allocation_from_type_counts(
        reservation=params.reservation,
        counts=counts,
        orders=type_orders(params),
    )
    shipments = {label: details.shipment for label, details in allocation.by_type.items()}
    operating_costs = {label: operating_cost(shipment, params.gamma) for label, shipment in shipments.items()}
    total_operating_cost = sum(counts[label] * operating_costs[label] for label in counts)
    return CountOutcome(
        state=CountState(branch="", h_common=h_common, h_local=h_local, probability=Fraction(0, 1)),
        counts=counts,
        shipments=shipments,
        operating_costs=operating_costs,
        total_operating_cost=total_operating_cost,
    )


def count_state_distribution(params: NUnitParameters, common_load: int) -> list[CountState]:
    num_local = params.num_units - common_load
    states: list[CountState] = []
    for branch in branch_weights(params.lambda_cc, params.lambda_d):
        if branch.name == "global_common":
            states.append(
                CountState(branch.name, common_load, num_local, branch.weight / 2)
            )
            states.append(CountState(branch.name, 0, 0, branch.weight / 2))
            continue
        if branch.name == "c_common_only":
            for c_high in (0, common_load):
                sign_weight = Fraction(1, 2)
                for local_high in range(num_local + 1):
                    states.append(
                        CountState(
                            branch.name,
                            c_high,
                            local_high,
                            branch.weight * sign_weight * binomial_probability(num_local, local_high),
                        )
                    )
            continue
        for common_high, local_high in product(range(common_load + 1), range(num_local + 1)):
            states.append(
                CountState(
                    branch.name,
                    common_high,
                    local_high,
                    branch.weight
                    * binomial_probability(common_load, common_high)
                    * binomial_probability(num_local, local_high),
                )
            )
    return states


def expected_costs_by_load(params: NUnitParameters, common_load: int) -> dict[str, Fraction]:
    if common_load < 0 or common_load > params.num_units:
        raise ValueError("common_load must lie in [0, N]")
    states = count_state_distribution(params, common_load)
    c_total = Fraction(0, 1)
    l_total = Fraction(0, 1)
    total_operating = Fraction(0, 1)
    for state in states:
        outcome = pooled_count_outcome(params, common_load, state.h_common, state.h_local)
        c_cost = outcome.operating_costs["CH"] if state.h_common > 0 else outcome.operating_costs["CL"]
        l_cost = outcome.operating_costs["LH"] if state.h_local > 0 else outcome.operating_costs["LL"]
        if common_load > 0:
            c_total += state.probability * (
                state.h_common * outcome.operating_costs["CH"]
                + (common_load - state.h_common) * outcome.operating_costs["CL"]
            ) / common_load
        if common_load < params.num_units:
            num_local = params.num_units - common_load
            l_total += state.probability * (
                state.h_local * outcome.operating_costs["LH"]
                + (num_local - state.h_local) * outcome.operating_costs["LL"]
            ) / num_local
        total_operating += state.probability * outcome.total_operating_cost

    result: dict[str, Fraction] = {"total_operating": total_operating}
    if common_load > 0:
        result["c_cost"] = c_total
    if common_load < params.num_units:
        result["l_cost"] = l_total
    result["system_cost"] = total_operating + (params.num_units - common_load) * params.kappa
    return result


def expected_unpooled_costs_by_load(params: NUnitParameters, common_load: int) -> dict[str, Fraction]:
    orders = type_orders(params)
    shipments = unpooled_shipments(reservation=params.reservation, orders=orders)
    c_cost = Fraction(1, 2) * operating_cost(shipments["CH"], params.gamma) + Fraction(1, 2) * operating_cost(
        shipments["CL"], params.gamma
    )
    l_cost = Fraction(1, 2) * operating_cost(shipments["LH"], params.gamma) + Fraction(1, 2) * operating_cost(
        shipments["LL"], params.gamma
    )
    total_operating = common_load * c_cost + (params.num_units - common_load) * l_cost
    return {
        "c_cost": c_cost,
        "l_cost": l_cost,
        "total_operating": total_operating,
        "system_cost": total_operating + (params.num_units - common_load) * params.kappa,
    }


def private_social_gains_at_all_common(params: NUnitParameters, *, pooled: bool = True) -> dict[str, Fraction]:
    if pooled:
        all_common = expected_costs_by_load(params, params.num_units)
        one_local = expected_costs_by_load(params, params.num_units - 1)
    else:
        all_common = expected_unpooled_costs_by_load(params, params.num_units)
        one_local = expected_unpooled_costs_by_load(params, params.num_units - 1)
    private_gain = all_common["c_cost"] - one_local["l_cost"]
    social_gain = params.num_units * all_common["c_cost"] - (
        (params.num_units - 1) * one_local["c_cost"] + one_local["l_cost"]
    )
    return {
        "private_gain": private_gain,
        "social_gain": social_gain,
        "externality": social_gain - private_gain,
    }
