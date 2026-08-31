from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction


def positive_part(value: Fraction) -> Fraction:
    return value if value > 0 else Fraction(0, 1)


def min_fraction(left: Fraction, right: Fraction) -> Fraction:
    return left if left <= right else right


@dataclass(frozen=True)
class TypeAllocation:
    count: int
    order: Fraction
    base: Fraction
    unused: Fraction
    excess: Fraction
    shipment: Fraction


@dataclass(frozen=True)
class PooledAllocationResult:
    reservation: Fraction
    total_unused: Fraction
    total_excess: Fraction
    transfer: Fraction
    by_type: dict[str, TypeAllocation]


def pooled_allocation_from_type_counts(
    *,
    reservation: Fraction,
    counts: dict[str, int],
    orders: dict[str, Fraction],
) -> PooledAllocationResult:
    by_type_base: dict[str, tuple[Fraction, Fraction, Fraction]] = {}
    total_unused = Fraction(0, 1)
    total_excess = Fraction(0, 1)
    for label, count in counts.items():
        order = orders[label]
        base = min_fraction(order, reservation)
        unused = positive_part(reservation - order)
        excess = positive_part(order - reservation)
        by_type_base[label] = (base, unused, excess)
        total_unused += count * unused
        total_excess += count * excess

    transfer = min_fraction(total_unused, total_excess)
    by_type: dict[str, TypeAllocation] = {}
    for label, count in counts.items():
        order = orders[label]
        base, unused, excess = by_type_base[label]
        if total_excess == 0:
            shipment = base
        else:
            shipment = base + excess * transfer / total_excess
        by_type[label] = TypeAllocation(
            count=count,
            order=order,
            base=base,
            unused=unused,
            excess=excess,
            shipment=shipment,
        )

    return PooledAllocationResult(
        reservation=reservation,
        total_unused=total_unused,
        total_excess=total_excess,
        transfer=transfer,
        by_type=by_type,
    )


def unpooled_shipments(
    *,
    reservation: Fraction,
    orders: dict[str, Fraction],
) -> dict[str, Fraction]:
    return {label: min_fraction(order, reservation) for label, order in orders.items()}
