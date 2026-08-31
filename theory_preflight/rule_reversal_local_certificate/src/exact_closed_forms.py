from __future__ import annotations

from fractions import Fraction


def full_service_cost(scale: Fraction, gamma: Fraction) -> Fraction:
    return scale * (Fraction(1, 1) + gamma) / 4


def unpooled_private_cost(scale: Fraction, K: Fraction) -> Fraction:
    tau = Fraction(2, 1) - K
    return scale / 4 + tau / 4 + tau * tau / (16 * scale)


def priority_unit_2_independent_cost(scale_1: Fraction, scale_2: Fraction, gamma: Fraction, K: Fraction) -> Fraction:
    u = K - Fraction(2, 1)
    numerator = (
        gamma * scale_1**3
        + 3 * gamma * scale_1 * scale_1 * u
        + 3 * gamma * scale_1 * u * u
        + gamma * u**3
        + 4 * scale_1**3
        + 3 * scale_1 * scale_2 * scale_2
        - 12 * scale_1 * scale_2 * u
        + 12 * scale_1 * u * u
        + u**3
    )
    return numerator / (24 * scale_1 * scale_2)


def priority_unit_2_common_cost(scale_1: Fraction, scale_2: Fraction, K: Fraction) -> Fraction:
    m = Fraction(2, 1) - K
    return (scale_1 + scale_2 + m) ** 2 / (4 * (scale_1 + scale_2))

