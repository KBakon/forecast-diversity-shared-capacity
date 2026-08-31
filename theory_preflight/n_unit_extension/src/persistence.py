from __future__ import annotations

from fractions import Fraction

from .primitives import NUnitParameters


def conservative_cost_lipschitz_constant(params: NUnitParameters) -> Fraction:
    return max(Fraction(1, 1), params.gamma)


def conservative_system_perturbation_bound(params: NUnitParameters, epsilon: Fraction) -> Fraction:
    return 2 * params.num_units * params.scale_local * conservative_cost_lipschitz_constant(params) * epsilon


def epsilon_bar_from_margin(params: NUnitParameters, strict_margin: Fraction) -> Fraction:
    lipschitz = 2 * params.num_units * params.scale_local * conservative_cost_lipschitz_constant(params)
    if lipschitz == 0:
        raise ValueError("lipschitz constant must be positive")
    return strict_margin / lipschitz
