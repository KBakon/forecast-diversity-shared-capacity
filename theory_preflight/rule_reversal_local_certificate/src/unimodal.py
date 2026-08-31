from __future__ import annotations

from fractions import Fraction

from theory_preflight.rule_reversal_local_certificate.src.certification import INTERIOR_ANCHOR


def triangular_uniform_tv() -> Fraction:
    return Fraction(1, 4)


def bounded_cost_range() -> Fraction:
    # Conservative bound on the per-unit cost across the certified local cell.
    return Fraction(1, 4)


def eta_bar_from_margin(margin: Fraction) -> Fraction:
    lipschitz = 4 * bounded_cost_range() * triangular_uniform_tv()
    return margin / lipschitz
