from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from math import comb


@dataclass(frozen=True)
class BranchWeight:
    name: str
    weight: Fraction


def branch_weights(lambda_cc: Fraction, lambda_d: Fraction) -> tuple[BranchWeight, BranchWeight, BranchWeight]:
    return (
        BranchWeight("global_common", lambda_d),
        BranchWeight("c_common_only", lambda_cc - lambda_d),
        BranchWeight("fully_independent", Fraction(1, 1) - lambda_cc),
    )


def binomial_probability(trials: int, successes: int) -> Fraction:
    if successes < 0 or successes > trials:
        return Fraction(0, 1)
    return Fraction(comb(trials, successes), 2**trials)


def pairwise_shared_draw_probability(
    *,
    same_common_architecture: bool,
    lambda_cc: Fraction,
    lambda_d: Fraction,
) -> Fraction:
    if same_common_architecture:
        return lambda_cc
    return lambda_d
