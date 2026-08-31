from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction

from .load_game import equilibrium_loads, load_summaries, planner_loads
from .primitives import NUnitParameters


@dataclass(frozen=True)
class Box1D:
    lower: Fraction
    upper: Fraction

    def values(self) -> tuple[Fraction, Fraction]:
        return self.lower, self.upper


@dataclass(frozen=True)
class ParameterBox:
    a: Box1D
    delta: Box1D
    gamma: Box1D
    kappa: Box1D
    reservation: Box1D
    lambda_cc: Box1D
    lambda_d: Box1D
    num_units: int


def box_corners(box: ParameterBox) -> list[NUnitParameters]:
    corners: list[NUnitParameters] = []
    for a in box.a.values():
        for delta in box.delta.values():
            for gamma in box.gamma.values():
                for kappa in box.kappa.values():
                    for reservation in box.reservation.values():
                        for lambda_cc in box.lambda_cc.values():
                            for lambda_d in box.lambda_d.values():
                                corners.append(
                                    NUnitParameters(
                                        num_units=box.num_units,
                                        a=a,
                                        delta=delta,
                                        gamma=gamma,
                                        kappa=kappa,
                                        capacity=reservation * box.num_units,
                                        lambda_cc=lambda_cc,
                                        lambda_d=lambda_d,
                                    )
                                )
    return corners


def certify_n3_box_by_corners(box: ParameterBox) -> dict[str, object]:
    certificate: dict[str, object] = {"num_units": box.num_units, "corners": []}
    min_margin: Fraction | None = None
    for params in box_corners(box):
        pooled_rows = load_summaries(params, pooled=True)
        pooled_eq = equilibrium_loads(params, pooled=True)
        pooled_planner = planner_loads(params, pooled=True)
        if pooled_eq != [params.num_units]:
            raise ValueError(f"equilibrium classification failed at {params}")
        if pooled_planner != [params.num_units - 1]:
            raise ValueError(f"planner classification failed at {params}")
        row_n = pooled_rows[-1]
        row_nm1 = pooled_rows[-2]
        private_margin = params.kappa + row_nm1.l_cost - row_n.c_cost
        social_margin = row_n.system_cost - row_nm1.system_cost
        if min_margin is None:
            min_margin = min(private_margin, social_margin)
        else:
            min_margin = min(min_margin, private_margin, social_margin)
        certificate["corners"].append(
            {
                "params": params,
                "pooled_equilibrium": pooled_eq,
                "pooled_planner": pooled_planner,
                "private_margin": private_margin,
                "social_margin": social_margin,
            }
        )
    certificate["minimum_margin"] = min_margin
    return certificate
