from __future__ import annotations

from theory_preflight.n_unit_extension.src.count_formulas import expected_unpooled_costs_by_load
from theory_preflight.n_unit_extension.src.primitives import anchor_parameters


def test_unpooled_local_and_common_costs_do_not_depend_on_load() -> None:
    params = anchor_parameters(5)
    baseline = expected_unpooled_costs_by_load(params, 0)
    for common_load in range(1, params.num_units):
        current = expected_unpooled_costs_by_load(params, common_load)
        assert current["c_cost"] == baseline["c_cost"]
        assert current["l_cost"] == baseline["l_cost"]
