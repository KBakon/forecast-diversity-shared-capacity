# Forecast Diversity Externalities under Shared Capacity

Reproducibility code and final machine-readable certificates for the analytical results in *Forecast Diversity Externalities under Shared Capacity*.

Repository: `forecast-diversity-shared-capacity`  
Release: `v1.0.0`

This repository reproduces and verifies certified analytical results. It does **not** provide empirical validation, empirical data, or evidence about the prevalence of any forecasting architecture in practice.

## Installation

Python 3.10 or later is required; v1.0.0 was validated with Python 3.14. Install the minimal dependencies in an isolated environment:

```powershell
py -3 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
```

## Run the verification suite

From the repository root, run:

```powershell
py -3 -m pytest theory_preflight -q -p no:cacheprovider
```

The expected result is:

```text
20 passed
```

The `-p no:cacheprovider` option prevents pytest from writing its cache directory. Python bytecode caches are excluded by `.gitignore`.

## Contents

- `theory_preflight/src/`: shared allocation and operating-cost primitives used by the two-unit verification.
- `theory_preflight/rule_reversal_local_certificate/`: two-unit certificate code, tests, and final outputs, including the Corollary 1 density-shape check.
- `theory_preflight/n_unit_extension/`: pooled `N=3` certificate code, tests, and final outputs, including the Corollary 2 branch-preserving smoothing check.

## Result-to-artifact map

| Result | Verification code and tests | Final certificate outputs |
|---|---|---|
| Theorem 1: allocation-rule-induced architecture reversal | `rule_reversal_local_certificate/src/`; `tests/test_local_certificate.py`; `tests/test_proportional_certificate.py` | `corrected_theorem_package.md`; `final_rational_open_box_certificate.md`; `certificates/proportional_final_box_certificate.json` |
| Proposition 1: restricted scalar aggregate-order impossibility | two-unit certificate primitives and `tests/test_local_certificate.py` | `aggregate_loss_impossibility_proposition.md` |
| Theorem 2: pooled `N=3` overstandardization | `n_unit_extension/src/`; `scripts/n3_verification.py`; `tests/test_n3_reduced_certificate.py` | `n3_final_open_region_certificate.md`; `n3_externality_certificate.md`; `certificates/n3_final_equilibrium_planner_certificate.json` |
| Proposition 2: unpooled disappearance | `n_unit_extension/src/count_formulas.py`; `tests/test_unpooled_disappearance.py` | `n_unit_extension/artifacts/unpooled_disappearance.md` |
| Proposition 3: exact cost potential | `n_unit_extension/src/load_game.py` and related primitives | `corrected_potential_structure.md` |
| Corollary 1: two-unit continuous shape persistence | `rule_reversal_local_certificate/src/unimodal.py`; `tests/test_local_certificate.py` | `certified_unimodal_persistence.md`; `strictly_unimodal_persistence.md`; `certificates/formula_validation.json` |
| Corollary 2: `N=3` branch-preserving continuous persistence | `n_unit_extension/scripts/n3_verification.py`; `tests/test_n3_reduced_certificate.py` | `n3_continuous_open_region_theorem.md`; `n3_lipschitz_bound.md`; `certificates/n3_continuous_epsilon_certificate.json` |

The `n3_verification.py` helper computes the frozen bounds without regenerating certificate files.

## Certified values checked

- Corollary 1: `d_TV = eta/4`; at the stated theorem radius, `eta = 1/100000`.
- Corollary 1 candidate-margin calculation: `eta_bar = 1/1000`; this does not enlarge the theorem radius.
- Corollary 2:

  ```text
  epsilon_bar = 9082510963903 / 84015010800000000
  ```

The test suite also checks the two-unit outcome classifications, the pooled planner tie, the exact `N=3` equilibrium and planner load conditions, the positive externality wedge, and unpooled pointwise separability.

## License and citation

The code and included certificate outputs are released under the [MIT License](LICENSE). Citation metadata are provided in [CITATION.cff](CITATION.cff); Zenodo metadata are in [.zenodo.json](.zenodo.json).

## Release scope

This release contains only code, tests, and final certificate outputs needed to reproduce or verify the published analytical results. It excludes non-verification source materials, generated files, caches, and superseded certificates.
