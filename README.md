# Experimentation Methodology & Statistical Tooling

Author: Andrew Johnson

A reusable Python library (`ab_testing`) and suite of reproducible Quarto methodology memos covering online experimentation design, sequential testing, always-valid inference, non-inferiority guardrails, and telemetry integrity auditing.

Every analytical benchmark in this repository is cross-checked against vectorized 50,000-trial Monte Carlo simulations under both $H_0$ (Type I error / CI coverage calibration) and $H_1$ (power, Average Sample Number, and early-stopping bias), with deterministic RNG seeds and automated `pytest` verification.

---

## Methodology Memos

| # | Report | Core Topics |
|---|---|---|
| 01 | [Webpage Conversion Experiment Audit](01_webpage_conversion_test/webpage_conversion_analysis.qmd) | Fixed-horizon two-proportion inference, telemetry integrity auditing, dual deduplication sensitivity bounds, aggregate + daily Benjamini–Hochberg FDR SRM diagnostics, power/MDE sizing, and Delta-method relative-lift CI calibration. |
| 02 | [Sequential Testing & Always-Valid Inference](02_sequential_testing/sequential_testing_and_always_valid_inference.qmd) | Naive peeking Type I error inflation, O'Brien–Fleming & Pocock Group Sequential Testing (H0 + H1 Power/ASN/winner's curse), Lan–DeMets & Kim–DeMets $\alpha$-spending with non-binding futility boundaries, adaptive-peeking breakdown, and always-valid inference (mSPRT & scale-invariant GAVI). |
| 03 | [Non-Inferiority Testing & Launch Guardrails](03_non_inferiority_testing/non_inferiority_testing.qmd) | $H_0: \Delta \le -\delta$ vs. $H_1: \Delta > -\delta$ framing, exact duality between one-sided $\alpha$ tests and two-sided $(1 - 2\alpha)$ CIs, business margin selection, sizing sensitivity, 50k MC boundary calibration, and one-sided sequential guardrails. |

---

## Library Architecture (`src/ab_testing/`)

- `ab_testing.sequential`:
  - Fixed-schedule Group Sequential Testing: `sequential_corr_matrix`, `mvn_fwer`, `mvn_one_sided_fwer`, `mvn_cumulative_and_incremental`, `mvn_h1_power_and_asn`, `solve_obf_boundaries`, `solve_pocock_boundaries`, `solve_one_sided_obf_boundaries`.
  - Flexible $\alpha$-spending & non-binding futility: `lan_demets_obf_spend`, `lan_demets_pocock_spend`, `kim_demets_spend`, `solve_lan_demets_boundaries`, `solve_non_binding_futility_boundaries`, `simulate_adaptive_peeking_bias`.
  - Always-valid inference (mSPRT & GAVI): `msprt_likelihood_ratio`, `msprt_always_valid_pvalues`, `msprt_confidence_sequence`, `msprt_equivalent_z_boundary`, `evaluate_msprt_paths`, `gavi_optimal_rho`, `gavi_confidence_sequence`, `gavi_always_valid_pvalues`, `gavi_equivalent_z_boundary`, `evaluate_gavi_paths`.
  - Vectorized sequential simulation & evaluation: `simulate_sequential_ab`, `evaluate_stopping_rule`.
- `ab_testing.estimators`:
  - Superiority inference & sizing: `two_proportion_z_test`, `two_sided_power`, `two_sided_power_unbalanced`, `required_sample_size_per_arm`, `detectable_mde`, `simulate_two_proportion_calibration`.
  - Non-inferiority inference & sizing: `non_inferiority_z_test`, `non_inferiority_power`, `non_inferiority_sample_size`, `simulate_non_inferiority_calibration`.
- `ab_testing.integrity`:
  - Telemetry & SRM auditing: `audit_assignment_integrity`, `clean_experiment_data`, `srm_chi_square_test`, `daily_integrity_summary`, `daily_srm_and_stability`.

---

## Reproducing Locally

This repository uses [`uv`](https://docs.astral.sh/uv/) for Python 3.13 dependency management and [Quarto](https://quarto.org/) for report rendering.

```bash
# 1. Install dependencies into the project virtual environment
uv sync

# 2. Run the full unit + 50,000-trial Monte Carlo verification suite
uv run pytest -v

# 3. Render methodology reports
uv run quarto render 01_webpage_conversion_test/webpage_conversion_analysis.qmd
uv run quarto render 02_sequential_testing/sequential_testing_and_always_valid_inference.qmd
uv run quarto render 03_non_inferiority_testing/non_inferiority_testing.qmd
```
