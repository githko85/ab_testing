"""Unit and 50,000-trial Monte Carlo calibration tests for ab_testing.estimators."""

import pytest
from scipy import stats

from ab_testing.estimators import (
    detectable_mde,
    non_inferiority_power,
    non_inferiority_sample_size,
    non_inferiority_z_test,
    required_sample_size_per_arm,
    simulate_non_inferiority_calibration,
    simulate_two_proportion_calibration,
    two_proportion_z_test,
    two_sided_power,
)

ALPHA = 0.05
P0 = 0.12
N_ARM = 145_292
N_SIMS = 50_000
SEED = 42


def test_two_proportion_z_test_matches_chi2_contingency() -> None:
    """Two-sided two-proportion z-test matches Pearson chi-square without Yates correction."""
    x_c, n_c = 17_489, 145_274
    x_t, n_t = 17_264, 145_310
    res = two_proportion_z_test(x_c, n_c, x_t, n_t, alpha=ALPHA)

    chi2_stat, p_chi2, _, _ = stats.chi2_contingency(
        [[x_c, n_c - x_c], [x_t, n_t - x_t]],
        correction=False,
    )
    assert res.z_stat**2 == pytest.approx(float(chi2_stat), rel=1e-9)
    assert res.p_value_two_sided == pytest.approx(float(p_chi2), abs=1e-10)
    assert res.z_crit == pytest.approx(float(stats.norm.isf(ALPHA / 2.0)), abs=1e-12)
    assert res.ci_abs_low < 0.0 < res.ci_abs_high
    assert res.ci_rel_low < 0.0 < res.ci_rel_high


def test_power_sample_size_and_mde_round_trip() -> None:
    """required_sample_size_per_arm, two_sided_power, and detectable_mde are mutually consistent."""
    mde_target = P0 * 0.0035
    n_req = required_sample_size_per_arm(P0, mde_target, alpha=ALPHA, power=0.80)
    assert two_sided_power(P0, mde_target, n_req, alpha=ALPHA) == pytest.approx(0.80, abs=1e-4)

    mde_80 = detectable_mde(P0, N_ARM, alpha=ALPHA, power=0.80)
    assert two_sided_power(P0, mde_80, N_ARM, alpha=ALPHA) == pytest.approx(0.80, abs=1e-6)
    assert required_sample_size_per_arm(P0, mde_80, alpha=ALPHA, power=0.80) == pytest.approx(
        N_ARM, rel=1e-3
    )


def test_h0_and_h1_monte_carlo_calibration() -> None:
    """Verify H0 Type I error, Delta-method 95% CI coverage, and H1 empirical power."""
    # H0 calibration
    h0 = simulate_two_proportion_calibration(
        n_sims=N_SIMS,
        n_control=N_ARM,
        n_treatment=N_ARM,
        p_control=P0,
        lift_abs=0.0,
        alpha=ALPHA,
        seed=SEED,
    )
    assert h0.reject_ci_low <= ALPHA <= h0.reject_ci_high
    assert h0.coverage_ci_low <= (1.0 - ALPHA) <= h0.coverage_ci_high

    # H1 at +0.35% relative target (severely underpowered)
    lift_target = P0 * 0.0035
    h1_target = simulate_two_proportion_calibration(
        n_sims=N_SIMS,
        n_control=N_ARM,
        n_treatment=N_ARM,
        p_control=P0,
        lift_abs=lift_target,
        alpha=ALPHA,
        seed=SEED + 1,
    )
    assert abs(h1_target.empirical_reject_rate - h1_target.asymptotic_rate) < 0.005
    assert h1_target.empirical_reject_rate < 0.08

    # H1 at 80%-power detectable MDE
    mde_80 = detectable_mde(P0, N_ARM, alpha=ALPHA, power=0.80)
    h1_mde = simulate_two_proportion_calibration(
        n_sims=N_SIMS,
        n_control=N_ARM,
        n_treatment=N_ARM,
        p_control=P0,
        lift_abs=mde_80,
        alpha=ALPHA,
        seed=SEED + 2,
    )
    assert abs(h1_mde.empirical_reject_rate - 0.80) < 0.008
    assert h1_mde.coverage_ci_low <= (1.0 - ALPHA) <= h1_mde.coverage_ci_high


def test_calibration_seed_reproducibility() -> None:
    """Identical RNG seeds produce identical calibration outputs."""
    run_a = simulate_two_proportion_calibration(5_000, N_ARM, N_ARM, P0, lift_abs=0.0, seed=SEED)
    run_b = simulate_two_proportion_calibration(5_000, N_ARM, N_ARM, P0, lift_abs=0.0, seed=SEED)
    assert run_a == run_b


def test_unbalanced_arm_asymptotic_and_mc_power() -> None:
    """Unbalanced 80/20 allocation matches unbalanced asymptotic power under H1."""
    res = simulate_two_proportion_calibration(
        n_sims=N_SIMS,
        n_control=40_000,
        n_treatment=10_000,
        p_control=P0,
        lift_abs=0.01,
        alpha=ALPHA,
        seed=SEED + 10,
    )
    assert abs(res.empirical_reject_rate - res.asymptotic_rate) < 0.008
    assert res.coverage_ci_low <= (1.0 - ALPHA) <= res.coverage_ci_high


def test_non_inferiority_duality_and_sizing() -> None:
    """One-sided non-inferiority rejection is algebraically identical to (1 - 2*alpha) CI > -delta."""
    margin_abs = 0.005  # 0.50 pp acceptable degradation margin
    res_pass = non_inferiority_z_test(
        x_control=12_000,
        n_control=100_000,
        x_treatment=11_950,
        n_treatment=100_000,
        margin_abs=margin_abs,
        alpha=ALPHA,
    )
    assert res_pass.is_non_inferior
    assert res_pass.p_value_one_sided < ALPHA
    assert res_pass.ci_equiv_abs_low > -margin_abs
    assert res_pass.lower_bound_abs == pytest.approx(res_pass.ci_equiv_abs_low, abs=1e-15)

    # Failing to reject superiority on webpage conversion counts does NOT prove NI at delta = 2% rel
    res_fail = non_inferiority_z_test(
        x_control=17_489,
        n_control=145_274,
        x_treatment=17_264,
        n_treatment=145_310,
        margin_abs=0.12 * 0.02,
        alpha=0.025,  # equivalent to two-sided 95% CI lower bound > -delta
    )
    assert not res_fail.is_non_inferior
    assert res_fail.p_value_one_sided >= 0.025
    assert res_fail.ci_equiv_abs_low <= -0.12 * 0.02

    # Power and sample size round-trip
    n_req = non_inferiority_sample_size(P0, margin_abs, true_diff=0.0, alpha=ALPHA, power=0.80)
    assert non_inferiority_power(P0, margin_abs, n_req, true_diff=0.0, alpha=ALPHA) == pytest.approx(
        0.80, abs=1e-6
    )


def test_non_inferiority_monte_carlo_calibration() -> None:
    """50,000-trial MC verifies Type I error at H0 boundary (-delta) and power at H1 (0)."""
    margin_abs = 0.006
    n_req = int(round(non_inferiority_sample_size(P0, margin_abs, true_diff=0.0, alpha=ALPHA, power=0.80)))

    # Boundary H0: true_diff = -margin_abs -> Type I error == alpha
    h0 = simulate_non_inferiority_calibration(
        n_sims=N_SIMS,
        n_control=n_req,
        n_treatment=n_req,
        p_control=P0,
        margin_abs=margin_abs,
        true_diff=-margin_abs,
        alpha=ALPHA,
        seed=SEED + 20,
    )
    assert h0.reject_ci_low <= ALPHA <= h0.reject_ci_high
    assert h0.coverage_ci_low <= (1.0 - ALPHA) <= h0.coverage_ci_high

    # H1: true_diff = 0.0 (neutral migration) -> power == 80%
    h1 = simulate_non_inferiority_calibration(
        n_sims=N_SIMS,
        n_control=n_req,
        n_treatment=n_req,
        p_control=P0,
        margin_abs=margin_abs,
        true_diff=0.0,
        alpha=ALPHA,
        seed=SEED + 21,
    )
    assert abs(h1.empirical_reject_rate - 0.80) < 0.008
    assert abs(h1.lower_bound_coverage - (1.0 - ALPHA)) < 0.005
