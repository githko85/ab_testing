"""Unit and Monte Carlo calibration tests for ab_testing.sequential."""

import numpy as np
import pytest
from scipy import stats

from ab_testing.sequential import (
    evaluate_msprt_paths,
    evaluate_stopping_rule,
    lan_demets_obf_spend,
    lan_demets_pocock_spend,
    msprt_always_valid_pvalues,
    msprt_confidence_sequence,
    msprt_equivalent_z_boundary,
    mvn_cumulative_and_incremental,
    mvn_fwer,
    mvn_h1_power_and_asn,
    mvn_one_sided_fwer,
    simulate_adaptive_peeking_bias,
    simulate_sequential_ab,
    solve_lan_demets_boundaries,
    solve_obf_boundaries,
    solve_one_sided_obf_boundaries,
    solve_pocock_boundaries,
)

CHECKPOINTS = np.array([0.2, 0.4, 0.6, 0.8, 1.0])
ALPHA = 0.05
N_SIMS = 50_000
TOTAL_PER_ARM = 10_000
P0 = 0.12
SEED = 42


def test_obf_and_pocock_boundary_calibration() -> None:
    """Solved OBF, one-sided OBF, and Pocock boundaries hit nominal alpha = 0.05 within 1e-5."""
    c_obf, obf_b = solve_obf_boundaries(CHECKPOINTS, alpha=ALPHA)
    c_poc, poc_b = solve_pocock_boundaries(CHECKPOINTS, alpha=ALPHA)
    _, obf_one_b = solve_one_sided_obf_boundaries(CHECKPOINTS, alpha=ALPHA)

    assert abs(c_obf - 2.0401) < 1e-3
    assert abs(mvn_fwer(obf_b, CHECKPOINTS) - ALPHA) < 1e-5
    assert abs(mvn_fwer(poc_b, CHECKPOINTS) - ALPHA) < 1e-5
    assert abs(mvn_one_sided_fwer(obf_one_b, CHECKPOINTS) - ALPHA) < 1e-5

    # Incremental MVN spend sums to overall cumulative FWER
    cum, inc = mvn_cumulative_and_incremental(obf_b, CHECKPOINTS)
    assert np.isclose(inc.sum(), cum[-1], atol=1e-10)
    assert np.all(inc >= 0.0)


def test_unequal_prespecified_checkpoints_supported() -> None:
    """Fixed-schedule OBF and Lan-DeMets solvers handle unequal pre-specified checkpoints."""
    unequal_t = np.array([0.25, 0.60, 1.00])
    _, obf_b = solve_obf_boundaries(unequal_t, alpha=ALPHA)
    assert abs(mvn_fwer(obf_b, unequal_t) - ALPHA) < 1e-5

    ld_obf_b, target_obf = solve_lan_demets_boundaries(unequal_t, alpha=ALPHA, spending="obf")
    ld_poc_b, target_poc = solve_lan_demets_boundaries(unequal_t, alpha=ALPHA, spending="pocock")
    assert abs(mvn_fwer(ld_obf_b, unequal_t) - ALPHA) < 1e-4
    assert abs(mvn_fwer(ld_poc_b, unequal_t) - ALPHA) < 1e-4
    assert np.isclose(target_obf[-1], ALPHA)
    assert np.isclose(target_poc[-1], ALPHA)


def test_input_validation_guards() -> None:
    """Invalid array lengths, alpha bounds, or probabilities raise ValueError."""
    with pytest.raises(ValueError):
        mvn_fwer(np.array([2.0, 2.0]), np.array([0.2, 0.5, 1.0]))
    with pytest.raises(ValueError):
        solve_obf_boundaries(CHECKPOINTS, alpha=1.2)
    with pytest.raises(ValueError):
        simulate_sequential_ab(100, CHECKPOINTS, TOTAL_PER_ARM, p_control=0.95, lift=0.10)
    with pytest.raises(ValueError):
        lan_demets_obf_spend(np.array([-0.1, 0.5]), alpha=ALPHA)
    with pytest.raises(ValueError):
        lan_demets_pocock_spend(np.array([0.5, 1.2]), alpha=ALPHA)
    with pytest.raises(ValueError):
        msprt_equivalent_z_boundary(np.array([0.005]), tau=0.0, alpha=ALPHA)


def test_h0_calibration_and_peeking_inflation() -> None:
    """Under H0, naive peeking inflates FPR > 14% while OBF holds it at 5%."""
    sim = simulate_sequential_ab(N_SIMS, CHECKPOINTS, TOTAL_PER_ARM, P0, lift=0.0, seed=SEED)
    z_fixed = float(stats.norm.isf(ALPHA / 2.0))
    z_95 = float(stats.norm.isf(0.025))

    # Single-look calibration at t = 1.0
    single_fpr = float(np.mean(np.abs(sim.z_stats[:, -1]) > z_fixed))
    single_se = float(np.sqrt(single_fpr * (1.0 - single_fpr) / N_SIMS))
    assert single_fpr - z_95 * single_se <= ALPHA <= single_fpr + z_95 * single_se

    # Naive peeking inflation
    naive_b = np.full(len(CHECKPOINTS), z_fixed)
    naive_res = evaluate_stopping_rule(sim.z_stats, sim.diff_stats, naive_b, sim.n_cum)
    naive_mvn = mvn_fwer(naive_b, CHECKPOINTS)
    assert naive_res.cum_rates[-1] > 0.14
    assert naive_res.cum_ci_low[-1] <= naive_mvn <= naive_res.cum_ci_high[-1]

    # O'Brien-Fleming Type I error control
    _, obf_b = solve_obf_boundaries(CHECKPOINTS, alpha=ALPHA)
    obf_res = evaluate_stopping_rule(sim.z_stats, sim.diff_stats, obf_b, sim.n_cum)
    assert obf_res.cum_ci_low[-1] <= ALPHA <= obf_res.cum_ci_high[-1]


def test_h1_power_asn_mvn_drift_and_winners_curse() -> None:
    """Verify OBF power preservation, MVN H1 drift agreement, runtime savings, and early-stop bias."""
    z_fixed = float(stats.norm.isf(ALPHA / 2.0))
    _, obf_b = solve_obf_boundaries(CHECKPOINTS, alpha=ALPHA)
    _, poc_b = solve_pocock_boundaries(CHECKPOINTS, alpha=ALPHA)

    # 1x MDE (+1.3 pp -> ~80% fixed-horizon power)
    sim_1x = simulate_sequential_ab(N_SIMS, CHECKPOINTS, TOTAL_PER_ARM, P0, lift=0.013, seed=SEED + 1)
    fh_power_1x = float(np.mean(np.abs(sim_1x.z_stats[:, -1]) > z_fixed))
    obf_1x = evaluate_stopping_rule(sim_1x.z_stats, sim_1x.diff_stats, obf_b, sim_1x.n_cum)
    poc_1x = evaluate_stopping_rule(sim_1x.z_stats, sim_1x.diff_stats, poc_b, sim_1x.n_cum)

    obf_mvn_cum, _, obf_mvn_asn = mvn_h1_power_and_asn(
        obf_b, CHECKPOINTS, TOTAL_PER_ARM, P0, lift=0.013
    )
    assert abs(obf_1x.cum_rates[-1] - obf_mvn_cum[-1]) < 0.008
    assert abs(obf_1x.asn_fraction - obf_mvn_asn) < 0.01

    assert abs(fh_power_1x - obf_1x.cum_rates[-1]) < 0.025  # OBF loses < 2.5pp power
    assert obf_1x.cum_rates[-1] > poc_1x.cum_rates[-1]  # OBF beats Pocock on power
    assert obf_1x.mean_early_lift > 0.013  # Winner's curse on early stops
    assert obf_1x.mean_abs_early_lift >= abs(obf_1x.mean_early_lift)
    assert obf_1x.mean_lift_by_stop[1] > 2.0 * 0.013  # t=0.4 stops > 2x true lift

    # 2x MDE (+2.6 pp -> cuts sample size roughly in half)
    sim_2x = simulate_sequential_ab(N_SIMS, CHECKPOINTS, TOTAL_PER_ARM, P0, lift=0.026, seed=SEED + 2)
    obf_2x = evaluate_stopping_rule(sim_2x.z_stats, sim_2x.diff_stats, obf_b, sim_2x.n_cum)
    assert obf_2x.cum_rates[-1] > 0.99
    assert obf_2x.asn_fraction < 0.55


def test_msprt_anytime_validity_and_duality() -> None:
    """mSPRT preserves FWER <= alpha and anytime CI coverage >= 1 - alpha over 50 dense looks."""
    dense_t = np.linspace(0.02, 1.0, 50)
    tau = 0.013  # 1x MDE mixing scale
    sim_h0 = simulate_sequential_ab(N_SIMS, dense_t, TOTAL_PER_ARM, P0, lift=0.0, seed=SEED + 5)

    p_vals = msprt_always_valid_pvalues(sim_h0.diff_stats, sim_h0.se_stats, tau=tau)
    # Always-valid p-values are monotone non-increasing along time
    assert np.all(np.diff(p_vals, axis=1) <= 1e-12)

    # Exact duality between p_t <= alpha and 0 outside confidence sequence at some s <= t
    ci_low, ci_high, _ = msprt_confidence_sequence(
        sim_h0.diff_stats, sim_h0.se_stats, tau=tau, alpha=ALPHA
    )
    ever_zero_outside = np.any((ci_low > 0.0) | (ci_high < 0.0), axis=1)
    assert np.array_equal(p_vals[:, -1] <= ALPHA, ever_zero_outside)

    msprt_h0 = evaluate_msprt_paths(
        sim_h0.diff_stats, sim_h0.se_stats, sim_h0.n_cum, tau=tau, alpha=ALPHA, true_lift=0.0
    )
    assert msprt_h0.cum_rates[-1] <= ALPHA + 0.002
    assert msprt_h0.anytime_ci_coverage >= 1.0 - ALPHA - 0.002
    assert msprt_h0.ci_width_ratio_final > 1.2  # Anytime validity pays a CI width penalty

    # Under H1, mSPRT detects 2x MDE with high power and substantial early-stopping savings
    sim_2x = simulate_sequential_ab(N_SIMS, dense_t, TOTAL_PER_ARM, P0, lift=0.026, seed=SEED + 6)
    msprt_2x = evaluate_msprt_paths(
        sim_2x.diff_stats, sim_2x.se_stats, sim_2x.n_cum, tau=tau, alpha=ALPHA, true_lift=0.026
    )
    assert msprt_2x.cum_rates[-1] > 0.98
    assert msprt_2x.asn_fraction < 0.50
    assert msprt_2x.anytime_ci_coverage >= 1.0 - ALPHA - 0.003


def test_adaptive_peeking_breaks_lan_demets_not_msprt() -> None:
    """Data-dependent peeking inflates Lan-DeMets FWER above alpha while mSPRT stays <= alpha."""
    dashboard_t = np.linspace(0.05, 1.0, 20)
    res = simulate_adaptive_peeking_bias(
        n_sims=N_SIMS,
        checkpoints=dashboard_t,
        total_per_arm=TOTAL_PER_ARM,
        p_control=P0,
        tau=0.013,
        alpha=ALPHA,
        spending="obf",
        seed=SEED + 9,
    )
    # Exogenous pre-specified Lan-DeMets holds alpha
    assert res.exogenous_ci_low <= ALPHA <= res.exogenous_ci_high
    # Data-dependent peeking breaks Lan-DeMets
    assert res.adaptive_ld_fwer > ALPHA + 0.015
    assert res.adaptive_ld_ci_low > ALPHA
    # Always-valid mSPRT stays strictly <= alpha on the exact same trajectories
    assert res.msprt_fwer <= ALPHA


def test_simulation_reproducibility() -> None:
    """Identical seeds yield bit-for-bit identical simulation outputs."""
    run_a = simulate_sequential_ab(2_000, CHECKPOINTS, TOTAL_PER_ARM, P0, lift=0.0, seed=SEED)
    run_b = simulate_sequential_ab(2_000, CHECKPOINTS, TOTAL_PER_ARM, P0, lift=0.0, seed=SEED)
    assert np.array_equal(run_a.z_stats, run_b.z_stats)
    assert np.array_equal(run_a.diff_stats, run_b.diff_stats)
    assert np.array_equal(run_a.se_stats, run_b.se_stats)
