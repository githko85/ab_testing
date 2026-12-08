"""Unit and Monte Carlo calibration tests for ab_testing.sequential."""

import numpy as np
from scipy import stats

from ab_testing.sequential import (
    evaluate_stopping_rule,
    mvn_cumulative_and_incremental,
    mvn_fwer,
    simulate_sequential_ab,
    solve_obf_boundaries,
    solve_pocock_boundaries,
)

CHECKPOINTS = np.array([0.2, 0.4, 0.6, 0.8, 1.0])
ALPHA = 0.05
N_SIMS = 50_000
TOTAL_PER_ARM = 10_000
P0 = 0.12
SEED = 42


def test_obf_and_pocock_boundary_calibration() -> None:
    """Solved OBF and Pocock boundaries hit nominal alpha = 0.05 within 1e-5."""
    c_obf, obf_b = solve_obf_boundaries(CHECKPOINTS, alpha=ALPHA)
    c_poc, poc_b = solve_pocock_boundaries(CHECKPOINTS, alpha=ALPHA)

    assert abs(c_obf - 2.0401) < 1e-3
    assert abs(mvn_fwer(obf_b, CHECKPOINTS) - ALPHA) < 1e-5
    assert abs(mvn_fwer(poc_b, CHECKPOINTS) - ALPHA) < 1e-5

    # Incremental MVN spend sums to overall cumulative FWER
    cum, inc = mvn_cumulative_and_incremental(obf_b, CHECKPOINTS)
    assert np.isclose(inc.sum(), cum[-1], atol=1e-10)
    assert np.all(inc >= 0.0)


def test_unequal_prespecified_checkpoints_supported() -> None:
    """Fixed-schedule OBF solver handles unequal pre-specified checkpoints."""
    unequal_t = np.array([0.25, 0.60, 1.00])
    _, obf_b = solve_obf_boundaries(unequal_t, alpha=ALPHA)
    assert abs(mvn_fwer(obf_b, unequal_t) - ALPHA) < 1e-5


def test_h0_calibration_and_peeking_inflation() -> None:
    """Under H0, naive peeking inflates FPR > 14% while OBF holds it at 5%."""
    sim = simulate_sequential_ab(N_SIMS, CHECKPOINTS, TOTAL_PER_ARM, P0, lift=0.0, seed=SEED)
    z_fixed = float(stats.norm.isf(ALPHA / 2.0))

    # Single-look calibration at t = 1.0
    single_fpr = float(np.mean(np.abs(sim.z_stats[:, -1]) > z_fixed))
    single_se = float(np.sqrt(single_fpr * (1.0 - single_fpr) / N_SIMS))
    assert single_fpr - 1.96 * single_se <= ALPHA <= single_fpr + 1.96 * single_se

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


def test_h1_power_asn_and_winners_curse() -> None:
    """Verify OBF power preservation, runtime savings at 2x MDE, and early-stop bias."""
    z_fixed = float(stats.norm.isf(ALPHA / 2.0))
    _, obf_b = solve_obf_boundaries(CHECKPOINTS, alpha=ALPHA)
    _, poc_b = solve_pocock_boundaries(CHECKPOINTS, alpha=ALPHA)

    # 1x MDE (+1.3 pp -> ~80% fixed-horizon power)
    sim_1x = simulate_sequential_ab(N_SIMS, CHECKPOINTS, TOTAL_PER_ARM, P0, lift=0.013, seed=SEED + 1)
    fh_power_1x = float(np.mean(np.abs(sim_1x.z_stats[:, -1]) > z_fixed))
    obf_1x = evaluate_stopping_rule(sim_1x.z_stats, sim_1x.diff_stats, obf_b, sim_1x.n_cum)
    poc_1x = evaluate_stopping_rule(sim_1x.z_stats, sim_1x.diff_stats, poc_b, sim_1x.n_cum)

    assert abs(fh_power_1x - obf_1x.cum_rates[-1]) < 0.025  # OBF loses < 2.5pp power
    assert obf_1x.cum_rates[-1] > poc_1x.cum_rates[-1]  # OBF beats Pocock on power
    assert obf_1x.mean_early_lift > 0.013  # Winner's curse on early stops
    assert obf_1x.mean_lift_by_stop[1] > 2.0 * 0.013  # t=0.4 stops > 2x true lift

    # 2x MDE (+2.6 pp -> cuts sample size roughly in half)
    sim_2x = simulate_sequential_ab(N_SIMS, CHECKPOINTS, TOTAL_PER_ARM, P0, lift=0.026, seed=SEED + 2)
    obf_2x = evaluate_stopping_rule(sim_2x.z_stats, sim_2x.diff_stats, obf_b, sim_2x.n_cum)
    assert obf_2x.cum_rates[-1] > 0.99
    assert obf_2x.asn_fraction < 0.55


def test_simulation_reproducibility() -> None:
    """Identical seeds yield bit-for-bit identical simulation outputs."""
    run_a = simulate_sequential_ab(2_000, CHECKPOINTS, TOTAL_PER_ARM, P0, lift=0.0, seed=SEED)
    run_b = simulate_sequential_ab(2_000, CHECKPOINTS, TOTAL_PER_ARM, P0, lift=0.0, seed=SEED)
    assert np.array_equal(run_a.z_stats, run_b.z_stats)
    assert np.array_equal(run_a.diff_stats, run_b.diff_stats)
