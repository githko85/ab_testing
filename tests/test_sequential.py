"""Unit and Monte Carlo calibration tests for ab_testing.sequential."""

import numpy as np
import pytest
from scipy import stats

from ab_testing.sequential import (
    evaluate_gavi_paths,
    evaluate_msprt_paths,
    evaluate_stopping_rule,
    gavi_always_valid_pvalues,
    gavi_confidence_sequence,
    gavi_equivalent_z_boundary,
    gavi_optimal_rho,
    kim_demets_spend,
    lan_demets_obf_spend,
    lan_demets_pocock_spend,
    msprt_always_valid_pvalues,
    msprt_confidence_sequence,
    msprt_equivalent_z_boundary,
    msprt_likelihood_ratio,
    mvn_cumulative_and_incremental,
    mvn_fwer,
    mvn_h1_power_and_asn,
    mvn_one_sided_fwer,
    simulate_adaptive_peeking_bias,
    simulate_sequential_ab,
    solve_lan_demets_boundaries,
    solve_non_binding_futility_boundaries,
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

    # K = 1 single-look edge case recovers exact fixed-horizon z_crit without bracketing errors
    t_one = np.array([1.0])
    z_two = float(stats.norm.isf(ALPHA / 2.0))
    z_one = float(stats.norm.isf(ALPHA))
    c_obf_1, b_obf_1 = solve_obf_boundaries(t_one, alpha=ALPHA)
    c_poc_1, b_poc_1 = solve_pocock_boundaries(t_one, alpha=ALPHA)
    c_1s_1, _ = solve_one_sided_obf_boundaries(t_one, alpha=ALPHA)
    b_ld_1, _ = solve_lan_demets_boundaries(t_one, alpha=ALPHA, spending="kim_demets", rho=3.0)
    assert np.isclose(c_obf_1, z_two, atol=1e-4)
    assert np.isclose(b_obf_1[0], z_two, atol=1e-4)
    assert np.isclose(c_poc_1, z_two, atol=1e-4)
    assert np.isclose(b_poc_1[0], z_two, atol=1e-4)
    assert np.isclose(c_1s_1, z_one, atol=1e-4)
    assert np.isclose(b_ld_1[0], z_two, atol=1e-4)


def test_spending_functions_and_kim_demets() -> None:
    """Alpha-spending functions obey boundary endpoints, monotonicity, and rho conservation."""
    grid = np.array([0.0, 0.25, 0.5, 0.75, 1.0])
    obf_s = lan_demets_obf_spend(grid, alpha=ALPHA)
    poc_s = lan_demets_pocock_spend(grid, alpha=ALPHA)
    kd1_s = kim_demets_spend(grid, alpha=ALPHA, rho=1.0)
    kd2_s = kim_demets_spend(grid, alpha=ALPHA, rho=2.0)
    kd3_s = kim_demets_spend(grid, alpha=ALPHA, rho=3.0)

    for spend in (obf_s, poc_s, kd1_s, kd2_s, kd3_s):
        assert np.isclose(spend[0], 0.0, atol=1e-12)
        assert np.isclose(spend[-1], ALPHA, atol=1e-12)
        assert np.all(np.diff(spend) >= 0.0)

    # Higher rho spends strictly less alpha at interior checkpoints
    assert np.all(kd3_s[1:-1] < kd2_s[1:-1])
    assert np.all(kd2_s[1:-1] < kd1_s[1:-1])

    # Solved Kim-DeMets boundaries hit nominal alpha on unequal checkpoints
    unequal_t = np.array([0.25, 0.60, 1.00])
    kd_b, target_kd = solve_lan_demets_boundaries(
        unequal_t, alpha=ALPHA, spending="kim_demets", rho=3.0
    )
    assert abs(mvn_fwer(kd_b, unequal_t) - ALPHA) < 1e-4
    assert np.isclose(target_kd[-1], ALPHA)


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


def test_input_validation_guards_and_zero_se_safety() -> None:
    """Invalid inputs raise ValueError and zero standard errors return finite safe outputs."""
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
        kim_demets_spend(CHECKPOINTS, alpha=ALPHA, rho=0.0)
    with pytest.raises(ValueError):
        msprt_equivalent_z_boundary(np.array([0.005]), tau=0.0, alpha=ALPHA)
    with pytest.raises(ValueError):
        gavi_optimal_rho(n_tune=0.0, alpha=ALPHA)
    with pytest.raises(ValueError):
        solve_non_binding_futility_boundaries(
            np.array([2.0, 2.0]), np.array([0.5, 1.0]), TOTAL_PER_ARM, P0, design_lift=-0.01
        )

    # Zero-SE safety for mSPRT and GAVI
    diffs = np.array([[0.0, 0.01], [0.02, 0.02]])
    ses = np.array([[0.0, 0.005], [0.0, 0.0]])
    n_c = np.array([1000.0, 2000.0])
    lr = msprt_likelihood_ratio(diffs, ses, tau=0.013)
    assert np.all(np.isfinite(lr))
    assert lr[0, 0] == 1.0
    gavi_p = gavi_always_valid_pvalues(diffs, ses, n_c, n_tune=2000.0, alpha=ALPHA)
    assert np.all(np.isfinite(gavi_p))
    assert gavi_p[0, 0] == 1.0
    assert gavi_p[1, 1] == 1.0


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


def test_non_binding_futility_h0_savings_and_power() -> None:
    """Non-binding futility slashes H0 ASN while preserving Type I error and H1 power."""
    kd_b, _ = solve_lan_demets_boundaries(
        CHECKPOINTS, alpha=ALPHA, spending="kim_demets", rho=3.0
    )
    fut_b = solve_non_binding_futility_boundaries(
        kd_b, CHECKPOINTS, TOTAL_PER_ARM, P0, design_lift=0.013, cp_threshold=0.20
    )
    assert fut_b[-1] == 0.0
    assert np.any(fut_b[:-1] > 0.0)
    assert np.all(fut_b < kd_b)

    # Under H0: overriding futility holds alpha; following futility keeps FPR <= alpha and cuts ASN
    sim_h0 = simulate_sequential_ab(N_SIMS, CHECKPOINTS, TOTAL_PER_ARM, P0, lift=0.0, seed=SEED)
    kd_override_h0 = evaluate_stopping_rule(sim_h0.z_stats, sim_h0.diff_stats, kd_b, sim_h0.n_cum)
    kd_follow_h0 = evaluate_stopping_rule(
        sim_h0.z_stats, sim_h0.diff_stats, kd_b, sim_h0.n_cum, futility_boundaries=fut_b
    )
    assert kd_override_h0.cum_ci_low[-1] <= ALPHA <= kd_override_h0.cum_ci_high[-1]
    assert kd_follow_h0.cum_rates[-1] <= kd_override_h0.cum_rates[-1] + 1e-12
    assert kd_follow_h0.cum_rates[-1] <= ALPHA + 0.002
    assert kd_follow_h0.futility_stop_rate > 0.40
    assert kd_follow_h0.asn_fraction < 0.80  # Substantial H0 traffic savings

    # Under H1 (1x MDE): small power cost (< 3 pp) with non-trivial futility protection
    sim_1x = simulate_sequential_ab(N_SIMS, CHECKPOINTS, TOTAL_PER_ARM, P0, lift=0.013, seed=SEED + 1)
    kd_override_1x = evaluate_stopping_rule(sim_1x.z_stats, sim_1x.diff_stats, kd_b, sim_1x.n_cum)
    kd_follow_1x = evaluate_stopping_rule(
        sim_1x.z_stats, sim_1x.diff_stats, kd_b, sim_1x.n_cum, futility_boundaries=fut_b
    )
    assert kd_override_1x.cum_rates[-1] - kd_follow_1x.cum_rates[-1] < 0.03
    assert kd_follow_1x.asn_fraction < kd_override_1x.asn_fraction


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


def test_msprt_and_gavi_anytime_validity_and_duality() -> None:
    """mSPRT and scale-invariant GAVI preserve FWER <= alpha and anytime CI coverage >= 1 - alpha."""
    dense_t = np.linspace(0.02, 1.0, 50)
    tau = 0.013  # 1x MDE mixing scale
    sim_h0 = simulate_sequential_ab(N_SIMS, dense_t, TOTAL_PER_ARM, P0, lift=0.0, seed=SEED + 5)

    # mSPRT checks
    p_vals = msprt_always_valid_pvalues(sim_h0.diff_stats, sim_h0.se_stats, tau=tau)
    assert np.all(np.diff(p_vals, axis=1) <= 1e-12)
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
    assert msprt_h0.ci_width_ratio_final > 1.2

    # GAVI (AsympCS) checks on identical trajectories
    gavi_p = gavi_always_valid_pvalues(
        sim_h0.diff_stats, sim_h0.se_stats, sim_h0.n_cum, n_tune=float(TOTAL_PER_ARM), alpha=ALPHA
    )
    assert np.all(np.diff(gavi_p, axis=1) <= 1e-12)
    g_lo, g_hi, _ = gavi_confidence_sequence(
        sim_h0.diff_stats, sim_h0.se_stats, sim_h0.n_cum, n_tune=float(TOTAL_PER_ARM), alpha=ALPHA
    )
    gavi_zero_outside = np.any((g_lo > 0.0) | (g_hi < 0.0), axis=1)
    assert np.array_equal(gavi_p[:, -1] <= ALPHA, gavi_zero_outside)

    gavi_z = gavi_equivalent_z_boundary(sim_h0.n_cum, n_tune=float(TOTAL_PER_ARM), alpha=ALPHA)
    assert np.all(gavi_z > float(stats.norm.isf(ALPHA / 2.0)))

    gavi_h0 = evaluate_gavi_paths(
        sim_h0.diff_stats,
        sim_h0.se_stats,
        sim_h0.n_cum,
        n_tune=float(TOTAL_PER_ARM),
        alpha=ALPHA,
        true_lift=0.0,
    )
    assert gavi_h0.cum_rates[-1] <= ALPHA + 0.002
    assert gavi_h0.anytime_ci_coverage >= 1.0 - ALPHA - 0.002
    assert gavi_h0.ci_width_ratio_final > 1.2

    # Under H1 (2x MDE), both mSPRT and GAVI achieve high power and large ASN savings
    sim_2x = simulate_sequential_ab(N_SIMS, dense_t, TOTAL_PER_ARM, P0, lift=0.026, seed=SEED + 6)
    msprt_2x = evaluate_msprt_paths(
        sim_2x.diff_stats, sim_2x.se_stats, sim_2x.n_cum, tau=tau, alpha=ALPHA, true_lift=0.026
    )
    gavi_2x = evaluate_gavi_paths(
        sim_2x.diff_stats,
        sim_2x.se_stats,
        sim_2x.n_cum,
        n_tune=float(TOTAL_PER_ARM),
        alpha=ALPHA,
        true_lift=0.026,
    )
    assert msprt_2x.cum_rates[-1] > 0.98
    assert msprt_2x.asn_fraction < 0.50
    assert msprt_2x.anytime_ci_coverage >= 1.0 - ALPHA - 0.003
    assert gavi_2x.cum_rates[-1] > 0.98
    assert gavi_2x.asn_fraction < 0.50
    assert gavi_2x.anytime_ci_coverage >= 1.0 - ALPHA - 0.003


def test_adaptive_peeking_breaks_lan_demets_not_always_valid() -> None:
    """Data-dependent peeking inflates OBF, Kim-DeMets, and Pocock spending while mSPRT/GAVI hold <= alpha."""
    dashboard_t = np.linspace(0.05, 1.0, 20)
    shared_sim = simulate_sequential_ab(
        N_SIMS, dashboard_t, TOTAL_PER_ARM, P0, lift=0.0, seed=SEED + 9
    )

    for spending in ("obf", "kim_demets", "pocock"):
        res = simulate_adaptive_peeking_bias(
            n_sims=N_SIMS,
            checkpoints=dashboard_t,
            total_per_arm=TOTAL_PER_ARM,
            p_control=P0,
            tau=0.013,
            alpha=ALPHA,
            spending=spending,
            rho=3.0,
            sim=shared_sim,
        )
        # Exogenous pre-specified 2-look schedule holds alpha
        assert res.exogenous_ci_low <= ALPHA <= res.exogenous_ci_high
        # Data-dependent peeking breaks alpha spending
        assert res.adaptive_ld_fwer > ALPHA + 0.015
        assert res.adaptive_ld_ci_low > ALPHA
        # Always-valid mSPRT and GAVI stay strictly <= alpha on the exact same trajectories
        assert res.msprt_fwer <= ALPHA
        assert res.gavi_fwer <= ALPHA


def test_simulation_reproducibility() -> None:
    """Identical seeds yield bit-for-bit identical simulation outputs."""
    run_a = simulate_sequential_ab(2_000, CHECKPOINTS, TOTAL_PER_ARM, P0, lift=0.0, seed=SEED)
    run_b = simulate_sequential_ab(2_000, CHECKPOINTS, TOTAL_PER_ARM, P0, lift=0.0, seed=SEED)
    assert np.array_equal(run_a.z_stats, run_b.z_stats)
    assert np.array_equal(run_a.diff_stats, run_b.diff_stats)
    assert np.array_equal(run_a.se_stats, run_b.se_stats)
