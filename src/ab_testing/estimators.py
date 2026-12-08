"""Fixed-horizon two-proportion inference, power sizing, and Monte Carlo calibration."""

from __future__ import annotations

from dataclasses import dataclass
import math

import numpy as np
from scipy import optimize, stats


@dataclass(frozen=True)
class TwoProportionResult:
    """Asymptotic two-proportion z-test and Delta-method relative-lift CI."""

    n_control: int
    x_control: int
    p_control: float
    n_treatment: int
    x_treatment: int
    p_treatment: float
    diff_abs: float
    rel_lift: float
    p_pool: float
    se_pool: float
    se_unpooled: float
    z_stat: float
    z_crit: float
    alpha: float
    p_value_two_sided: float
    p_value_one_sided: float
    ci_abs_low: float
    ci_abs_high: float
    se_rel_delta: float
    ci_rel_low: float
    ci_rel_high: float


@dataclass(frozen=True)
class CalibrationResult:
    """Monte Carlo calibration metrics for a two-proportion z-test and Delta-method CI."""

    n_sims: int
    lift_abs: float
    empirical_reject_rate: float
    reject_ci_low: float
    reject_ci_high: float
    asymptotic_rate: float
    delta_ci_coverage: float
    coverage_ci_low: float
    coverage_ci_high: float


def two_proportion_z_test(
    x_control: int,
    n_control: int,
    x_treatment: int,
    n_treatment: int,
    alpha: float = 0.05,
) -> TwoProportionResult:
    """Compute a two-proportion z-test, unpooled Wald CI, and Delta-method relative CI.

    Uses a pooled standard error for the null hypothesis test (H0: p_T = p_C), an
    unpooled Wald standard error for the absolute difference confidence interval, and
    the first-order Delta method for the relative lift (p_T / p_C - 1) interval.
    """
    if n_control <= 0 or n_treatment <= 0:
        raise ValueError("Sample sizes n_control and n_treatment must be positive.")
    if not (0 <= x_control <= n_control) or not (0 <= x_treatment <= n_treatment):
        raise ValueError("Conversion counts must lie in [0, n].")
    if not (0.0 < alpha < 1.0):
        raise ValueError("alpha must lie strictly between 0 and 1.")

    p_c = x_control / n_control
    p_t = x_treatment / n_treatment
    diff_abs = p_t - p_c
    rel_lift = diff_abs / p_c if p_c > 0.0 else math.nan

    p_pool = (x_control + x_treatment) / (n_control + n_treatment)
    se_pool = math.sqrt(p_pool * (1.0 - p_pool) * (1.0 / n_control + 1.0 / n_treatment))
    z_stat = diff_abs / se_pool if se_pool > 0.0 else 0.0

    z_crit = float(stats.norm.isf(alpha / 2.0))
    p_two_sided = float(2.0 * stats.norm.sf(abs(z_stat)))
    p_one_sided = float(stats.norm.sf(z_stat))

    var_c = p_c * (1.0 - p_c) / n_control
    var_t = p_t * (1.0 - p_t) / n_treatment
    se_unpooled = math.sqrt(var_c + var_t)
    ci_abs_low = diff_abs - z_crit * se_unpooled
    ci_abs_high = diff_abs + z_crit * se_unpooled

    if p_c > 0.0:
        se_rel_delta = math.sqrt(var_t / (p_c**2) + (p_t**2) * var_c / (p_c**4))
        ci_rel_low = rel_lift - z_crit * se_rel_delta
        ci_rel_high = rel_lift + z_crit * se_rel_delta
    else:
        se_rel_delta = math.nan
        ci_rel_low = math.nan
        ci_rel_high = math.nan

    return TwoProportionResult(
        n_control=int(n_control),
        x_control=int(x_control),
        p_control=float(p_c),
        n_treatment=int(n_treatment),
        x_treatment=int(x_treatment),
        p_treatment=float(p_t),
        diff_abs=float(diff_abs),
        rel_lift=float(rel_lift),
        p_pool=float(p_pool),
        se_pool=float(se_pool),
        se_unpooled=float(se_unpooled),
        z_stat=float(z_stat),
        z_crit=z_crit,
        alpha=float(alpha),
        p_value_two_sided=p_two_sided,
        p_value_one_sided=p_one_sided,
        ci_abs_low=float(ci_abs_low),
        ci_abs_high=float(ci_abs_high),
        se_rel_delta=float(se_rel_delta),
        ci_rel_low=float(ci_rel_low),
        ci_rel_high=float(ci_rel_high),
    )


def two_sided_power_unbalanced(
    p_base: float,
    mde_abs: float,
    n_control: float,
    n_treatment: float,
    alpha: float = 0.05,
) -> float:
    """Asymptotic normal-approximation two-sided power for arbitrary arm sample sizes."""
    p_treat = p_base + mde_abs
    if not (0.0 < p_base < 1.0) or not (0.0 < p_treat < 1.0):
        raise ValueError("Baseline and treatment proportions must lie in (0, 1).")
    if n_control <= 0 or n_treatment <= 0:
        raise ValueError("n_control and n_treatment must be positive.")
    if not (0.0 < alpha < 1.0):
        raise ValueError("alpha must lie strictly between 0 and 1.")

    z_crit = float(stats.norm.isf(alpha / 2.0))
    p_bar = (n_control * p_base + n_treatment * p_treat) / (n_control + n_treatment)
    se_null = math.sqrt(p_bar * (1.0 - p_bar) * (1.0 / n_control + 1.0 / n_treatment))
    se_alt = math.sqrt(
        p_base * (1.0 - p_base) / n_control + p_treat * (1.0 - p_treat) / n_treatment
    )

    upper_tail = float(stats.norm.sf((z_crit * se_null - mde_abs) / se_alt))
    lower_tail = float(stats.norm.cdf((-z_crit * se_null - mde_abs) / se_alt))
    return upper_tail + lower_tail


def two_sided_power(
    p_base: float,
    mde_abs: float,
    n_per_arm: float,
    alpha: float = 0.05,
) -> float:
    """Asymptotic normal-approximation two-sided power for a balanced two-proportion z-test."""
    return two_sided_power_unbalanced(
        p_base=p_base,
        mde_abs=mde_abs,
        n_control=n_per_arm,
        n_treatment=n_per_arm,
        alpha=alpha,
    )


def required_sample_size_per_arm(
    p_base: float,
    mde_abs: float,
    alpha: float = 0.05,
    power: float = 0.80,
) -> float:
    """Asymptotic normal-approximation sample size per arm for a two-proportion z-test."""
    p_treat = p_base + mde_abs
    if mde_abs == 0.0:
        raise ValueError("mde_abs must be non-zero.")
    if not (0.0 < p_base < 1.0) or not (0.0 < p_treat < 1.0):
        raise ValueError("Baseline and treatment proportions must lie in (0, 1).")
    if not (0.0 < alpha < 1.0) or not (0.0 < power < 1.0):
        raise ValueError("alpha and power must lie strictly between 0 and 1.")

    z_alpha = float(stats.norm.isf(alpha / 2.0))
    z_beta = float(stats.norm.ppf(power))
    p_bar = 0.5 * (p_base + p_treat)
    numerator = z_alpha * math.sqrt(2.0 * p_bar * (1.0 - p_bar)) + z_beta * math.sqrt(
        p_base * (1.0 - p_base) + p_treat * (1.0 - p_treat)
    )
    return float((numerator / abs(mde_abs)) ** 2)


def detectable_mde(
    p_base: float,
    n_per_arm: float,
    alpha: float = 0.05,
    power: float = 0.80,
) -> float:
    """Solve the positive absolute MDE achieving target two-sided power at n_per_arm."""
    if not (0.0 < p_base < 1.0):
        raise ValueError("p_base must lie strictly between 0 and 1.")
    if n_per_arm <= 0:
        raise ValueError("n_per_arm must be positive.")
    if not (alpha < power < 1.0):
        raise ValueError("Target power must lie strictly between alpha and 1.")

    upper_bound = (1.0 - p_base) * 0.999
    if two_sided_power(p_base, upper_bound, n_per_arm, alpha=alpha) < power:
        raise ValueError(
            f"n_per_arm={n_per_arm} is too small to achieve power={power} for p_base={p_base}."
        )
    return float(
        optimize.brentq(
            lambda delta: two_sided_power(p_base, delta, n_per_arm, alpha=alpha) - power,
            1e-7,
            upper_bound,
            xtol=1e-9,
        )
    )


def simulate_two_proportion_calibration(
    n_sims: int,
    n_control: int,
    n_treatment: int,
    p_control: float,
    lift_abs: float = 0.0,
    alpha: float = 0.05,
    seed: int = 42,
) -> CalibrationResult:
    """Vectorized Monte Carlo verification of Type I error, H1 power, and Delta-method CI coverage."""
    p_treatment = p_control + lift_abs
    if n_sims <= 0:
        raise ValueError("n_sims must be positive.")
    if n_control <= 0 or n_treatment <= 0:
        raise ValueError("n_control and n_treatment must be positive.")
    if not (0.0 < alpha < 1.0):
        raise ValueError("alpha must lie strictly between 0 and 1.")
    if not (0.0 < p_control < 1.0) or not (0.0 < p_treatment < 1.0):
        raise ValueError("p_control and p_control + lift_abs must lie in (0, 1).")

    rng = np.random.default_rng(seed)
    x_c = rng.binomial(n_control, p_control, size=n_sims)
    x_t = rng.binomial(n_treatment, p_treatment, size=n_sims)

    p_c_hat = x_c / n_control
    p_t_hat = x_t / n_treatment
    diff_hat = p_t_hat - p_c_hat

    p_pool = (x_c + x_t) / (n_control + n_treatment)
    se_pool = np.sqrt(p_pool * (1.0 - p_pool) * (1.0 / n_control + 1.0 / n_treatment))
    z_stats = np.divide(diff_hat, se_pool, out=np.zeros_like(diff_hat), where=se_pool > 0.0)

    z_crit = float(stats.norm.isf(alpha / 2.0))
    z_95 = float(stats.norm.isf(0.025))

    reject = np.abs(z_stats) > z_crit
    emp_reject = float(np.mean(reject))
    reject_se = math.sqrt(emp_reject * (1.0 - emp_reject) / n_sims)

    # Delta-method relative-lift CI coverage of the true relative lift (guard p_c_hat == 0)
    true_rel_lift = lift_abs / p_control
    valid_c = p_c_hat > 0.0
    rel_hat = np.divide(diff_hat, p_c_hat, out=np.full_like(diff_hat, np.nan), where=valid_c)
    var_c = p_c_hat * (1.0 - p_c_hat) / n_control
    var_t = p_t_hat * (1.0 - p_t_hat) / n_treatment
    se_rel = np.full_like(diff_hat, np.nan)
    se_rel[valid_c] = np.sqrt(
        var_t[valid_c] / (p_c_hat[valid_c] ** 2)
        + (p_t_hat[valid_c] ** 2) * var_c[valid_c] / (p_c_hat[valid_c] ** 4)
    )
    covered = (
        valid_c
        & (rel_hat - z_crit * se_rel <= true_rel_lift)
        & (true_rel_lift <= rel_hat + z_crit * se_rel)
    )
    emp_cov = float(np.mean(covered))
    cov_se = math.sqrt(emp_cov * (1.0 - emp_cov) / n_sims)

    asymp_rate = (
        alpha
        if lift_abs == 0.0
        else two_sided_power_unbalanced(
            p_control, lift_abs, n_control, n_treatment, alpha=alpha
        )
    )

    return CalibrationResult(
        n_sims=int(n_sims),
        lift_abs=float(lift_abs),
        empirical_reject_rate=emp_reject,
        reject_ci_low=max(0.0, emp_reject - z_95 * reject_se),
        reject_ci_high=min(1.0, emp_reject + z_95 * reject_se),
        asymptotic_rate=float(asymp_rate),
        delta_ci_coverage=emp_cov,
        coverage_ci_low=max(0.0, emp_cov - z_95 * cov_se),
        coverage_ci_high=min(1.0, emp_cov + z_95 * cov_se),
    )
