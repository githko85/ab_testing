"""Group sequential testing, Lan-DeMets/Kim-DeMets alpha spending, non-binding futility, mSPRT, GAVI, and A/B simulation utilities."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

import numpy as np
from scipy import optimize, stats

SpendingType = Literal["obf", "pocock", "kim_demets"]


@dataclass(frozen=True)
class SimulationRun:
    """Vectorized sequential two-proportion A/B simulation outputs."""

    z_stats: np.ndarray  # shape: (n_sims, K), pooled z-statistics
    diff_stats: np.ndarray  # shape: (n_sims, K), p_treatment - p_control
    se_stats: np.ndarray  # shape: (n_sims, K), unpooled SE of diff_stats
    n_cum: np.ndarray  # shape: (K,), cumulative sample size per arm


@dataclass(frozen=True)
class StoppingResult:
    """Evaluation metrics for a symmetric sequential stopping rule (with optional non-binding futility)."""

    ever_crossed: np.ndarray  # shape: (n_sims, K), efficacy/harm rejections
    first_cross: np.ndarray  # shape: (n_sims, K), first efficacy/harm rejection
    first_stop_idx: np.ndarray  # shape: (n_sims,), index in [0, K-1] of earliest stop (efficacy or futility)
    inc_counts: np.ndarray  # shape: (K,), incremental efficacy/harm rejections
    cum_counts: np.ndarray  # shape: (K,), cumulative efficacy/harm rejections
    inc_rates: np.ndarray  # shape: (K,)
    cum_rates: np.ndarray  # shape: (K,)
    cum_ci_low: np.ndarray  # shape: (K,)
    cum_ci_high: np.ndarray  # shape: (K,)
    asn: float  # Average Sample Number per arm (including futility stops when provided)
    asn_fraction: float  # ASN / max_n_per_arm
    early_stop_rate: float  # fraction stopping strictly before final checkpoint (efficacy or futility)
    mean_early_lift: float  # signed mean raw lift conditional on early efficacy/harm stop (t < 1.0)
    mean_abs_early_lift: float  # mean |raw lift| conditional on early efficacy/harm stop (t < 1.0)
    mean_lift_by_stop: np.ndarray  # shape: (K,), signed mean raw lift given first efficacy stop at look k
    futility_counts: np.ndarray  # shape: (K,), incremental futility stops at each look
    futility_stop_rate: float  # fraction stopping early for futility (0.0 when no futility bounds)


@dataclass(frozen=True)
class MSPRTResult:
    """Evaluation metrics for normal-mixture SPRT always-valid inference."""

    tau: float
    alpha: float
    p_values: np.ndarray  # shape: (n_sims, K), monotone non-increasing always-valid p-values
    ever_crossed: np.ndarray  # shape: (n_sims, K)
    first_cross: np.ndarray  # shape: (n_sims, K)
    first_stop_idx: np.ndarray  # shape: (n_sims,)
    inc_counts: np.ndarray  # shape: (K,)
    cum_counts: np.ndarray  # shape: (K,)
    inc_rates: np.ndarray  # shape: (K,)
    cum_rates: np.ndarray  # shape: (K,)
    cum_ci_low: np.ndarray  # shape: (K,)
    cum_ci_high: np.ndarray  # shape: (K,)
    asn: float
    asn_fraction: float
    early_stop_rate: float
    mean_early_lift: float
    mean_abs_early_lift: float
    anytime_ci_coverage: float
    ci_width_ratio_final: float


@dataclass(frozen=True)
class GAVIResult:
    """Evaluation metrics for Generalized Always-Valid Inference (scale-invariant Asymptotic CS)."""

    n_tune: float
    rho: float
    alpha: float
    p_values: np.ndarray  # shape: (n_sims, K), monotone non-increasing always-valid p-values
    ever_crossed: np.ndarray  # shape: (n_sims, K)
    first_cross: np.ndarray  # shape: (n_sims, K)
    first_stop_idx: np.ndarray  # shape: (n_sims,)
    inc_counts: np.ndarray  # shape: (K,)
    cum_counts: np.ndarray  # shape: (K,)
    inc_rates: np.ndarray  # shape: (K,)
    cum_rates: np.ndarray  # shape: (K,)
    cum_ci_low: np.ndarray  # shape: (K,)
    cum_ci_high: np.ndarray  # shape: (K,)
    asn: float
    asn_fraction: float
    early_stop_rate: float
    mean_early_lift: float
    mean_abs_early_lift: float
    anytime_ci_coverage: float
    ci_width_ratio_final: float


@dataclass(frozen=True)
class AdaptivePeekingResult:
    """Comparison of exogenous Lan-DeMets, data-dependent Lan-DeMets peeking, mSPRT, and GAVI."""

    n_sims: int
    n_looks: int
    alpha: float
    spending: SpendingType
    exogenous_fwer: float
    exogenous_ci_low: float
    exogenous_ci_high: float
    adaptive_ld_fwer: float
    adaptive_ld_ci_low: float
    adaptive_ld_ci_high: float
    msprt_fwer: float
    msprt_ci_low: float
    msprt_ci_high: float
    gavi_fwer: float
    gavi_ci_low: float
    gavi_ci_high: float


def _validate_alpha(alpha: float) -> None:
    if not (0.0 < alpha < 1.0):
        raise ValueError("alpha must lie strictly between 0 and 1.")


def _summarize_rejection_paths(
    ever_crossed: np.ndarray,
    diff_stats: np.ndarray,
    n_cum: np.ndarray,
    stop_idx: np.ndarray | None = None,
) -> dict[str, object]:
    """Shared helper to compute crossing counts, MC CIs, ASN, and conditional early-stop lifts."""
    n_sims, k_looks = ever_crossed.shape
    n_c = np.asarray(n_cum, dtype=float)
    prev_crossed = np.hstack([np.zeros((n_sims, 1), dtype=bool), ever_crossed[:, :-1]])
    first_cross = ever_crossed & (~prev_crossed)

    inc_counts = first_cross.sum(axis=0)
    cum_counts = ever_crossed.sum(axis=0)
    inc_rates = inc_counts / n_sims
    cum_rates = cum_counts / n_sims
    cum_se = np.sqrt(cum_rates * (1.0 - cum_rates) / n_sims)
    z_95 = float(stats.norm.isf(0.025))

    eff_stop_idx = np.where(ever_crossed[:, -1], np.argmax(ever_crossed, axis=1), k_looks - 1)
    first_stop_idx = eff_stop_idx if stop_idx is None else stop_idx

    asn = float(np.mean(n_c[first_stop_idx]))
    asn_fraction = asn / float(n_c[-1])
    early_stop_rate = float(np.mean(first_stop_idx < k_looks - 1))

    early_eff_mask = ever_crossed[:, -1] & (eff_stop_idx < k_looks - 1)
    if np.any(early_eff_mask):
        rows = np.nonzero(early_eff_mask)[0]
        early_diffs = diff_stats[rows, eff_stop_idx[rows]]
        mean_early_lift = float(np.mean(early_diffs))
        mean_abs_early_lift = float(np.mean(np.abs(early_diffs)))
    else:
        mean_early_lift = float("nan")
        mean_abs_early_lift = float("nan")

    mean_lift_by_stop = np.array(
        [
            float(np.mean(diff_stats[first_cross[:, k], k])) if np.any(first_cross[:, k]) else float("nan")
            for k in range(k_looks)
        ],
        dtype=float,
    )

    return {
        "ever_crossed": ever_crossed,
        "first_cross": first_cross,
        "first_stop_idx": first_stop_idx,
        "inc_counts": inc_counts,
        "cum_counts": cum_counts,
        "inc_rates": inc_rates,
        "cum_rates": cum_rates,
        "cum_ci_low": np.clip(cum_rates - z_95 * cum_se, 0.0, 1.0),
        "cum_ci_high": np.clip(cum_rates + z_95 * cum_se, 0.0, 1.0),
        "asn": asn,
        "asn_fraction": asn_fraction,
        "early_stop_rate": early_stop_rate,
        "mean_early_lift": mean_early_lift,
        "mean_abs_early_lift": mean_abs_early_lift,
        "mean_lift_by_stop": mean_lift_by_stop,
    }


def sequential_corr_matrix(checkpoints: np.ndarray) -> np.ndarray:
    """Canonical sequential correlation matrix Corr(Z_j, Z_k) = sqrt(t_j / t_k)."""
    t = np.asarray(checkpoints, dtype=float)
    if t.ndim != 1 or len(t) == 0:
        raise ValueError("checkpoints must be a non-empty 1D array.")
    if np.any(t <= 0) or np.any(np.diff(t) <= 0):
        raise ValueError("checkpoints must be strictly increasing and positive.")
    return np.sqrt(np.minimum.outer(t, t) / np.maximum.outer(t, t))


def mvn_fwer(boundaries: np.ndarray, checkpoints: np.ndarray, abseps: float = 1e-6) -> float:
    """Asymptotic two-sided family-wise Type I error via SciPy's MVN CDF.

    Pins rng=0 for deterministic quasi-Monte Carlo integration. For high-dimensional
    look schedules (K >= 15), recursive numerical integration (Armitage-McPherson-Rowe)
    is preferable to multivariate QMC.
    """
    b = np.asarray(boundaries, dtype=float)
    t = np.asarray(checkpoints, dtype=float)
    if b.ndim != 1 or t.ndim != 1 or len(b) != len(t) or len(b) == 0:
        raise ValueError("boundaries and checkpoints must be non-empty 1D arrays of equal length.")
    if np.any(b <= 0):
        raise ValueError("boundaries must be strictly positive.")
    if len(b) == 1:
        return float(2.0 * stats.norm.sf(b[0]))
    cov = sequential_corr_matrix(t)
    return float(
        1.0
        - stats.multivariate_normal.cdf(
            b, cov=cov, lower_limit=-b, rng=0, abseps=abseps
        )
    )


def mvn_one_sided_fwer(
    boundaries: np.ndarray, checkpoints: np.ndarray, abseps: float = 1e-6
) -> float:
    """Asymptotic one-sided (upper-tail) family-wise Type I error via SciPy's MVN CDF."""
    b = np.asarray(boundaries, dtype=float)
    t = np.asarray(checkpoints, dtype=float)
    if b.ndim != 1 or t.ndim != 1 or len(b) != len(t) or len(b) == 0:
        raise ValueError("boundaries and checkpoints must be non-empty 1D arrays of equal length.")
    if len(b) == 1:
        return float(stats.norm.sf(b[0]))
    cov = sequential_corr_matrix(t)
    return float(1.0 - stats.multivariate_normal.cdf(b, cov=cov, rng=0, abseps=abseps))


def mvn_cumulative_and_incremental(
    boundaries: np.ndarray, checkpoints: np.ndarray, abseps: float = 1e-6
) -> tuple[np.ndarray, np.ndarray]:
    """Asymptotic MVN cumulative and incremental crossing probabilities at each look."""
    b = np.asarray(boundaries, dtype=float)
    t = np.asarray(checkpoints, dtype=float)
    if b.ndim != 1 or t.ndim != 1 or len(b) != len(t) or len(b) == 0:
        raise ValueError("boundaries and checkpoints must be non-empty 1D arrays of equal length.")
    cum = np.array(
        [mvn_fwer(b[:k], t[:k], abseps=abseps) for k in range(1, len(b) + 1)],
        dtype=float,
    )
    inc = np.diff(cum, prepend=0.0)
    return cum, inc


def mvn_h1_power_and_asn(
    boundaries: np.ndarray,
    checkpoints: np.ndarray,
    total_per_arm: int,
    p_control: float,
    lift: float,
    abseps: float = 1e-6,
) -> tuple[np.ndarray, np.ndarray, float]:
    """Asymptotic non-central MVN cumulative power, incremental power, and ASN fraction under H1."""
    b = np.asarray(boundaries, dtype=float)
    t = np.asarray(checkpoints, dtype=float)
    if b.ndim != 1 or t.ndim != 1 or len(b) != len(t) or len(b) == 0:
        raise ValueError("boundaries and checkpoints must be non-empty 1D arrays of equal length.")
    p_treat = p_control + lift
    if not (0.0 < p_control < 1.0) or not (0.0 < p_treat < 1.0):
        raise ValueError("p_control and p_control + lift must lie in (0, 1).")
    if total_per_arm <= 0:
        raise ValueError("total_per_arm must be positive.")

    n_cum = np.round(t * total_per_arm).astype(float)
    p_bar = 0.5 * (p_control + p_treat)
    se_pool = np.sqrt(2.0 * p_bar * (1.0 - p_bar) / n_cum)
    se_alt = np.sqrt((p_control * (1.0 - p_control) + p_treat * (1.0 - p_treat)) / n_cum)

    # Standardize Z_k = diff / se_pool to unit-variance MVN with drift mu_k = lift / se_alt
    scale = se_pool / se_alt
    b_scaled = b * scale
    mu = lift / se_alt

    cum = np.empty(len(b), dtype=float)
    for k in range(1, len(b) + 1):
        if k == 1:
            stay = float(
                stats.norm.cdf(b_scaled[0] - mu[0]) - stats.norm.cdf(-b_scaled[0] - mu[0])
            )
        else:
            cov = sequential_corr_matrix(t[:k])
            stay = float(
                stats.multivariate_normal.cdf(
                    b_scaled[:k],
                    mean=mu[:k],
                    cov=cov,
                    lower_limit=-b_scaled[:k],
                    rng=0,
                    abseps=abseps,
                )
            )
        cum[k - 1] = float(np.clip(1.0 - stay, 0.0, 1.0))

    inc = np.diff(cum, prepend=0.0)
    # Probability of stopping at look k (final look absorbs all non-crossing paths)
    stop_probs = inc.copy()
    stop_probs[-1] += max(0.0, 1.0 - cum[-1])
    asn_fraction = float(np.sum(stop_probs * (n_cum / n_cum[-1])))
    return cum, inc, asn_fraction


def solve_obf_boundaries(
    checkpoints: np.ndarray, alpha: float = 0.05, abseps: float = 1e-6
) -> tuple[float, np.ndarray]:
    """Solve two-sided O'Brien-Fleming boundaries c_k = C_OBF / sqrt(t_k)."""
    _validate_alpha(alpha)
    t = np.asarray(checkpoints, dtype=float)
    sequential_corr_matrix(t)
    z_fixed = float(stats.norm.isf(alpha / 2.0))
    c_obf = float(
        optimize.brentq(
            lambda c: mvn_fwer(c / np.sqrt(t), t, abseps=abseps) - alpha,
            z_fixed * 0.90,
            z_fixed * 1.50,
            xtol=1e-5,
        )
    )
    return c_obf, c_obf / np.sqrt(t)


def solve_one_sided_obf_boundaries(
    checkpoints: np.ndarray, alpha: float = 0.05, abseps: float = 1e-6
) -> tuple[float, np.ndarray]:
    """Solve one-sided O'Brien-Fleming boundaries c_k = C_OBF / sqrt(t_k) for guardrails/NI."""
    _validate_alpha(alpha)
    t = np.asarray(checkpoints, dtype=float)
    sequential_corr_matrix(t)
    z_fixed = float(stats.norm.isf(alpha))
    c_obf = float(
        optimize.brentq(
            lambda c: mvn_one_sided_fwer(c / np.sqrt(t), t, abseps=abseps) - alpha,
            z_fixed * 0.90,
            z_fixed * 1.50,
            xtol=1e-5,
        )
    )
    return c_obf, c_obf / np.sqrt(t)


def solve_pocock_boundaries(
    checkpoints: np.ndarray, alpha: float = 0.05, abseps: float = 1e-6
) -> tuple[float, np.ndarray]:
    """Solve constant two-sided Pocock boundaries c_k = C_Pocock."""
    _validate_alpha(alpha)
    t = np.asarray(checkpoints, dtype=float)
    sequential_corr_matrix(t)
    z_fixed = float(stats.norm.isf(alpha / 2.0))
    c_poc = float(
        optimize.brentq(
            lambda c: mvn_fwer(np.full(len(t), c), t, abseps=abseps) - alpha,
            z_fixed * 0.90,
            z_fixed * 2.20,
            xtol=1e-5,
        )
    )
    return c_poc, np.full(len(t), c_poc)


def lan_demets_obf_spend(checkpoints: np.ndarray, alpha: float = 0.05) -> np.ndarray:
    """Lan-DeMets O'Brien-Fleming-like cumulative alpha-spending function."""
    _validate_alpha(alpha)
    t = np.asarray(checkpoints, dtype=float)
    if np.any((t < 0.0) | (t > 1.0)):
        raise ValueError("Information fractions t must lie in [0, 1].")
    z_crit = float(stats.norm.isf(alpha / 2.0))
    spend = np.zeros_like(t, dtype=float)
    pos = t > 0.0
    spend[pos] = 2.0 * stats.norm.sf(z_crit / np.sqrt(t[pos]))
    return np.clip(spend, 0.0, alpha)


def lan_demets_pocock_spend(checkpoints: np.ndarray, alpha: float = 0.05) -> np.ndarray:
    """Lan-DeMets Pocock-like cumulative alpha-spending function."""
    _validate_alpha(alpha)
    t = np.asarray(checkpoints, dtype=float)
    if np.any((t < 0.0) | (t > 1.0)):
        raise ValueError("Information fractions t must lie in [0, 1].")
    return np.clip(alpha * np.log(1.0 + (np.e - 1.0) * t), 0.0, alpha)


def kim_demets_spend(
    checkpoints: np.ndarray, alpha: float = 0.05, rho: float = 3.0
) -> np.ndarray:
    """Kim-DeMets power-family cumulative alpha-spending function alpha*(t) = alpha * t^rho.

    Larger rho yields more conservative early spending (rho = 3 closely approximates OBF;
    rho = 1 corresponds to linear Pocock-like spending).
    """
    _validate_alpha(alpha)
    if rho <= 0.0:
        raise ValueError("Kim-DeMets power parameter rho must be strictly positive.")
    t = np.asarray(checkpoints, dtype=float)
    if np.any((t < 0.0) | (t > 1.0)):
        raise ValueError("Information fractions t must lie in [0, 1].")
    return np.clip(alpha * np.power(t, rho), 0.0, alpha)


def solve_lan_demets_boundaries(
    checkpoints: np.ndarray,
    alpha: float = 0.05,
    spending: SpendingType = "obf",
    rho: float = 3.0,
    abseps: float = 1e-6,
) -> tuple[np.ndarray, np.ndarray]:
    """Sequentially solve two-sided Lan-DeMets boundaries matching cumulative alpha spend.

    Supports O'Brien-Fleming-like ("obf"), Pocock-like ("pocock"), and Kim-DeMets
    power-family ("kim_demets", parameterized by rho) spending functions.
    Returns (boundaries, target_cumulative_spend).
    """
    _validate_alpha(alpha)
    t = np.asarray(checkpoints, dtype=float)
    sequential_corr_matrix(t)
    if t[-1] > 1.0 + 1e-12:
        raise ValueError("Information fractions must satisfy t <= 1.0.")
    t_clipped = np.clip(t, 0.0, 1.0)

    if spending == "obf":
        target_cum = lan_demets_obf_spend(t_clipped, alpha=alpha)
    elif spending == "pocock":
        target_cum = lan_demets_pocock_spend(t_clipped, alpha=alpha)
    elif spending == "kim_demets":
        target_cum = kim_demets_spend(t_clipped, alpha=alpha, rho=rho)
    else:
        raise ValueError(f"Unsupported spending function: {spending}")

    boundaries = np.empty(len(t), dtype=float)
    # Stage 1: closed-form two-sided normal quantile
    boundaries[0] = float(stats.norm.isf(max(target_cum[0], 1e-15) / 2.0))

    for k in range(1, len(t)):
        target_k = float(target_cum[k])
        prev_b = boundaries[:k]
        prev_spend = mvn_fwer(prev_b, t_clipped[:k], abseps=abseps)
        if target_k <= prev_spend + 1e-12:
            boundaries[k] = 8.0
            continue

        def _obj(c: float, _prev_b: np.ndarray = prev_b, _k: int = k, _target: float = target_k) -> float:
            cand = np.append(_prev_b, c)
            return mvn_fwer(cand, t_clipped[: _k + 1], abseps=abseps) - _target

        lo, hi = 0.5, 8.0
        while _obj(hi) > 0.0 and hi < 15.0:
            hi += 2.0
        boundaries[k] = float(optimize.brentq(_obj, lo, hi, xtol=1e-5))

    return boundaries, target_cum


def solve_non_binding_futility_boundaries(
    efficacy_boundaries: np.ndarray,
    checkpoints: np.ndarray,
    total_per_arm: int,
    p_control: float,
    design_lift: float,
    cp_threshold: float = 0.20,
) -> np.ndarray:
    """Compute symmetric non-binding inner-wedge futility thresholds via conditional power.

    At interim look k < K - 1, stopping for futility when |Z_k| < f_k corresponds to
    Brownian-motion conditional power under `design_lift` dropping below `cp_threshold`.
    Efficacy boundaries are solved independently (ignoring futility), so Type I error
    remains controlled at <= alpha even if a team overrides a futility stop.
    Returns f_k >= 0 (with f_k = 0.0 meaning no futility stopping at look k, including k = K - 1).
    """
    b = np.asarray(efficacy_boundaries, dtype=float)
    t = np.asarray(checkpoints, dtype=float)
    if b.ndim != 1 or t.ndim != 1 or len(b) != len(t) or len(b) == 0:
        raise ValueError("efficacy_boundaries and checkpoints must be non-empty 1D arrays of equal length.")
    sequential_corr_matrix(t)
    if t[-1] > 1.0 + 1e-12:
        raise ValueError("checkpoints must satisfy t <= 1.0.")
    if total_per_arm <= 0:
        raise ValueError("total_per_arm must be positive.")
    if design_lift <= 0.0:
        raise ValueError("design_lift must be strictly positive.")
    if not (0.0 < cp_threshold < 1.0):
        raise ValueError("cp_threshold must lie strictly between 0 and 1.")
    p_treat = p_control + design_lift
    if not (0.0 < p_control < 1.0) or not (0.0 < p_treat < 1.0):
        raise ValueError("p_control and p_control + design_lift must lie in (0, 1).")

    p_bar = 0.5 * (p_control + p_treat)
    se_pool_final = float(np.sqrt(2.0 * p_bar * (1.0 - p_bar) / total_per_arm))
    se_alt_final = float(
        np.sqrt((p_control * (1.0 - p_control) + p_treat * (1.0 - p_treat)) / total_per_arm)
    )
    scale = se_pool_final / se_alt_final
    theta = design_lift / se_alt_final
    b_final_scaled = float(b[-1]) * scale
    z_cp = float(stats.norm.ppf(1.0 - cp_threshold))

    futility = np.zeros(len(t), dtype=float)
    for k in range(len(t) - 1):
        tk = float(t[k])
        if tk >= 1.0:
            continue
        f_scaled = (b_final_scaled - (1.0 - tk) * theta - np.sqrt(1.0 - tk) * z_cp) / np.sqrt(tk)
        f_k = f_scaled / scale
        if f_k > 0.0:
            futility[k] = min(f_k, max(0.0, float(b[k]) - 1e-6))
    return futility


def msprt_likelihood_ratio(
    diff: np.ndarray, se: np.ndarray, tau: float
) -> np.ndarray:
    """Normal-mixture SPRT likelihood ratio Lambda_n(tau^2) for Gaussian prior N(0, tau^2)."""
    if tau <= 0.0:
        raise ValueError("Mixing standard deviation tau must be strictly positive.")
    d = np.asarray(diff, dtype=float)
    s = np.asarray(se, dtype=float)
    v = s**2
    tau2 = tau**2

    valid = v > 0.0
    log_lr = np.zeros_like(d, dtype=float)
    log_lr[valid] = 0.5 * np.log(v[valid] / (v[valid] + tau2)) + (
        tau2 * (d[valid] ** 2)
    ) / (2.0 * v[valid] * (v[valid] + tau2))
    return np.exp(np.clip(log_lr, -700.0, 700.0))


def msprt_always_valid_pvalues(
    diff_stats: np.ndarray, se_stats: np.ndarray, tau: float
) -> np.ndarray:
    """Monotone non-increasing always-valid p-values p_n = min(1, min_{s<=n} 1 / Lambda_s)."""
    lr = msprt_likelihood_ratio(diff_stats, se_stats, tau=tau)
    raw_p = np.minimum(1.0, 1.0 / lr)
    return np.minimum.accumulate(raw_p, axis=1)


def msprt_confidence_sequence(
    diff_stats: np.ndarray, se_stats: np.ndarray, tau: float, alpha: float = 0.05
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Time-uniform (1 - alpha) mSPRT confidence sequence (low, high, half_width)."""
    _validate_alpha(alpha)
    if tau <= 0.0:
        raise ValueError("Mixing standard deviation tau must be strictly positive.")
    d = np.asarray(diff_stats, dtype=float)
    s = np.asarray(se_stats, dtype=float)
    v = s**2
    tau2 = tau**2

    half_width = np.full_like(d, np.inf, dtype=float)
    valid = v > 0.0
    half_width[valid] = np.sqrt(
        (v[valid] * (v[valid] + tau2) / tau2)
        * (2.0 * np.log(1.0 / alpha) + np.log((v[valid] + tau2) / v[valid]))
    )
    return d - half_width, d + half_width, half_width


def msprt_equivalent_z_boundary(
    se: np.ndarray, tau: float, alpha: float = 0.05
) -> np.ndarray:
    """Equivalent |z|-score threshold for mSPRT at standard error(s) se."""
    _validate_alpha(alpha)
    if tau <= 0.0:
        raise ValueError("Mixing standard deviation tau must be strictly positive.")
    s = np.asarray(se, dtype=float)
    if np.any(s <= 0.0):
        raise ValueError("Standard errors se must be strictly positive.")
    v = s**2
    tau2 = tau**2
    return np.sqrt(((v + tau2) / tau2) * (2.0 * np.log(1.0 / alpha) + np.log((v + tau2) / v)))


def gavi_optimal_rho(n_tune: float, alpha: float = 0.05) -> float:
    """Optimal scale-invariant tuning parameter rho minimizing Asymptotic CS width near n_tune.

    Follows Waudby-Smith et al. (2024), Proposition 1:
    rho = sqrt((-2 * ln(alpha) + ln(-2 * ln(alpha) + 1)) / n_tune).
    """
    _validate_alpha(alpha)
    if n_tune <= 0.0:
        raise ValueError("n_tune must be strictly positive.")
    c = -2.0 * np.log(alpha)
    return float(np.sqrt((c + np.log(c + 1.0)) / n_tune))


def gavi_confidence_sequence(
    diff_stats: np.ndarray,
    se_stats: np.ndarray,
    n_cum: np.ndarray,
    n_tune: float,
    alpha: float = 0.05,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Scale-invariant Generalized Always-Valid Inference (AsympCS) confidence sequence.

    Parameterized by target sample size per arm `n_tune` rather than a metric-specific
    effect-size prior tau, using observed standard errors `se_stats`.
    """
    _validate_alpha(alpha)
    rho = gavi_optimal_rho(n_tune=n_tune, alpha=alpha)
    d = np.asarray(diff_stats, dtype=float)
    s = np.asarray(se_stats, dtype=float)
    n_c = np.asarray(n_cum, dtype=float)
    if d.ndim != 2 or s.shape != d.shape or n_c.shape != (d.shape[1],):
        raise ValueError("diff_stats and se_stats must be 2D arrays matching len(n_cum).")
    if np.any(n_c <= 0.0):
        raise ValueError("n_cum values must be strictly positive.")

    nr2 = n_c[None, :] * (rho**2)
    mult = np.sqrt(((nr2 + 1.0) / nr2) * (2.0 * np.log(1.0 / alpha) + np.log(nr2 + 1.0)))
    half_width = np.where(s > 0.0, s * mult, np.inf)
    return d - half_width, d + half_width, half_width


def gavi_always_valid_pvalues(
    diff_stats: np.ndarray,
    se_stats: np.ndarray,
    n_cum: np.ndarray,
    n_tune: float,
    alpha: float = 0.05,
) -> np.ndarray:
    """Monotone non-increasing always-valid p-values dual to `gavi_confidence_sequence`."""
    rho = gavi_optimal_rho(n_tune=n_tune, alpha=alpha)
    d = np.asarray(diff_stats, dtype=float)
    s = np.asarray(se_stats, dtype=float)
    n_c = np.asarray(n_cum, dtype=float)
    if d.ndim != 2 or s.shape != d.shape or n_c.shape != (d.shape[1],):
        raise ValueError("diff_stats and se_stats must be 2D arrays matching len(n_cum).")
    if np.any(n_c <= 0.0):
        raise ValueError("n_cum values must be strictly positive.")

    nr2 = np.broadcast_to(n_c[None, :] * (rho**2), d.shape)
    valid = s > 0.0
    log_p = np.zeros_like(d, dtype=float)
    z2 = np.zeros_like(d, dtype=float)
    z2[valid] = (d[valid] / s[valid]) ** 2
    log_p[valid] = 0.5 * np.log(nr2[valid] + 1.0) - (nr2[valid] * z2[valid]) / (
        2.0 * (nr2[valid] + 1.0)
    )
    raw_p = np.where(valid, np.minimum(1.0, np.exp(np.clip(log_p, -700.0, 0.0))), 1.0)
    return np.minimum.accumulate(raw_p, axis=1)


def gavi_equivalent_z_boundary(
    n_cum: np.ndarray, n_tune: float, alpha: float = 0.05
) -> np.ndarray:
    """Equivalent |z|-score threshold for scale-invariant GAVI at sample sizes n_cum."""
    _validate_alpha(alpha)
    rho = gavi_optimal_rho(n_tune=n_tune, alpha=alpha)
    n_c = np.asarray(n_cum, dtype=float)
    if np.any(n_c <= 0.0):
        raise ValueError("n_cum values must be strictly positive.")
    nr2 = n_c * (rho**2)
    return np.sqrt(((nr2 + 1.0) / nr2) * (2.0 * np.log(1.0 / alpha) + np.log(nr2 + 1.0)))


def simulate_sequential_ab(
    n_sims: int,
    checkpoints: np.ndarray,
    total_per_arm: int,
    p_control: float,
    lift: float = 0.0,
    seed: int = 42,
) -> SimulationRun:
    """Simulate vectorized two-arm binomial A/B tests evaluated at sequential checkpoints."""
    if n_sims <= 0:
        raise ValueError("n_sims must be positive.")
    if total_per_arm <= 0:
        raise ValueError("total_per_arm must be positive.")
    p_treat = p_control + lift
    if not (0.0 < p_control < 1.0) or not (0.0 < p_treat < 1.0):
        raise ValueError("p_control and p_control + lift must lie strictly in (0, 1).")

    t = np.asarray(checkpoints, dtype=float)
    sequential_corr_matrix(t)
    n_cum = np.round(t * total_per_arm).astype(int)
    n_batch = np.diff(n_cum, prepend=0)
    if np.any(n_batch <= 0):
        raise ValueError("Each checkpoint must add at least one user per arm.")

    rng = np.random.default_rng(seed)

    ctrl_batches = rng.binomial(n=n_batch[None, :], p=p_control, size=(n_sims, len(t)))
    trt_batches = rng.binomial(n=n_batch[None, :], p=p_treat, size=(n_sims, len(t)))

    ctrl_cum = np.cumsum(ctrl_batches, axis=1)
    trt_cum = np.cumsum(trt_batches, axis=1)

    p_c = ctrl_cum / n_cum[None, :]
    p_t = trt_cum / n_cum[None, :]
    diff_stats = p_t - p_c

    p_pool = (ctrl_cum + trt_cum) / (2.0 * n_cum[None, :])
    se_pool = np.sqrt(p_pool * (1.0 - p_pool) * (2.0 / n_cum[None, :]))
    z_stats = np.divide(diff_stats, se_pool, out=np.zeros_like(diff_stats), where=se_pool > 0.0)

    se_unpooled = np.sqrt((p_c * (1.0 - p_c) + p_t * (1.0 - p_t)) / n_cum[None, :])

    return SimulationRun(
        z_stats=z_stats,
        diff_stats=diff_stats,
        se_stats=se_unpooled,
        n_cum=n_cum,
    )


def evaluate_stopping_rule(
    z_stats: np.ndarray,
    diff_stats: np.ndarray,
    boundaries: np.ndarray,
    n_cum: np.ndarray,
    futility_boundaries: np.ndarray | None = None,
) -> StoppingResult:
    """Evaluate efficacy/harm crossing rates, ASN, early-stop lift bias, and optional futility."""
    if z_stats.ndim != 2 or diff_stats.shape != z_stats.shape:
        raise ValueError("z_stats and diff_stats must be 2D arrays with identical shape.")
    n_sims, k_looks = z_stats.shape
    b = np.asarray(boundaries, dtype=float)
    n_c = np.asarray(n_cum, dtype=float)
    if b.shape != (k_looks,) or n_c.shape != (k_looks,):
        raise ValueError("boundaries and n_cum must have length equal to z_stats.shape[1].")

    abs_z = np.abs(z_stats)
    eff_hit = abs_z > b[None, :]

    if futility_boundaries is None:
        ever_crossed = np.maximum.accumulate(eff_hit, axis=1)
        stop_idx = None
        futility_counts = np.zeros(k_looks, dtype=int)
        futility_stop_rate = 0.0
    else:
        f = np.asarray(futility_boundaries, dtype=float)
        if f.shape != (k_looks,):
            raise ValueError("futility_boundaries must have length equal to z_stats.shape[1].")
        if np.any(f < 0.0):
            raise ValueError("futility_boundaries must be non-negative.")

        # Futility applies strictly at interim looks k < K - 1 where f_k > 0
        fut_active = np.zeros(k_looks, dtype=bool)
        fut_active[:-1] = f[:-1] > 0.0
        fut_hit = (abs_z < f[None, :]) & fut_active[None, :]

        # Track first stop sequentially across the K looks (vectorized over n_sims)
        alive = np.ones(n_sims, dtype=bool)
        first_eff = np.zeros((n_sims, k_looks), dtype=bool)
        first_fut = np.zeros((n_sims, k_looks), dtype=bool)
        stop_idx = np.full(n_sims, k_looks - 1, dtype=int)

        for k in range(k_looks):
            stop_e = alive & eff_hit[:, k]
            stop_f = alive & (~stop_e) & fut_hit[:, k]
            first_eff[:, k] = stop_e
            first_fut[:, k] = stop_f
            stopped_now = stop_e | stop_f
            stop_idx[stopped_now] = k
            alive &= ~stopped_now

        ever_crossed = np.maximum.accumulate(first_eff, axis=1)
        futility_counts = first_fut.sum(axis=0).astype(int)
        futility_stop_rate = float(np.mean(first_fut.any(axis=1)))

    summary = _summarize_rejection_paths(ever_crossed, diff_stats, n_c, stop_idx=stop_idx)
    return StoppingResult(
        ever_crossed=summary["ever_crossed"],  # type: ignore[arg-type]
        first_cross=summary["first_cross"],  # type: ignore[arg-type]
        first_stop_idx=summary["first_stop_idx"],  # type: ignore[arg-type]
        inc_counts=summary["inc_counts"],  # type: ignore[arg-type]
        cum_counts=summary["cum_counts"],  # type: ignore[arg-type]
        inc_rates=summary["inc_rates"],  # type: ignore[arg-type]
        cum_rates=summary["cum_rates"],  # type: ignore[arg-type]
        cum_ci_low=summary["cum_ci_low"],  # type: ignore[arg-type]
        cum_ci_high=summary["cum_ci_high"],  # type: ignore[arg-type]
        asn=summary["asn"],  # type: ignore[arg-type]
        asn_fraction=summary["asn_fraction"],  # type: ignore[arg-type]
        early_stop_rate=summary["early_stop_rate"],  # type: ignore[arg-type]
        mean_early_lift=summary["mean_early_lift"],  # type: ignore[arg-type]
        mean_abs_early_lift=summary["mean_abs_early_lift"],  # type: ignore[arg-type]
        mean_lift_by_stop=summary["mean_lift_by_stop"],  # type: ignore[arg-type]
        futility_counts=futility_counts,
        futility_stop_rate=futility_stop_rate,
    )


def evaluate_msprt_paths(
    diff_stats: np.ndarray,
    se_stats: np.ndarray,
    n_cum: np.ndarray,
    tau: float,
    alpha: float = 0.05,
    true_lift: float = 0.0,
) -> MSPRTResult:
    """Evaluate normal-mixture SPRT stopping rates, ASN, and anytime confidence sequence coverage."""
    _validate_alpha(alpha)
    if diff_stats.ndim != 2 or se_stats.shape != diff_stats.shape:
        raise ValueError("diff_stats and se_stats must be 2D arrays with identical shape.")
    k_looks = diff_stats.shape[1]
    n_c = np.asarray(n_cum, dtype=float)
    if n_c.shape != (k_looks,):
        raise ValueError("n_cum must have length equal to diff_stats.shape[1].")

    p_vals = msprt_always_valid_pvalues(diff_stats, se_stats, tau=tau)
    ci_low, ci_high, half_width = msprt_confidence_sequence(
        diff_stats, se_stats, tau=tau, alpha=alpha
    )
    ever_crossed = p_vals <= alpha
    summary = _summarize_rejection_paths(ever_crossed, diff_stats, n_c)

    anytime_covered = np.all((ci_low <= true_lift) & (true_lift <= ci_high), axis=1)
    anytime_ci_coverage = float(np.mean(anytime_covered))

    z_fixed = float(stats.norm.isf(alpha / 2.0))
    valid_final = se_stats[:, -1] > 0.0
    width_ratios = half_width[valid_final, -1] / (z_fixed * se_stats[valid_final, -1])
    ci_width_ratio_final = float(np.mean(width_ratios))

    return MSPRTResult(
        tau=float(tau),
        alpha=float(alpha),
        p_values=p_vals,
        ever_crossed=summary["ever_crossed"],  # type: ignore[arg-type]
        first_cross=summary["first_cross"],  # type: ignore[arg-type]
        first_stop_idx=summary["first_stop_idx"],  # type: ignore[arg-type]
        inc_counts=summary["inc_counts"],  # type: ignore[arg-type]
        cum_counts=summary["cum_counts"],  # type: ignore[arg-type]
        inc_rates=summary["inc_rates"],  # type: ignore[arg-type]
        cum_rates=summary["cum_rates"],  # type: ignore[arg-type]
        cum_ci_low=summary["cum_ci_low"],  # type: ignore[arg-type]
        cum_ci_high=summary["cum_ci_high"],  # type: ignore[arg-type]
        asn=summary["asn"],  # type: ignore[arg-type]
        asn_fraction=summary["asn_fraction"],  # type: ignore[arg-type]
        early_stop_rate=summary["early_stop_rate"],  # type: ignore[arg-type]
        mean_early_lift=summary["mean_early_lift"],  # type: ignore[arg-type]
        mean_abs_early_lift=summary["mean_abs_early_lift"],  # type: ignore[arg-type]
        anytime_ci_coverage=anytime_ci_coverage,
        ci_width_ratio_final=ci_width_ratio_final,
    )


def evaluate_gavi_paths(
    diff_stats: np.ndarray,
    se_stats: np.ndarray,
    n_cum: np.ndarray,
    n_tune: float,
    alpha: float = 0.05,
    true_lift: float = 0.0,
) -> GAVIResult:
    """Evaluate scale-invariant GAVI (AsympCS) stopping rates, ASN, and anytime coverage."""
    _validate_alpha(alpha)
    rho = gavi_optimal_rho(n_tune=n_tune, alpha=alpha)
    if diff_stats.ndim != 2 or se_stats.shape != diff_stats.shape:
        raise ValueError("diff_stats and se_stats must be 2D arrays with identical shape.")
    k_looks = diff_stats.shape[1]
    n_c = np.asarray(n_cum, dtype=float)
    if n_c.shape != (k_looks,):
        raise ValueError("n_cum must have length equal to diff_stats.shape[1].")

    p_vals = gavi_always_valid_pvalues(diff_stats, se_stats, n_c, n_tune=n_tune, alpha=alpha)
    ci_low, ci_high, half_width = gavi_confidence_sequence(
        diff_stats, se_stats, n_c, n_tune=n_tune, alpha=alpha
    )
    ever_crossed = p_vals <= alpha
    summary = _summarize_rejection_paths(ever_crossed, diff_stats, n_c)

    anytime_covered = np.all((ci_low <= true_lift) & (true_lift <= ci_high), axis=1)
    anytime_ci_coverage = float(np.mean(anytime_covered))

    z_fixed = float(stats.norm.isf(alpha / 2.0))
    valid_final = se_stats[:, -1] > 0.0
    width_ratios = half_width[valid_final, -1] / (z_fixed * se_stats[valid_final, -1])
    ci_width_ratio_final = float(np.mean(width_ratios))

    return GAVIResult(
        n_tune=float(n_tune),
        rho=rho,
        alpha=float(alpha),
        p_values=p_vals,
        ever_crossed=summary["ever_crossed"],  # type: ignore[arg-type]
        first_cross=summary["first_cross"],  # type: ignore[arg-type]
        first_stop_idx=summary["first_stop_idx"],  # type: ignore[arg-type]
        inc_counts=summary["inc_counts"],  # type: ignore[arg-type]
        cum_counts=summary["cum_counts"],  # type: ignore[arg-type]
        inc_rates=summary["inc_rates"],  # type: ignore[arg-type]
        cum_rates=summary["cum_rates"],  # type: ignore[arg-type]
        cum_ci_low=summary["cum_ci_low"],  # type: ignore[arg-type]
        cum_ci_high=summary["cum_ci_high"],  # type: ignore[arg-type]
        asn=summary["asn"],  # type: ignore[arg-type]
        asn_fraction=summary["asn_fraction"],  # type: ignore[arg-type]
        early_stop_rate=summary["early_stop_rate"],  # type: ignore[arg-type]
        mean_early_lift=summary["mean_early_lift"],  # type: ignore[arg-type]
        mean_abs_early_lift=summary["mean_abs_early_lift"],  # type: ignore[arg-type]
        anytime_ci_coverage=anytime_ci_coverage,
        ci_width_ratio_final=ci_width_ratio_final,
    )


def simulate_adaptive_peeking_bias(
    n_sims: int,
    checkpoints: np.ndarray,
    total_per_arm: int,
    p_control: float,
    tau: float,
    alpha: float = 0.05,
    spending: SpendingType = "obf",
    rho: float = 3.0,
    seed: int = 42,
    sim: SimulationRun | None = None,
) -> AdaptivePeekingResult:
    """Demonstrate that data-dependent peeking breaks Lan-DeMets while mSPRT/GAVI hold <= alpha.

    Under the adaptive peeking misuse, a stakeholder monitors the live dashboard across
    `checkpoints` and declares an "official" first Lan-DeMets interim look only if |Z_t|
    exceeds the single-interim Lan-DeMets boundary z_LD(t) = Phi^{-1}(1 - alpha*(t)/2)
    (stopping immediately if triggered, otherwise taking a single final look at t=1.0).
    Contrast this against an exogenous 2-look schedule (midpoint + final) and always-valid
    mSPRT / GAVI on identical simulated trajectories.
    """
    _validate_alpha(alpha)
    t = np.asarray(checkpoints, dtype=float)
    sequential_corr_matrix(t)
    if t[-1] > 1.0 + 1e-12:
        raise ValueError("checkpoints must lie in (0, 1].")

    if sim is None:
        sim_run = simulate_sequential_ab(
            n_sims=n_sims,
            checkpoints=t,
            total_per_arm=total_per_arm,
            p_control=p_control,
            lift=0.0,
            seed=seed,
        )
    else:
        if sim.z_stats.shape[1] != len(t):
            raise ValueError("Provided SimulationRun must match len(checkpoints).")
        sim_run = sim
        n_sims = int(sim.z_stats.shape[0])

    # 1. Exogenous pre-specified Lan-DeMets schedule (single midpoint + final look)
    mid_idx = len(t) // 2 - 1
    exo_indices = np.array([mid_idx, len(t) - 1], dtype=int) if len(t) >= 2 else np.array([0])
    exo_b, _ = solve_lan_demets_boundaries(
        t[exo_indices], alpha=alpha, spending=spending, rho=rho
    )
    exo_res = evaluate_stopping_rule(
        sim_run.z_stats[:, exo_indices],
        sim_run.diff_stats[:, exo_indices],
        exo_b,
        sim_run.n_cum[exo_indices],
    )

    # 2. Data-dependent Lan-DeMets misuse: check single-look Lan-DeMets threshold at every tick
    t_clipped = np.clip(t, 0.0, 1.0)
    if spending == "obf":
        cum_spend = lan_demets_obf_spend(t_clipped, alpha=alpha)
    elif spending == "pocock":
        cum_spend = lan_demets_pocock_spend(t_clipped, alpha=alpha)
    elif spending == "kim_demets":
        cum_spend = kim_demets_spend(t_clipped, alpha=alpha, rho=rho)
    else:
        raise ValueError(f"Unsupported spending function: {spending}")

    single_look_ld_b = stats.norm.isf(np.clip(cum_spend, 1e-15, alpha) / 2.0)
    # At the final look t = 1.0, if no prior look was declared, stakeholder uses z_{alpha/2}
    single_look_ld_b[-1] = float(stats.norm.isf(alpha / 2.0))
    adaptive_res = evaluate_stopping_rule(
        sim_run.z_stats, sim_run.diff_stats, single_look_ld_b, sim_run.n_cum
    )

    # 3. Always-valid mSPRT & GAVI on identical trajectories across all dashboard ticks
    msprt_res = evaluate_msprt_paths(
        sim_run.diff_stats, sim_run.se_stats, sim_run.n_cum, tau=tau, alpha=alpha, true_lift=0.0
    )
    gavi_res = evaluate_gavi_paths(
        sim_run.diff_stats,
        sim_run.se_stats,
        sim_run.n_cum,
        n_tune=float(sim_run.n_cum[-1]),
        alpha=alpha,
        true_lift=0.0,
    )

    return AdaptivePeekingResult(
        n_sims=int(n_sims),
        n_looks=len(t),
        alpha=float(alpha),
        spending=spending,
        exogenous_fwer=float(exo_res.cum_rates[-1]),
        exogenous_ci_low=float(exo_res.cum_ci_low[-1]),
        exogenous_ci_high=float(exo_res.cum_ci_high[-1]),
        adaptive_ld_fwer=float(adaptive_res.cum_rates[-1]),
        adaptive_ld_ci_low=float(adaptive_res.cum_ci_low[-1]),
        adaptive_ld_ci_high=float(adaptive_res.cum_ci_high[-1]),
        msprt_fwer=float(msprt_res.cum_rates[-1]),
        msprt_ci_low=float(msprt_res.cum_ci_low[-1]),
        msprt_ci_high=float(msprt_res.cum_ci_high[-1]),
        gavi_fwer=float(gavi_res.cum_rates[-1]),
        gavi_ci_low=float(gavi_res.cum_ci_low[-1]),
        gavi_ci_high=float(gavi_res.cum_ci_high[-1]),
    )
