"""Group sequential testing, Lan-DeMets alpha spending, mSPRT, and A/B simulation utilities."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

import numpy as np
from scipy import optimize, stats

SpendingType = Literal["obf", "pocock"]


@dataclass(frozen=True)
class SimulationRun:
    """Vectorized sequential two-proportion A/B simulation outputs."""

    z_stats: np.ndarray  # shape: (n_sims, K), pooled z-statistics
    diff_stats: np.ndarray  # shape: (n_sims, K), p_treatment - p_control
    se_stats: np.ndarray  # shape: (n_sims, K), unpooled SE of diff_stats
    n_cum: np.ndarray  # shape: (K,), cumulative sample size per arm


@dataclass(frozen=True)
class StoppingResult:
    """Evaluation metrics for a symmetric sequential stopping boundary."""

    ever_crossed: np.ndarray  # shape: (n_sims, K)
    first_cross: np.ndarray  # shape: (n_sims, K)
    first_stop_idx: np.ndarray  # shape: (n_sims,), index in [0, K-1]
    inc_counts: np.ndarray  # shape: (K,)
    cum_counts: np.ndarray  # shape: (K,)
    inc_rates: np.ndarray  # shape: (K,)
    cum_rates: np.ndarray  # shape: (K,)
    cum_ci_low: np.ndarray  # shape: (K,)
    cum_ci_high: np.ndarray  # shape: (K,)
    asn: float  # Average Sample Number per arm
    asn_fraction: float  # ASN / max_n_per_arm
    early_stop_rate: float  # fraction stopping strictly before final checkpoint
    mean_early_lift: float  # signed mean raw lift conditional on stopping early (t < 1.0)
    mean_abs_early_lift: float  # mean |raw lift| conditional on stopping early (t < 1.0)
    mean_lift_by_stop: np.ndarray  # shape: (K,), signed mean raw lift given first stop at look k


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
class AdaptivePeekingResult:
    """Comparison of exogenous Lan-DeMets, data-dependent Lan-DeMets peeking, and mSPRT."""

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


def _validate_alpha(alpha: float) -> None:
    if not (0.0 < alpha < 1.0):
        raise ValueError("alpha must lie strictly between 0 and 1.")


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
            z_fixed,
            z_fixed * 2.2,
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


def solve_lan_demets_boundaries(
    checkpoints: np.ndarray,
    alpha: float = 0.05,
    spending: SpendingType = "obf",
    abseps: float = 1e-6,
) -> tuple[np.ndarray, np.ndarray]:
    """Sequentially solve two-sided Lan-DeMets boundaries matching cumulative alpha spend.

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


def msprt_likelihood_ratio(
    diff: np.ndarray, se: np.ndarray, tau: float
) -> np.ndarray:
    """Normal-mixture SPRT likelihood ratio Lambda_t(tau^2) for Gaussian prior N(0, tau^2)."""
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
    """Monotone non-increasing always-valid p-values p_t = min(1, min_{s<=t} 1 / Lambda_s)."""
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
) -> StoppingResult:
    """Evaluate first-crossing rates, ASN, and conditional early-stop lift bias."""
    if z_stats.ndim != 2 or diff_stats.shape != z_stats.shape:
        raise ValueError("z_stats and diff_stats must be 2D arrays with identical shape.")
    n_sims, k_looks = z_stats.shape
    b = np.asarray(boundaries, dtype=float)
    n_c = np.asarray(n_cum, dtype=float)
    if b.shape != (k_looks,) or n_c.shape != (k_looks,):
        raise ValueError("boundaries and n_cum must have length equal to z_stats.shape[1].")

    crossed = np.abs(z_stats) > b[None, :]
    ever_crossed = np.maximum.accumulate(crossed, axis=1)
    prev_crossed = np.hstack([np.zeros((n_sims, 1), dtype=bool), ever_crossed[:, :-1]])
    first_cross = ever_crossed & (~prev_crossed)

    inc_counts = first_cross.sum(axis=0)
    cum_counts = ever_crossed.sum(axis=0)
    inc_rates = inc_counts / n_sims
    cum_rates = cum_counts / n_sims
    cum_se = np.sqrt(cum_rates * (1.0 - cum_rates) / n_sims)
    z_95 = float(stats.norm.isf(0.025))

    # Stop at first boundary crossing, otherwise run to final checkpoint K - 1
    first_stop_idx = np.where(ever_crossed[:, -1], np.argmax(crossed, axis=1), k_looks - 1)
    asn = float(np.mean(n_c[first_stop_idx]))
    asn_fraction = asn / float(n_c[-1])

    early_mask = ever_crossed[:, -1] & (first_stop_idx < k_looks - 1)
    early_stop_rate = float(np.mean(early_mask))
    if np.any(early_mask):
        rows = np.nonzero(early_mask)[0]
        early_diffs = diff_stats[rows, first_stop_idx[rows]]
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

    return StoppingResult(
        ever_crossed=ever_crossed,
        first_cross=first_cross,
        first_stop_idx=first_stop_idx,
        inc_counts=inc_counts,
        cum_counts=cum_counts,
        inc_rates=inc_rates,
        cum_rates=cum_rates,
        cum_ci_low=np.clip(cum_rates - z_95 * cum_se, 0.0, 1.0),
        cum_ci_high=np.clip(cum_rates + z_95 * cum_se, 0.0, 1.0),
        asn=asn,
        asn_fraction=asn_fraction,
        early_stop_rate=early_stop_rate,
        mean_early_lift=mean_early_lift,
        mean_abs_early_lift=mean_abs_early_lift,
        mean_lift_by_stop=mean_lift_by_stop,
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
    n_sims, k_looks = diff_stats.shape
    n_c = np.asarray(n_cum, dtype=float)
    if n_c.shape != (k_looks,):
        raise ValueError("n_cum must have length equal to diff_stats.shape[1].")

    p_vals = msprt_always_valid_pvalues(diff_stats, se_stats, tau=tau)
    ci_low, ci_high, half_width = msprt_confidence_sequence(
        diff_stats, se_stats, tau=tau, alpha=alpha
    )

    ever_crossed = p_vals <= alpha
    prev_crossed = np.hstack([np.zeros((n_sims, 1), dtype=bool), ever_crossed[:, :-1]])
    first_cross = ever_crossed & (~prev_crossed)

    inc_counts = first_cross.sum(axis=0)
    cum_counts = ever_crossed.sum(axis=0)
    inc_rates = inc_counts / n_sims
    cum_rates = cum_counts / n_sims
    cum_se = np.sqrt(cum_rates * (1.0 - cum_rates) / n_sims)
    z_95 = float(stats.norm.isf(0.025))

    first_stop_idx = np.where(ever_crossed[:, -1], np.argmax(ever_crossed, axis=1), k_looks - 1)
    asn = float(np.mean(n_c[first_stop_idx]))
    asn_fraction = asn / float(n_c[-1])

    early_mask = ever_crossed[:, -1] & (first_stop_idx < k_looks - 1)
    early_stop_rate = float(np.mean(early_mask))
    if np.any(early_mask):
        rows = np.nonzero(early_mask)[0]
        early_diffs = diff_stats[rows, first_stop_idx[rows]]
        mean_early_lift = float(np.mean(early_diffs))
        mean_abs_early_lift = float(np.mean(np.abs(early_diffs)))
    else:
        mean_early_lift = float("nan")
        mean_abs_early_lift = float("nan")

    # Simultaneous (time-uniform) coverage of true_lift across all K monitoring points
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
        ever_crossed=ever_crossed,
        first_cross=first_cross,
        first_stop_idx=first_stop_idx,
        inc_counts=inc_counts,
        cum_counts=cum_counts,
        inc_rates=inc_rates,
        cum_rates=cum_rates,
        cum_ci_low=np.clip(cum_rates - z_95 * cum_se, 0.0, 1.0),
        cum_ci_high=np.clip(cum_rates + z_95 * cum_se, 0.0, 1.0),
        asn=asn,
        asn_fraction=asn_fraction,
        early_stop_rate=early_stop_rate,
        mean_early_lift=mean_early_lift,
        mean_abs_early_lift=mean_abs_early_lift,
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
    seed: int = 42,
) -> AdaptivePeekingResult:
    """Demonstrate that data-dependent peeking breaks Lan-DeMets while mSPRT holds <= alpha.

    Under the adaptive peeking misuse, a stakeholder monitors the live dashboard across
    `checkpoints` and declares an "official" first Lan-DeMets interim look only if |Z_t|
    exceeds the single-interim Lan-DeMets boundary z_LD(t) = Phi^{-1}(1 - alpha*(t)/2)
    (stopping immediately if triggered, otherwise taking a single final look at t=1.0).
    Contrast this against an exogenous fixed schedule and always-valid mSPRT on identical
    simulated trajectories.
    """
    _validate_alpha(alpha)
    t = np.asarray(checkpoints, dtype=float)
    sequential_corr_matrix(t)
    if t[-1] > 1.0 + 1e-12:
        raise ValueError("checkpoints must lie in (0, 1].")

    sim = simulate_sequential_ab(
        n_sims=n_sims,
        checkpoints=t,
        total_per_arm=total_per_arm,
        p_control=p_control,
        lift=0.0,
        seed=seed,
    )

    # 1. Exogenous pre-specified Lan-DeMets schedule (single midpoint + final look)
    mid_idx = len(t) // 2 - 1
    exo_indices = np.array([mid_idx, len(t) - 1], dtype=int) if len(t) >= 2 else np.array([0])
    exo_b, _ = solve_lan_demets_boundaries(t[exo_indices], alpha=alpha, spending=spending)
    exo_res = evaluate_stopping_rule(
        sim.z_stats[:, exo_indices],
        sim.diff_stats[:, exo_indices],
        exo_b,
        sim.n_cum[exo_indices],
    )

    # 2. Data-dependent Lan-DeMets misuse: check single-look Lan-DeMets threshold at every tick
    spend_fn = lan_demets_obf_spend if spending == "obf" else lan_demets_pocock_spend
    cum_spend = spend_fn(np.clip(t, 0.0, 1.0), alpha=alpha)
    single_look_ld_b = stats.norm.isf(np.clip(cum_spend, 1e-15, alpha) / 2.0)
    # At the final look t = 1.0, if no prior look was declared, stakeholder uses z_{alpha/2}
    single_look_ld_b[-1] = float(stats.norm.isf(alpha / 2.0))
    adaptive_res = evaluate_stopping_rule(
        sim.z_stats, sim.diff_stats, single_look_ld_b, sim.n_cum
    )

    # 3. Always-valid mSPRT on identical trajectories across all dashboard ticks
    msprt_res = evaluate_msprt_paths(
        sim.diff_stats, sim.se_stats, sim.n_cum, tau=tau, alpha=alpha, true_lift=0.0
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
    )
