"""Group sequential testing boundaries and Monte Carlo A/B simulation utilities."""

from __future__ import annotations

from dataclasses import dataclass
import numpy as np
from scipy import optimize, stats


@dataclass(frozen=True)
class SimulationRun:
    """Vectorized sequential two-proportion A/B simulation outputs."""

    z_stats: np.ndarray  # shape: (n_sims, K)
    diff_stats: np.ndarray  # shape: (n_sims, K), p_treatment - p_control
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
    mean_early_lift: float  # mean raw observed lift conditional on stopping early (t < 1.0)
    mean_lift_by_stop: np.ndarray  # shape: (K,), mean raw lift given first stop at look k


def sequential_corr_matrix(checkpoints: np.ndarray) -> np.ndarray:
    """Canonical sequential correlation matrix Corr(Z_j, Z_k) = sqrt(t_j / t_k)."""
    t = np.asarray(checkpoints, dtype=float)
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
    if len(b) == 1:
        return float(2.0 * stats.norm.sf(b[0]))
    cov = sequential_corr_matrix(t[: len(b)])
    return float(
        1.0
        - stats.multivariate_normal.cdf(
            b, cov=cov, lower_limit=-b, rng=0, abseps=abseps
        )
    )


def mvn_cumulative_and_incremental(
    boundaries: np.ndarray, checkpoints: np.ndarray, abseps: float = 1e-6
) -> tuple[np.ndarray, np.ndarray]:
    """Asymptotic MVN cumulative and incremental crossing probabilities at each look."""
    b = np.asarray(boundaries, dtype=float)
    t = np.asarray(checkpoints, dtype=float)
    cum = np.array(
        [mvn_fwer(b[:k], t[:k], abseps=abseps) for k in range(1, len(b) + 1)],
        dtype=float,
    )
    inc = np.diff(cum, prepend=0.0)
    return cum, inc


def solve_obf_boundaries(
    checkpoints: np.ndarray, alpha: float = 0.05, abseps: float = 1e-6
) -> tuple[float, np.ndarray]:
    """Solve O'Brien-Fleming boundaries c_k = C_OBF / sqrt(t_k) for pre-specified checkpoints."""
    t = np.asarray(checkpoints, dtype=float)
    z_fixed = float(stats.norm.isf(alpha / 2.0))
    c_obf = float(
        optimize.brentq(
            lambda c: mvn_fwer(c / np.sqrt(t), t, abseps=abseps) - alpha,
            z_fixed * 0.95,
            z_fixed * 1.40,
            xtol=1e-5,
        )
    )
    return c_obf, c_obf / np.sqrt(t)


def solve_pocock_boundaries(
    checkpoints: np.ndarray, alpha: float = 0.05, abseps: float = 1e-6
) -> tuple[float, np.ndarray]:
    """Solve constant Pocock boundaries c_k = C_Pocock for pre-specified checkpoints."""
    t = np.asarray(checkpoints, dtype=float)
    z_fixed = float(stats.norm.isf(alpha / 2.0))
    c_poc = float(
        optimize.brentq(
            lambda c: mvn_fwer(np.full(len(t), c), t, abseps=abseps) - alpha,
            z_fixed,
            z_fixed * 2.0,
            xtol=1e-5,
        )
    )
    return c_poc, np.full(len(t), c_poc)


def simulate_sequential_ab(
    n_sims: int,
    checkpoints: np.ndarray,
    total_per_arm: int,
    p_control: float,
    lift: float = 0.0,
    seed: int = 42,
) -> SimulationRun:
    """Simulate vectorized two-arm binomial A/B tests evaluated at sequential checkpoints."""
    t = np.asarray(checkpoints, dtype=float)
    n_cum = np.round(t * total_per_arm).astype(int)
    n_batch = np.diff(n_cum, prepend=0)
    if np.any(n_batch <= 0):
        raise ValueError("Each checkpoint must add at least one user per arm.")

    p_treat = p_control + lift
    rng = np.random.default_rng(seed)

    ctrl_batches = rng.binomial(n=n_batch[None, :], p=p_control, size=(n_sims, len(t)))
    trt_batches = rng.binomial(n=n_batch[None, :], p=p_treat, size=(n_sims, len(t)))

    ctrl_cum = np.cumsum(ctrl_batches, axis=1)
    trt_cum = np.cumsum(trt_batches, axis=1)

    p_c = ctrl_cum / n_cum[None, :]
    p_t = trt_cum / n_cum[None, :]
    diff_stats = p_t - p_c

    p_pool = (ctrl_cum + trt_cum) / (2.0 * n_cum[None, :])
    se = np.sqrt(p_pool * (1.0 - p_pool) * (2.0 / n_cum[None, :]))
    z_stats = diff_stats / se

    return SimulationRun(z_stats=z_stats, diff_stats=diff_stats, n_cum=n_cum)


def evaluate_stopping_rule(
    z_stats: np.ndarray,
    diff_stats: np.ndarray,
    boundaries: np.ndarray,
    n_cum: np.ndarray,
) -> StoppingResult:
    """Evaluate first-crossing rates, ASN, and conditional early-stop lift bias."""
    n_sims, k_looks = z_stats.shape
    b = np.asarray(boundaries, dtype=float)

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
    asn = float(np.mean(n_cum[first_stop_idx]))
    asn_fraction = asn / float(n_cum[-1])

    early_mask = ever_crossed[:, -1] & (first_stop_idx < k_looks - 1)
    early_stop_rate = float(np.mean(early_mask))
    if np.any(early_mask):
        rows = np.nonzero(early_mask)[0]
        mean_early_lift = float(np.mean(diff_stats[rows, first_stop_idx[rows]]))
    else:
        mean_early_lift = float("nan")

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
        mean_lift_by_stop=mean_lift_by_stop,
    )
