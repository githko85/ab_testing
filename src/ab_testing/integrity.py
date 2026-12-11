"""Experiment data integrity auditing, cleaning policies, and SRM diagnostics."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

import numpy as np
import pandas as pd
from scipy import stats

CleaningPolicy = Literal[
    "drop_misaligned_first_visit",
    "exclude_contaminated_users",
]

EXPECTED_GROUPS = ("control", "treatment")
EXPECTED_PAGES = ("old_page", "new_page")


@dataclass(frozen=True)
class IntegrityAudit:
    """Summary of raw experiment telemetry integrity and duplication structure."""

    n_rows: int
    n_cols: int
    n_unique_users: int
    n_missing_cells: int
    n_exact_duplicate_rows: int
    n_unparseable_timestamps: int
    n_invalid_groups: int
    n_invalid_pages: int
    n_invalid_outcomes: int
    n_aligned_control: int
    n_aligned_treatment: int
    n_misaligned_control: int
    n_misaligned_treatment: int
    n_misaligned_total: int
    pct_misaligned: float
    n_duplicated_users: int
    n_contaminated_users: int
    n_misaligned_with_aligned_pair: int
    n_misaligned_before_aligned: int
    n_aligned_before_misaligned: int
    n_same_group_both_pages: int
    n_switched_group_same_page: int
    n_aligned_only_dup_users: int
    n_conflicting_outcomes: int
    aligned_only_dup_user_ids: tuple[int, ...]
    ts_min: pd.Timestamp
    ts_max: pd.Timestamp
    elapsed_days: float
    n_calendar_dates: int


@dataclass(frozen=True)
class CleaningResult:
    """Cleaned experiment dataset paired with its row-retention waterfall."""

    data: pd.DataFrame
    policy: CleaningPolicy
    n_raw_rows: int
    n_after_alignment_filter: int
    n_final_rows: int
    n_removed_misaligned_or_contaminated: int
    n_removed_repeat_visits: int
    pct_raw_retained: float


@dataclass(frozen=True)
class SRMResult:
    """Two-arm Sample Ratio Mismatch chi-square goodness-of-fit test result."""

    n_control: int
    n_treatment: int
    n_total: int
    expected_control: float
    expected_treatment: float
    observed_treatment_share: float
    expected_treatment_share: float
    chi2_stat: float
    p_value: float


def alignment_mask(df: pd.DataFrame) -> pd.Series:
    """Boolean mask identifying rows where assigned group matches served landing page."""
    return (
        ((df["group"] == "control") & (df["landing_page"] == "old_page"))
        | ((df["group"] == "treatment") & (df["landing_page"] == "new_page"))
    )


def audit_assignment_integrity(df: pd.DataFrame) -> IntegrityAudit:
    """Audit schema completeness, assignment/page alignment, and duplicate user patterns."""
    parsed_ts = pd.to_datetime(df["timestamp"], errors="coerce")
    is_aligned = alignment_mask(df)
    is_misaligned = ~is_aligned

    n_aligned_control = int(((df["group"] == "control") & (df["landing_page"] == "old_page")).sum())
    n_aligned_treatment = int(
        ((df["group"] == "treatment") & (df["landing_page"] == "new_page")).sum()
    )
    n_misaligned_control = int(
        ((df["group"] == "control") & (df["landing_page"] == "new_page")).sum()
    )
    n_misaligned_treatment = int(
        ((df["group"] == "treatment") & (df["landing_page"] == "old_page")).sum()
    )
    n_misaligned_total = int(is_misaligned.sum())

    contaminated_ids = set(df.loc[is_misaligned, "user_id"].unique())
    aligned_ids = set(df.loc[is_aligned, "user_id"].unique())
    n_misaligned_with_aligned_pair = int(
        (is_misaligned & df["user_id"].isin(aligned_ids)).sum()
    )

    dup_mask = df["user_id"].duplicated(keep=False)
    dup_df = df.loc[dup_mask].assign(
        misaligned=is_misaligned.loc[dup_mask],
        ts=parsed_ts.loc[dup_mask],
    )

    if len(dup_df) > 0:
        user_patterns = dup_df.groupby("user_id").agg(
            n_groups=("group", "nunique"),
            n_pages=("landing_page", "nunique"),
            misaligned_rows=("misaligned", "sum"),
            n_outcomes=("converted", "nunique"),
        )
        n_duplicated_users = int(len(user_patterns))
        n_same_group_both_pages = int(
            ((user_patterns["n_groups"] == 1) & (user_patterns["n_pages"] == 2)).sum()
        )
        n_switched_group_same_page = int(
            ((user_patterns["n_groups"] == 2) & (user_patterns["n_pages"] == 1)).sum()
        )
        aligned_only_ids = tuple(
            int(uid)
            for uid in user_patterns.index[user_patterns["misaligned_rows"] == 0].tolist()
        )
        n_conflicting_outcomes = int(
            ((user_patterns["misaligned_rows"] > 0) & (user_patterns["n_outcomes"] > 1)).sum()
        )

        # Temporal ordering for contaminated users who have both aligned and misaligned rows
        paired_ids = contaminated_ids & aligned_ids
        if paired_ids:
            paired_df = dup_df.loc[dup_df["user_id"].isin(paired_ids)]
            first_mis = paired_df.loc[paired_df["misaligned"]].groupby("user_id")["ts"].min()
            first_aln = paired_df.loc[~paired_df["misaligned"]].groupby("user_id")["ts"].min()
            n_misaligned_before_aligned = int((first_mis < first_aln).sum())
            n_aligned_before_misaligned = int((first_aln <= first_mis).sum())
        else:
            n_misaligned_before_aligned = 0
            n_aligned_before_misaligned = 0
    else:
        n_duplicated_users = 0
        n_same_group_both_pages = 0
        n_switched_group_same_page = 0
        aligned_only_ids = ()
        n_conflicting_outcomes = 0
        n_misaligned_before_aligned = 0
        n_aligned_before_misaligned = 0

    ts_min = parsed_ts.min()
    ts_max = parsed_ts.max()
    elapsed_days = float((ts_max - ts_min).total_seconds() / 86_400.0)
    n_calendar_dates = int(parsed_ts.dt.floor("D").nunique())

    return IntegrityAudit(
        n_rows=int(len(df)),
        n_cols=int(df.shape[1]),
        n_unique_users=int(df["user_id"].nunique()),
        n_missing_cells=int(df.isna().sum().sum()),
        n_exact_duplicate_rows=int(df.duplicated().sum()),
        n_unparseable_timestamps=int(parsed_ts.isna().sum()),
        n_invalid_groups=int((~df["group"].isin(EXPECTED_GROUPS)).sum()),
        n_invalid_pages=int((~df["landing_page"].isin(EXPECTED_PAGES)).sum()),
        n_invalid_outcomes=int((~df["converted"].isin([0, 1])).sum()),
        n_aligned_control=n_aligned_control,
        n_aligned_treatment=n_aligned_treatment,
        n_misaligned_control=n_misaligned_control,
        n_misaligned_treatment=n_misaligned_treatment,
        n_misaligned_total=n_misaligned_total,
        pct_misaligned=float(n_misaligned_total / len(df) * 100.0) if len(df) > 0 else 0.0,
        n_duplicated_users=n_duplicated_users,
        n_contaminated_users=int(len(contaminated_ids)),
        n_misaligned_with_aligned_pair=n_misaligned_with_aligned_pair,
        n_misaligned_before_aligned=n_misaligned_before_aligned,
        n_aligned_before_misaligned=n_aligned_before_misaligned,
        n_same_group_both_pages=n_same_group_both_pages,
        n_switched_group_same_page=n_switched_group_same_page,
        n_aligned_only_dup_users=len(aligned_only_ids),
        n_conflicting_outcomes=n_conflicting_outcomes,
        aligned_only_dup_user_ids=aligned_only_ids,
        ts_min=ts_min,
        ts_max=ts_max,
        elapsed_days=elapsed_days,
        n_calendar_dates=n_calendar_dates,
    )


def clean_experiment_data(
    df: pd.DataFrame,
    policy: CleaningPolicy = "drop_misaligned_first_visit",
) -> CleaningResult:
    """Clean raw experiment logs into one valid, independent row per user_id.

    Policies:
    - ``drop_misaligned_first_visit``: Drop rows with mismatched (group, landing_page),
      then keep the chronologically earliest remaining visit per user_id.
    - ``exclude_contaminated_users``: Exclude every user_id that ever logged a misaligned
      record (removing dual-exposed / group-switched units entirely), then keep the
      chronologically earliest visit for any remaining aligned repeat users.
    """
    if policy not in ("drop_misaligned_first_visit", "exclude_contaminated_users"):
        raise ValueError(f"Unsupported cleaning policy: {policy}")

    working = df.copy()
    working["ts"] = pd.to_datetime(working["timestamp"], errors="coerce")
    valid_domain = (
        working["user_id"].notna()
        & working["ts"].notna()
        & working["group"].isin(EXPECTED_GROUPS)
        & working["landing_page"].isin(EXPECTED_PAGES)
        & working["converted"].isin([0, 1])
    )
    working = working.loc[valid_domain].copy()
    is_aligned = alignment_mask(working)

    if policy == "drop_misaligned_first_visit":
        filtered = working.loc[is_aligned].copy()
    else:
        contaminated_ids = working.loc[~is_aligned, "user_id"].unique()
        filtered = working.loc[~working["user_id"].isin(contaminated_ids)].copy()

    n_after_alignment = int(len(filtered))
    cleaned = (
        filtered.sort_values("ts", ascending=True, kind="mergesort")
        .drop_duplicates(subset="user_id", keep="first")
        .reset_index(drop=True)
    )

    n_raw = int(len(df))
    n_final = int(len(cleaned))
    return CleaningResult(
        data=cleaned,
        policy=policy,
        n_raw_rows=n_raw,
        n_after_alignment_filter=n_after_alignment,
        n_final_rows=n_final,
        n_removed_misaligned_or_contaminated=n_raw - n_after_alignment,
        n_removed_repeat_visits=n_after_alignment - n_final,
        pct_raw_retained=float(n_final / n_raw * 100.0) if n_raw > 0 else 0.0,
    )


def srm_chi_square_test(
    n_control: int,
    n_treatment: int,
    expected_treatment_share: float = 0.5,
) -> SRMResult:
    """Run a two-arm Sample Ratio Mismatch chi-square goodness-of-fit test."""
    if n_control < 0 or n_treatment < 0 or (n_control + n_treatment) == 0:
        raise ValueError("Arm counts must be non-negative with positive total.")
    if not (0.0 < expected_treatment_share < 1.0):
        raise ValueError("expected_treatment_share must be strictly between 0 and 1.")

    n_total = int(n_control + n_treatment)
    expected_treatment = float(n_total * expected_treatment_share)
    expected_control = float(n_total * (1.0 - expected_treatment_share))

    chi2_stat, p_value = stats.chisquare(
        f_obs=[n_control, n_treatment],
        f_exp=[expected_control, expected_treatment],
    )
    return SRMResult(
        n_control=int(n_control),
        n_treatment=int(n_treatment),
        n_total=n_total,
        expected_control=expected_control,
        expected_treatment=expected_treatment,
        observed_treatment_share=float(n_treatment / n_total),
        expected_treatment_share=float(expected_treatment_share),
        chi2_stat=float(chi2_stat),
        p_value=float(p_value),
    )


def daily_integrity_summary(df: pd.DataFrame) -> pd.DataFrame:
    """Aggregate daily raw traffic, arm balance, misalignment rate, and conversion rate."""
    parsed_ts = pd.to_datetime(df["timestamp"], errors="coerce")
    valid_mask = parsed_ts.notna()
    working = df.loc[valid_mask].assign(
        date=parsed_ts.loc[valid_mask].dt.floor("D"),
        misaligned=~alignment_mask(df.loc[valid_mask]),
    )
    daily = (
        working.groupby("date", as_index=False)
        .agg(
            total_rows=("user_id", "size"),
            control_rows=("group", lambda s: int((s == "control").sum())),
            treatment_rows=("group", lambda s: int((s == "treatment").sum())),
            misaligned_rows=("misaligned", "sum"),
            raw_conv_rate=("converted", "mean"),
        )
        .sort_values("date")
        .reset_index(drop=True)
    )
    daily["misaligned_pct"] = daily["misaligned_rows"] / daily["total_rows"] * 100.0
    daily["treatment_share_pct"] = daily["treatment_rows"] / daily["total_rows"] * 100.0
    return daily


def daily_srm_and_stability(
    cleaned_df: pd.DataFrame,
    expected_treatment_share: float = 0.5,
    alpha: float = 0.01,
) -> pd.DataFrame:
    """Compute daily SRM chi-square p-values with Benjamini-Hochberg FDR and conversion lift."""
    if not (0.0 < expected_treatment_share < 1.0):
        raise ValueError("expected_treatment_share must lie strictly between 0 and 1.")
    if not (0.0 < alpha < 1.0):
        raise ValueError("alpha must lie strictly between 0 and 1.")

    ts_col = cleaned_df["ts"] if "ts" in cleaned_df.columns else pd.to_datetime(
        cleaned_df["timestamp"], errors="coerce"
    )
    valid = ts_col.notna()
    working = cleaned_df.loc[valid].assign(date=ts_col.loc[valid].dt.floor("D"))

    rows = []
    for dt, grp in working.groupby("date", sort=True):
        ctrl = grp.loc[grp["group"] == "control", "converted"]
        trt = grp.loc[grp["group"] == "treatment", "converted"]
        n_c, n_t = int(len(ctrl)), int(len(trt))
        n_tot = n_c + n_t
        if n_tot == 0:
            continue
        srm = srm_chi_square_test(n_c, n_t, expected_treatment_share=expected_treatment_share)
        p_c = float(ctrl.mean()) if n_c > 0 else np.nan
        p_t = float(trt.mean()) if n_t > 0 else np.nan
        diff_abs = p_t - p_c
        rel_lift = diff_abs / p_c if (p_c > 0.0 and not np.isnan(p_c)) else np.nan
        se_diff = (
            float(np.sqrt(p_c * (1.0 - p_c) / n_c + p_t * (1.0 - p_t) / n_t))
            if (n_c > 0 and n_t > 0)
            else np.nan
        )
        rows.append(
            {
                "date": dt,
                "n_control": n_c,
                "n_treatment": n_t,
                "n_total": n_tot,
                "treatment_share_pct": srm.observed_treatment_share * 100.0,
                "p_control": p_c,
                "p_treatment": p_t,
                "diff_abs": diff_abs,
                "rel_lift": rel_lift,
                "se_diff": se_diff,
                "srm_chi2": srm.chi2_stat,
                "srm_p_value": srm.p_value,
            }
        )

    out = pd.DataFrame(rows)
    if len(out) == 0:
        return out

    q_vals = stats.false_discovery_control(out["srm_p_value"].to_numpy(dtype=float), method="bh")
    out["srm_q_value_bh"] = q_vals
    out["srm_alert_bh"] = out["srm_q_value_bh"] < alpha
    median_vol = float(out["n_total"].median())
    out["is_partial_day"] = out["n_total"] < (0.5 * median_vol)
    return out
