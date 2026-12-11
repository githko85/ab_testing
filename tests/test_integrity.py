"""Unit and dataset-invariant tests for ab_testing.integrity."""

from pathlib import Path

import pandas as pd
import pytest
from scipy import stats

from ab_testing.integrity import (
    alignment_mask,
    audit_assignment_integrity,
    clean_experiment_data,
    daily_integrity_summary,
    daily_srm_and_stability,
    srm_chi_square_test,
)

DATA_PATH = Path(__file__).resolve().parents[1] / "01_webpage_conversion_test" / "ab_data.csv" / "ab_data.csv"


def _synthetic_raw_df() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "user_id": [1, 2, 2, 3, 3, 4, 4, 5],
            "timestamp": [
                "2024-01-01 10:00:00",
                "2024-01-01 11:00:00",
                "2024-01-02 11:00:00",
                "2024-01-01 12:00:00",
                "2024-01-02 12:00:00",
                "2024-01-01 13:00:00",
                "2024-01-03 13:00:00",
                "2024-01-02 14:00:00",
            ],
            "group": [
                "control",
                "control",
                "control",
                "treatment",
                "control",
                "treatment",
                "treatment",
                "treatment",
            ],
            "landing_page": [
                "old_page",
                "new_page",  # misaligned (user 2: same group, both pages)
                "old_page",
                "old_page",  # misaligned (user 3: switched group, same page)
                "old_page",
                "new_page",  # aligned repeat user (user 4: keep first visit)
                "new_page",
                "new_page",
            ],
            "converted": [0, 1, 0, 0, 1, 1, 0, 0],
        }
    )


def test_audit_and_cleaning_policies_on_synthetic_data() -> None:
    """Verify integrity audit counts and both cleaning policies on synthetic logs."""
    raw = _synthetic_raw_df()
    audit = audit_assignment_integrity(raw)

    assert audit.n_rows == 8
    assert audit.n_unique_users == 5
    assert audit.n_misaligned_total == 2
    assert audit.n_contaminated_users == 2
    assert audit.n_misaligned_with_aligned_pair == 2
    assert audit.n_misaligned_before_aligned == 2
    assert audit.n_aligned_before_misaligned == 0
    assert audit.n_same_group_both_pages == 1
    assert audit.n_switched_group_same_page == 1
    assert audit.n_aligned_only_dup_users == 1
    assert audit.aligned_only_dup_user_ids == (4,)
    assert audit.n_conflicting_outcomes == 2

    primary = clean_experiment_data(raw, policy="drop_misaligned_first_visit")
    assert primary.n_final_rows == 5
    assert primary.data["user_id"].is_unique
    assert alignment_mask(primary.data).all()
    # User 4 keeps the earliest (2024-01-01, converted=1) record
    assert int(primary.data.loc[primary.data["user_id"] == 4, "converted"].iloc[0]) == 1

    strict = clean_experiment_data(raw, policy="exclude_contaminated_users")
    assert strict.n_final_rows == 3
    assert set(strict.data["user_id"]) == {1, 4, 5}
    assert strict.data["user_id"].is_unique
    assert alignment_mask(strict.data).all()


def test_srm_chi_square_matches_scipy() -> None:
    """SRM chi-square statistic and p-value match scipy.stats.chisquare."""
    res = srm_chi_square_test(145_274, 145_310, expected_treatment_share=0.5)
    chi2_ref, p_ref = stats.chisquare([145_274, 145_310], [145_292.0, 145_292.0])
    assert res.chi2_stat == pytest.approx(float(chi2_ref), abs=1e-12)
    assert res.p_value == pytest.approx(float(p_ref), abs=1e-12)
    assert res.p_value > 0.01

    # Severe imbalance triggers SRM
    imbalanced = srm_chi_square_test(52_000, 48_000)
    assert imbalanced.p_value < 1e-6


def test_webpage_dataset_integrity_invariants() -> None:
    """Verify cleaning and SRM invariants on the landing-page experiment export."""
    raw = pd.read_csv(DATA_PATH)
    audit = audit_assignment_integrity(raw)

    assert audit.n_missing_cells == 0
    assert audit.n_exact_duplicate_rows == 0
    assert audit.n_unparseable_timestamps == 0
    assert audit.n_invalid_groups == 0
    assert audit.n_invalid_pages == 0
    assert audit.n_invalid_outcomes == 0
    assert audit.n_misaligned_total == 3_893
    assert audit.n_contaminated_users == 3_893
    assert audit.n_misaligned_with_aligned_pair == 3_893
    assert audit.n_misaligned_before_aligned + audit.n_aligned_before_misaligned == 3_893
    assert audit.n_aligned_only_dup_users == 1

    primary = clean_experiment_data(raw, policy="drop_misaligned_first_visit")
    assert primary.data["user_id"].is_unique
    assert alignment_mask(primary.data).all()
    assert primary.n_final_rows == audit.n_unique_users

    strict = clean_experiment_data(raw, policy="exclude_contaminated_users")
    assert strict.data["user_id"].is_unique
    assert alignment_mask(strict.data).all()
    assert strict.n_final_rows == audit.n_unique_users - audit.n_contaminated_users

    counts = primary.data["group"].value_counts()
    srm = srm_chi_square_test(int(counts["control"]), int(counts["treatment"]))
    assert srm.p_value > 0.05

    daily = daily_integrity_summary(raw)
    assert len(daily) == audit.n_calendar_dates
    assert (daily["misaligned_rows"] > 0).all()

    daily_srm = daily_srm_and_stability(primary.data, alpha=0.01)
    assert len(daily_srm) == audit.n_calendar_dates
    assert not daily_srm["srm_alert_bh"].any()


def test_daily_srm_bh_fdr_and_timestamp_coercion() -> None:
    """daily_srm_and_stability catches an injected single-day SRM breach under BH-FDR."""
    rows = []
    uid = 1
    for day in range(1, 6):
        n_c = 1_000
        n_t = 1_300 if day == 3 else 1_000
        ts = f"2024-01-0{day} 12:00:00"
        for _ in range(n_c):
            rows.append((uid, ts, "control", "old_page", 0))
            uid += 1
        for _ in range(n_t):
            rows.append((uid, ts, "treatment", "new_page", 0))
            uid += 1
    # Add one corrupted timestamp row to verify coerce handling
    rows.append((uid, "not-a-timestamp", "control", "old_page", 0))
    df = pd.DataFrame(rows, columns=["user_id", "timestamp", "group", "landing_page", "converted"])

    summary = daily_integrity_summary(df)
    assert len(summary) == 5

    srm_df = daily_srm_and_stability(df, alpha=0.01)
    assert len(srm_df) == 5
    alerts = srm_df.loc[srm_df["srm_alert_bh"], "date"].dt.day.tolist()
    assert alerts == [3]
