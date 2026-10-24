"""Three-axis candidate prioritization (Methods: probabilistic prioritization).

Each score is converted to a percentile rank over the full dataset (all tiers, average
rank for ties, 0-100), so the cutoffs are fixed before any filtering. Candidates are then
filtered in sequence: KnownClusterBlast tier Low or None (missing = None), internal
novelty rank >= 67, MIBiG-referenced novelty rank >= 75, resistance hyperplane rank >= 75.
For PF06722 the paper reports 770 -> 541 -> 165 -> 68 -> 9.
"""

import pandas as pd

DEFAULT_THRESHOLDS = {"internal": 67.0, "reference": 75.0, "hyperplane": 75.0}
KEEP_TIERS = ("Low", "None")


def pct_rank(s: pd.Series) -> pd.Series:
    """Percentile rank (0-100) within the dataset; ties get their average rank."""
    return s.rank(pct=True, method="average") * 100


def prioritize(df: pd.DataFrame, internal_col: str = "internal_novelty_q",
               reference_col: str = "mibig_novelty_q",
               hyperplane_col: str = "arg_hyperplane_score",
               tier_col: str = "antismash_confidence",
               thresholds: dict = DEFAULT_THRESHOLDS):
    """Return (dataframe with percentile and pass/fail columns, funnel counts)."""
    out = df.copy()
    out[tier_col] = out[tier_col].astype(object).fillna("None")
    out["pct_internal"] = pct_rank(out[internal_col])
    out["pct_reference"] = pct_rank(out[reference_col])
    out["pct_hyperplane"] = pct_rank(out[hyperplane_col])

    out["pass_tier"] = out[tier_col].isin(KEEP_TIERS)
    out["pass_internal"] = out["pass_tier"] & (out["pct_internal"] >= thresholds["internal"])
    out["pass_reference"] = out["pass_internal"] & (out["pct_reference"] >= thresholds["reference"])
    out["candidate"] = out["pass_reference"] & (out["pct_hyperplane"] >= thresholds["hyperplane"])

    funnel = {"all": len(out), "low_or_none_tier": int(out["pass_tier"].sum()),
              "internal": int(out["pass_internal"].sum()),
              "reference": int(out["pass_reference"].sum()),
              "candidates": int(out["candidate"].sum()),
              "thresholds_percentile": dict(thresholds)}
    return out, funnel