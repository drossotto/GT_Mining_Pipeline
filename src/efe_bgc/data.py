"""BiG-SLiCE feature matrix -> long-form table used for training and scoring.

The long table has one row per (BGC, domain) pair, including absences (value 0), with
columns bgc_id, domain, value, bgc_idx, domain_idx. BGCs and domains are indexed in
sorted order. For scoring against a reference model, a query matrix is indexed with the
reference model's domain map, so domain_idx always refers to the reference vocabulary.
"""

import json
from pathlib import Path

import pandas as pd

from .model import STATE_VALUES, VALUE_TO_CLASS


def read_matrix(path) -> pd.DataFrame:
    """Read a BiG-SLiCE BGC x domain TSV (first column = BGC id) and check its values."""
    df = pd.read_csv(path, sep="\t", index_col=0)
    df.index = df.index.astype(str)
    bad = set(pd.unique(df.values.ravel())) - set(STATE_VALUES)
    if bad:
        raise ValueError(f"{path}: values other than {STATE_VALUES}: {sorted(bad)[:10]}")
    return df.astype(int).copy()


def to_long(matrix: pd.DataFrame, domain_to_idx: dict | None = None):
    """Melt a wide matrix to the long table.

    If domain_to_idx is given (a reference model's map), domains are indexed with it and
    domains absent from the reference are dropped; otherwise a new sorted map is built.
    Returns (long_df, bgc_to_idx, domain_to_idx).
    """
    long_df = (
        matrix.rename_axis("bgc_id").reset_index()
        .melt(id_vars="bgc_id", var_name="domain", value_name="value")
    )
    long_df["bgc_id"] = long_df["bgc_id"].astype(str)
    long_df["domain"] = long_df["domain"].astype(str)

    bgc_to_idx = {b: i for i, b in enumerate(sorted(long_df["bgc_id"].unique()))}
    if domain_to_idx is None:
        domain_to_idx = {d: i for i, d in enumerate(sorted(long_df["domain"].unique()))}
    else:
        long_df = long_df[long_df["domain"].isin(domain_to_idx)]

    long_df["bgc_idx"] = long_df["bgc_id"].map(bgc_to_idx).astype(int)
    long_df["domain_idx"] = long_df["domain"].map(domain_to_idx).astype(int)
    return long_df.reset_index(drop=True), bgc_to_idx, domain_to_idx


def region_key(bgc_id: str) -> str:
    """Short ID for joining tables.

    BiG-SLiCE names each BGC by its GenBank file path plus a contig-edge flag, e.g.
    'resources/PF06722/bigslice/dataset/CP003788.1/CP003788.1.region009.gbk:1'. Model
    indices keep those full names (so their sorted order matches the deposited models);
    tables supplied from outside (labels, tiers) are joined on the short form,
    'CP003788.1.region009' or 'BGC0000001'.
    """
    name = str(bgc_id)
    if ":" in name and name.rsplit(":", 1)[1].isdigit():
        name = name.rsplit(":", 1)[0]
    name = name.replace("\\", "/").rsplit("/", 1)[-1]
    return name[:-4] if name.endswith(".gbk") else name


def observed_only(long_df: pd.DataFrame) -> pd.DataFrame:
    """Rows with a detected domain (value != 0), with class_idx added."""
    obs = long_df[long_df["value"] != 0].copy()
    obs["class_idx"] = obs["value"].map(VALUE_TO_CLASS).astype(int)
    return obs.reset_index(drop=True)


def save_prepared(out_dir, long_df, bgc_to_idx, domain_to_idx) -> None:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    long_df.to_csv(out_dir / "efe_long_df.tsv", sep="\t", index=False)
    (out_dir / "bgc_to_idx.json").write_text(json.dumps(bgc_to_idx))
    (out_dir / "domain_to_idx.json").write_text(json.dumps(domain_to_idx))


def load_prepared(prep_dir):
    prep_dir = Path(prep_dir)
    long_df = pd.read_csv(prep_dir / "efe_long_df.tsv", sep="\t",
                          dtype={"bgc_id": str, "domain": str})
    bgc_to_idx = json.loads((prep_dir / "bgc_to_idx.json").read_text())
    domain_to_idx = json.loads((prep_dir / "domain_to_idx.json").read_text())
    return long_df, bgc_to_idx, domain_to_idx
