"""`efe-bgc` command line.

Typical run for one family against MIBiG (see workflow/rules/efe.smk):

  efe-bgc prepare   --matrix mibig_bigslice_features.tsv --out mibig/prep
  efe-bgc train     --prepared mibig/prep --out mibig/model
  efe-bgc prepare   --matrix PF06722_bigslice_features.tsv --out PF06722/prep \
                    --reference-domain-map mibig/prep/domain_to_idx.json
  efe-bgc train     --prepared PF06722/prep --out PF06722/model
  efe-bgc score-internal  --prepared PF06722/prep --model PF06722/model --out internal.tsv
  efe-bgc score-reference --query-prepared PF06722/prep --reference-prepared mibig/prep \
                    --reference-model mibig/model --exclude BGC0002977 --out reference.tsv
  efe-bgc infer-joint --query-prepared PF06722/prep --reference-prepared mibig/prep \
                    --reference-model mibig/model --out joint_contexts.tsv
  efe-bgc embeddings --prepared PF06722/prep --model PF06722/model --out contexts.tsv
  efe-bgc hyperplane --embeddings contexts.tsv --labels arg_labels.tsv --out arg.tsv
  efe-bgc prioritize --internal internal.tsv --reference reference.tsv \
                    --hyperplane arg.tsv --tiers tiers.tsv --out candidates.tsv
"""

import json
from pathlib import Path
from typing import List, Optional

import numpy as np
import pandas as pd
import typer

from . import data, density, hyperplane, prioritize as prio, projection, scoring, train
from .model import load_model

app = typer.Typer(no_args_is_help=True, add_completion=False,
                  help="Categorical exponential-family embeddings for BGC novelty scoring.")


def _device(device: Optional[str]) -> str:
    import torch
    return device or ("cuda" if torch.cuda.is_available() else "cpu")


def _load(prepared: Path, model_dir: Path, embedding_dim: int, device: str):
    long_df, bgc_to_idx, domain_to_idx = data.load_prepared(prepared)
    model = load_model(Path(model_dir) / "efe_model.pt", len(bgc_to_idx),
                       len(domain_to_idx), embedding_dim, device)
    return long_df, bgc_to_idx, domain_to_idx, model


def _with_ids(df: pd.DataFrame, bgc_to_idx: dict) -> pd.DataFrame:
    idx_to_bgc = {v: k for k, v in bgc_to_idx.items()}
    df.insert(0, "bgc_id", df["bgc_idx"].map(idx_to_bgc))
    return df


def _read_keep(path: Optional[Path]) -> Optional[set]:
    """Region IDs to keep (one per line), or None to keep everything."""
    if path is None:
        return None
    return {data.region_key(l.strip()) for l in Path(path).read_text().splitlines() if l.strip()}


def _write(df: pd.DataFrame, path: Path) -> None:
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False)


@app.command()
def prepare(matrix: Path = typer.Option(..., help="BiG-SLiCE BGC x domain TSV"),
            out: Path = typer.Option(..., help="Output folder"),
            reference_domain_map: Optional[Path] = typer.Option(
                None, help="domain_to_idx.json of a reference model, for query sets"),
            keep: Optional[Path] = typer.Option(
                None, help="Region IDs to keep, one per line (e.g. a family's training regions)")):
    """Convert a feature matrix to the long-form table and index maps."""
    dmap = json.loads(reference_domain_map.read_text()) if reference_domain_map else None
    matrix_df = data.read_matrix(matrix)
    kept = _read_keep(keep)
    if kept is not None:
        keys = matrix_df.index.map(data.region_key)
        missing = kept - set(keys)
        if missing:
            raise typer.BadParameter(f"{len(missing)} regions in {keep} are not in the "
                                     f"matrix, e.g. {sorted(missing)[:3]}")
        matrix_df = matrix_df[keys.isin(kept)]
        typer.echo(f"kept {len(matrix_df)} BGCs listed in {keep}")
    long_df, bgc_to_idx, domain_to_idx = data.to_long(matrix_df, dmap)
    data.save_prepared(out, long_df, bgc_to_idx, domain_to_idx)
    typer.echo(f"{len(bgc_to_idx)} BGCs x {len(domain_to_idx)} domains -> {out}")


@app.command("train")
def train_cmd(prepared: Path = typer.Option(...), out: Path = typer.Option(...),
              embedding_dim: int = 64, batch_size: int = 1024, epochs: int = 30,
              learning_rate: float = 1e-3, seed: int = 42,
              device: Optional[str] = None):
    """Train an EFE model on a prepared dataset."""
    long_df, bgc_to_idx, domain_to_idx = data.load_prepared(prepared)
    settings = dict(embedding_dim=embedding_dim, batch_size=batch_size, epochs=epochs,
                    learning_rate=learning_rate, seed=seed,
                    num_bgcs=len(bgc_to_idx), num_domains=len(domain_to_idx))
    model, history = train.train_efe(long_df, len(bgc_to_idx), len(domain_to_idx),
                                     embedding_dim, batch_size, epochs, learning_rate,
                                     seed, _device(device), log=typer.echo)
    train.save_trained(out, model, history, settings)


@app.command("score-internal")
def score_internal(prepared: Path = typer.Option(...), model: Path = typer.Option(...),
                   out: Path = typer.Option(...),
                   exclude: List[str] = typer.Option([], help="BGC ids to drop"),
                   rank_regions: Optional[Path] = typer.Option(
                       None, help="Region IDs that define the size bins and quantile ranks "
                                  "(e.g. the dereplicated regions); default: all BGCs"),
                   embedding_dim: int = 64, device: Optional[str] = None):
    """Novelty of each BGC relative to its own dataset (trained context vectors).

    The model and the marginal baseline use every BGC in the prepared set; with
    --rank-regions, the size bins and quantile ranks are defined on that subset only.
    """
    dev = _device(device)
    long_df, bgc_to_idx, domain_to_idx, m = _load(prepared, model, embedding_dim, dev)
    long_df, _ = scoring.exclude_bgcs(long_df, bgc_to_idx, exclude)
    obs = data.observed_only(long_df)
    scores = scoring.score_trained_contexts(m, obs, device=dev)
    base = scoring.marginal_nll(obs, scoring.marginal_table(long_df, len(domain_to_idx)))
    ranked = _read_keep(rank_regions)
    if ranked is None:
        edges = scoring.size_bin_edges(scores["n_terms"].to_numpy())
        result = scoring.finish_scores(scores, base, None, edges)
    else:
        idx_to_key = {i: data.region_key(b) for b, i in bgc_to_idx.items()}
        in_ref = scores["bgc_idx"].map(idx_to_key).isin(ranked)
        missing = ranked - set(scores.loc[in_ref, "bgc_idx"].map(idx_to_key))
        if missing:
            raise typer.BadParameter(f"{len(missing)} regions in {rank_regions} have no "
                                     f"score, e.g. {sorted(missing)[:3]}")
        edges = scoring.size_bin_edges(scores.loc[in_ref, "n_terms"].to_numpy())
        ref = scoring.finish_scores(scores[in_ref], base, None, edges)
        result = scoring.finish_scores(scores, base, ref, edges)
        typer.echo(f"size bins and ranks defined on {int(in_ref.sum())} regions")
    _write(_with_ids(result, bgc_to_idx), out)


@app.command("score-reference")
def score_reference(query_prepared: Path = typer.Option(...),
                    reference_prepared: Path = typer.Option(...),
                    reference_model: Path = typer.Option(...),
                    out: Path = typer.Option(..., help="Query scores TSV"),
                    contexts_out: Optional[Path] = typer.Option(
                        None, help="Inferred query context vectors TSV"),
                    reference_out: Optional[Path] = typer.Option(
                        None, help="Reference BGCs' own scores TSV"),
                    exclude: List[str] = typer.Option(
                        [], help="Reference BGC ids to drop (e.g. BGC0002977)"),
                    n_steps: int = 300, lr: float = 1e-2, embedding_dim: int = 64,
                    device: Optional[str] = None):
    """Novelty of query BGCs relative to a reference model (e.g. MIBiG)."""
    dev = _device(device)
    ref_long, ref_bgcs, ref_domains, m = _load(reference_prepared, reference_model,
                                                embedding_dim, dev)
    ref_long, dropped = scoring.exclude_bgcs(ref_long, ref_bgcs, exclude)
    if exclude:
        typer.echo(f"excluded reference BGC indices: {dropped}")
    ref_obs = data.observed_only(ref_long)
    P = scoring.marginal_table(ref_long, len(ref_domains))
    ref_scores = scoring.score_trained_contexts(m, ref_obs, device=dev)
    edges = scoring.size_bin_edges(ref_scores["n_terms"].to_numpy())
    ref_scores = scoring.finish_scores(ref_scores, scoring.marginal_nll(ref_obs, P),
                                       None, edges)

    q_long, q_bgcs, q_domains = data.load_prepared(query_prepared)
    if q_domains != ref_domains:
        raise typer.BadParameter("query was not prepared with the reference domain map "
                                 "(use prepare --reference-domain-map)")
    q_obs = data.observed_only(q_long)
    q_scores, contexts = scoring.score_inferred_contexts(m, q_obs, n_steps, lr, dev)
    q_scores = scoring.finish_scores(q_scores, scoring.marginal_nll(q_obs, P),
                                     ref_scores, edges)
    _write(_with_ids(q_scores, q_bgcs), out)
    if contexts_out:
        idx_to_bgc = {v: k for k, v in q_bgcs.items()}
        contexts.index = contexts.index.map(idx_to_bgc)
        contexts.rename_axis("bgc_id").to_csv(contexts_out, sep="\t")
    if reference_out:
        _write(_with_ids(ref_scores, ref_bgcs), reference_out)


@app.command("infer-joint")
def infer_joint(query_prepared: Path = typer.Option(...),
                reference_prepared: Path = typer.Option(...),
                reference_model: Path = typer.Option(...),
                out: Path = typer.Option(..., help="Jointly inferred context vectors TSV"),
                keep: Optional[Path] = typer.Option(
                    None, help="Region IDs to infer (e.g. the dereplicated regions)"),
                n_steps: int = 2000, lr: float = 1e-2, weight_decay: float = 1e-5,
                init_scale: float = 0.01, seed: int = 42, embedding_dim: int = 64,
                device: Optional[str] = None):
    """Context vectors for all query BGCs, inferred jointly under the frozen reference
    model (used for local density and the 2-D projection)."""
    dev = _device(device)
    _, _, ref_domains, m = _load(reference_prepared, reference_model, embedding_dim, dev)
    q_long, q_bgcs, q_domains = data.load_prepared(query_prepared)
    if q_domains != ref_domains:
        raise typer.BadParameter("query was not prepared with the reference domain map "
                                 "(use prepare --reference-domain-map)")
    kept = _read_keep(keep)
    if kept is not None:
        q_long = q_long[q_long["bgc_id"].map(data.region_key).isin(kept)]
    contexts = scoring.infer_contexts_joint(m, data.observed_only(q_long), n_steps, lr,
                                            weight_decay, init_scale, seed, dev)
    idx_to_bgc = {v: k for k, v in q_bgcs.items()}
    contexts.index = contexts.index.map(idx_to_bgc)
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    contexts.rename_axis("bgc_id").to_csv(out, sep="\t")
    typer.echo(f"{len(contexts)} context vectors -> {out}")


@app.command()
def embeddings(prepared: Path = typer.Option(...), model: Path = typer.Option(...),
               out: Path = typer.Option(...), embedding_dim: int = 64):
    """Export trained context vectors (one row per BGC)."""
    _, bgc_to_idx, _, m = _load(prepared, model, embedding_dim, "cpu")
    W = m.context_embeddings.weight.detach().numpy()
    ids = sorted(bgc_to_idx, key=bgc_to_idx.get)
    pd.DataFrame(W, index=pd.Index(ids, name="bgc_id")).to_csv(out, sep="\t")


@app.command("density")
def density_cmd(embeddings: Path = typer.Option(...), out: Path = typer.Option(...),
                reference: Optional[Path] = typer.Option(
                    None, help="Reference embeddings; neighbours are searched there"),
                prepared: Optional[Path] = typer.Option(
                    None, help="Prepared folder; keep only BGCs with an observed domain"),
                with_pca_2d: bool = typer.Option(
                    False, help="Also compute density on a 2-D PCA projection (log_knn_2)"),
                exclude: List[str] = typer.Option(
                    [], help="BGC ids to drop (e.g. BGC0002977)"),
                k: int = 25, metric: str = "cosine"):
    """Local k-nearest-neighbour log density for each BGC.

    With --with-pca-2d, the 2-D PCA is fitted on every vector in --embeddings before any
    BGCs are dropped; densities are then computed among the BGCs that remain.
    """
    X = pd.read_csv(embeddings, sep="\t", index_col=0)
    X.index = X.index.astype(str)
    X2 = (pd.DataFrame(density.pca_2d(X.to_numpy()), index=X.index)
          if with_pca_2d else None)
    if prepared:
        long_df, _, _ = data.load_prepared(prepared)
        observed = set(long_df.loc[long_df["value"] != 0, "bgc_id"])
        X = X[X.index.isin(observed)]
        typer.echo(f"{len(X)} BGCs with at least one observed domain")
    if exclude:
        X = X[~X.index.map(lambda b: any(p in b for p in exclude))]
        typer.echo(f"{len(X)} BGCs after excluding {', '.join(exclude)}")
    R = pd.read_csv(reference, sep="\t", index_col=0).to_numpy() if reference else None
    res = pd.DataFrame({"bgc_id": X.index,
                        f"log_knn_density_k{k}": density.log_knn_density(
                            X.to_numpy(), k, metric, R)})
    if X2 is not None:
        res["log_knn_2"] = density.log_knn_density(X2.loc[X.index].to_numpy(), k, metric,
                                                   normalize=False)
    _write(res, out)


@app.command("project")
def project_cmd(reference_embeddings: Path = typer.Option(...),
                out: Path = typer.Option(...),
                query_embeddings: Optional[Path] = typer.Option(None),
                query_out: Optional[Path] = typer.Option(None), seed: int = 84):
    """2-D autoencoder projection (fitted on the reference set) for figures."""
    R = pd.read_csv(reference_embeddings, sep="\t", index_col=0)
    auto = projection.fit_autoencoder(R.to_numpy(), seed=seed)
    xy = projection.project(auto, R.to_numpy())
    _write(pd.DataFrame({"bgc_id": R.index, "x": xy[:, 0], "y": xy[:, 1]}), out)
    if query_embeddings and query_out:
        Q = pd.read_csv(query_embeddings, sep="\t", index_col=0)
        qxy = projection.project(auto, Q.to_numpy())
        _write(pd.DataFrame({"bgc_id": Q.index, "x": qxy[:, 0], "y": qxy[:, 1]}), query_out)


@app.command("hyperplane")
def hyperplane_cmd(embeddings: Path = typer.Option(..., help="Context vectors TSV"),
                   labels: Path = typer.Option(
                       ..., help="TSV: bgc_id (region ID or BiG-SLiCE name), arg_label (0/1)"),
                   out: Path = typer.Option(...),
                   metrics_out: Optional[Path] = typer.Option(None),
                   keep: Optional[Path] = typer.Option(
                       None, help="Region IDs to fit on (e.g. the dereplicated regions)")):
    """Resistance hyperplane: cross-validated separability and per-BGC scores."""
    X = pd.read_csv(embeddings, sep="\t", index_col=0)
    kept = _read_keep(keep)
    if kept is not None:
        X = X[X.index.map(data.region_key).isin(kept)]
        typer.echo(f"kept {len(X)} of the context vectors")
    lab = pd.read_csv(labels, sep="\t", dtype={"bgc_id": str})
    lab.index = lab["bgc_id"].map(data.region_key)
    y = lab["arg_label"].reindex(X.index.map(data.region_key))
    y.index = X.index
    if y.isna().any():
        raise typer.BadParameter(f"{int(y.isna().sum())} BGCs have no label")
    Xn, yn = X.to_numpy(), y.astype(int).to_numpy()
    metrics = hyperplane.cross_validate(Xn, yn)
    typer.echo(json.dumps(metrics))
    _write(pd.DataFrame({"bgc_id": X.index, "arg_label": yn,
                         "arg_hyperplane_score": hyperplane.hyperplane_scores(Xn, yn)}),
           out)
    if metrics_out:
        Path(metrics_out).write_text(json.dumps(metrics, indent=2))


@app.command("prioritize")
def prioritize_cmd(internal: Path = typer.Option(...), reference: Path = typer.Option(...),
                   hyperplane: Path = typer.Option(...),
                   tiers: Path = typer.Option(
                       ..., help="TSV: bgc_id (region ID or BiG-SLiCE name), antismash_confidence"),
                   out: Path = typer.Option(...),
                   funnel_out: Optional[Path] = typer.Option(None),
                   keep: Optional[Path] = typer.Option(
                       None, help="Region IDs to prioritize (e.g. the dereplicated regions)")):
    """Three-axis prioritization (Low/None tier, >= Q67 internal, >= Q75 MIBiG and ARG)."""
    def rd(p):
        t = pd.read_csv(p, sep="\t", dtype={"bgc_id": str})
        t["region_id"] = t["bgc_id"].map(data.region_key)
        return t.drop(columns="bgc_id")

    df = (rd(internal)[["region_id", "novelty", "novelty_q"]]
          .rename(columns={"novelty": "internal_novelty", "novelty_q": "internal_novelty_q"})
          .merge(rd(reference)[["region_id", "novelty", "novelty_q"]]
                 .rename(columns={"novelty": "mibig_novelty", "novelty_q": "mibig_novelty_q"}),
                 on="region_id")
          .merge(rd(hyperplane)[["region_id", "arg_label", "arg_hyperplane_score"]],
                 on="region_id")
          .merge(rd(tiers)[["region_id", "antismash_confidence"]], on="region_id", how="left"))
    kept = _read_keep(keep)
    if kept is not None:
        df = df[df["region_id"].isin(kept)].reset_index(drop=True)
    table, funnel = prio.prioritize(df)
    typer.echo(json.dumps(funnel))
    _write(table, out)
    if funnel_out:
        Path(funnel_out).write_text(json.dumps(funnel, indent=2))


def main():
    app()


if __name__ == "__main__":
    main()