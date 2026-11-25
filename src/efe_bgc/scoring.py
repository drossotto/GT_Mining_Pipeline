"""Novelty scoring.

For each BGC, over its observed (non-absent) domains:
  1. model NLL   mean -log P(observed state) under the model, using the BGC's context
                 vector (trained, or inferred for BGCs outside the training set);
  2. baseline    mean -log P(observed state) under the reference set's per-domain state
                 frequencies (Laplace-smoothed, computed over all pairs incl. absences);
  3. S(B)        model NLL - baseline;
  4. novelty_q   S(B) ranked against reference BGCs in the same size bin (ten bins on
                 deciles of the reference's observed-domain counts), mid-rank percentile,
                 then inverse-normal transform.

Internal mode: the reference is the dataset itself, scored with its own trained model.
Reference mode: query BGCs are scored under the frozen MIBiG model with inferred context
vectors (Adam, 300 steps, lr 1e-2, from zero), against MIBiG's baseline and size bins.

Embedding-space analyses (local density, 2-D projection) instead use context vectors
inferred jointly for all query BGCs of a family under the frozen MIBiG embeddings
(infer_contexts_joint: AdamW, lr 1e-2, weight decay 1e-5, 2,000 iterations, initialised
from 0.01 * N(0, I), seed 42).
"""

import numpy as np
import pandas as pd
import torch
import torch.nn.functional as F
from scipy.stats import norm

N_CLASSES = 4
N_SIZE_BINS = 10


def score_trained_contexts(model, obs: pd.DataFrame, batch_size: int = 250_000,
                           device: str = "cpu") -> pd.DataFrame:
    """Per-BGC mean NLL for BGCs whose context vectors were learned in training."""
    C = model.context_embeddings.weight.detach().float().to(device)
    E = model.domain_state_tensor().detach().float().to(device)
    parts = []
    for start in range(0, len(obs), batch_size):
        sub = obs.iloc[start:start + batch_size]
        b = torch.tensor(sub["bgc_idx"].to_numpy(), device=device)
        d = torch.tensor(sub["domain_idx"].to_numpy(), device=device)
        y = torch.tensor(sub["class_idx"].to_numpy(), device=device)
        with torch.no_grad():
            logits = torch.einsum("nd,nkd->nk", C[b], E[d])
            nll = F.cross_entropy(logits, y, reduction="none")
        parts.append(pd.DataFrame({"bgc_idx": sub["bgc_idx"].to_numpy(),
                                   "nll": nll.cpu().numpy()}))
    nll = pd.concat(parts, ignore_index=True)
    return (nll.groupby("bgc_idx")
            .agg(model_mean_nll=("nll", "mean"), n_terms=("nll", "size"))
            .reset_index())


def infer_context(E: torch.Tensor, domain_idx: np.ndarray, y: np.ndarray,
                  n_steps: int = 300, lr: float = 1e-2, device: str = "cpu"):
    """Fit one context vector to a BGC's observed states under frozen domain embeddings."""
    d = torch.tensor(domain_idx, dtype=torch.long, device=device)
    t = torch.tensor(y, dtype=torch.long, device=device)
    c = torch.zeros(E.shape[2], device=device, requires_grad=True)
    opt = torch.optim.Adam([c], lr=lr)
    eta = E[d]
    for _ in range(n_steps):
        opt.zero_grad()
        loss = F.cross_entropy(torch.einsum("d,nkd->nk", c, eta), t)
        loss.backward()
        opt.step()
    with torch.no_grad():
        mean_nll = F.cross_entropy(torch.einsum("d,nkd->nk", c, eta), t).item()
    return mean_nll, c.detach().cpu().numpy()


def score_inferred_contexts(model, obs: pd.DataFrame, n_steps: int = 300,
                            lr: float = 1e-2, device: str = "cpu"):
    """Per-BGC mean NLL under a frozen reference model, with inferred context vectors.

    Returns (scores, contexts) where contexts is a DataFrame of inferred vectors.
    """
    E = model.domain_state_tensor().detach().float().to(device)
    rows, ctx = [], {}
    for bgc_idx, sub in obs.groupby("bgc_idx", sort=True):
        mean_nll, c = infer_context(E, sub["domain_idx"].to_numpy(),
                                    sub["class_idx"].to_numpy(), n_steps, lr, device)
        rows.append({"bgc_idx": int(bgc_idx), "model_mean_nll": mean_nll,
                     "n_terms": len(sub)})
        ctx[int(bgc_idx)] = c
    contexts = pd.DataFrame.from_dict(ctx, orient="index").sort_index()
    return pd.DataFrame(rows), contexts


def infer_contexts_joint(model, obs: pd.DataFrame, n_steps: int = 2000, lr: float = 1e-2,
                         weight_decay: float = 1e-5, init_scale: float = 0.01,
                         seed: int = 42, device: str = "cpu") -> pd.DataFrame:
    """Infer context vectors for all query BGCs at once under frozen domain embeddings.

    All BGCs' context vectors are optimised together with AdamW, minimising the mean
    negative log-likelihood over every observed (BGC, domain) pair. Used for local
    density and the 2-D projection; novelty scores use score_inferred_contexts.
    Returns a DataFrame of context vectors indexed by bgc_idx (BGCs with at least one
    observed domain only).
    """
    torch.manual_seed(seed)
    E = model.domain_state_tensor().detach().float().to(device)
    bgc_ids = np.sort(obs["bgc_idx"].unique())
    row_of = {b: r for r, b in enumerate(bgc_ids)}
    rows = torch.tensor(obs["bgc_idx"].map(row_of).to_numpy(), dtype=torch.long,
                        device=device)
    d = torch.tensor(obs["domain_idx"].to_numpy(), dtype=torch.long, device=device)
    t = torch.tensor(obs["class_idx"].to_numpy(), dtype=torch.long, device=device)
    C = (init_scale * torch.randn(len(bgc_ids), E.shape[2], device=device)).requires_grad_()
    opt = torch.optim.AdamW([C], lr=lr, weight_decay=weight_decay)
    eta = E[d]
    for _ in range(n_steps):
        opt.zero_grad()
        loss = F.cross_entropy(torch.einsum("nd,nkd->nk", C[rows], eta), t)
        loss.backward()
        opt.step()
    return pd.DataFrame(C.detach().cpu().numpy(), index=bgc_ids)


def marginal_table(long_df: pd.DataFrame, n_domains: int, smoothing: float = 1.0):
    """Per-domain state probabilities over all pairs (incl. absences), Laplace-smoothed."""
    from .model import VALUE_TO_CLASS
    counts = np.full((n_domains, N_CLASSES), smoothing, dtype=np.float64)
    cls = long_df["value"].map(VALUE_TO_CLASS).to_numpy()
    np.add.at(counts, (long_df["domain_idx"].to_numpy(), cls), 1.0)
    return counts / counts.sum(axis=1, keepdims=True)


def marginal_nll(obs: pd.DataFrame, P: np.ndarray) -> pd.DataFrame:
    nll = -np.log(P[obs["domain_idx"].to_numpy(), obs["class_idx"].to_numpy()] + 1e-30)
    return (pd.DataFrame({"bgc_idx": obs["bgc_idx"].to_numpy(), "nll": nll})
            .groupby("bgc_idx").agg(marginal_mean_nll=("nll", "mean")).reset_index())


def size_bin_edges(reference_n_terms: np.ndarray, n_bins: int = N_SIZE_BINS):
    edges = np.quantile(reference_n_terms, np.linspace(0, 1, n_bins + 1))
    edges[0], edges[-1] = -np.inf, np.inf
    return edges


def quantile_z(values: np.ndarray, bins: np.ndarray, ref_values: np.ndarray,
               ref_bins: np.ndarray, min_ref: int = 10) -> np.ndarray:
    """Mid-rank percentile of each value among reference values in its bin, then
    inverse-normal. Bins with fewer than min_ref reference BGCs give NaN."""
    z = np.full(len(values), np.nan)
    for b in np.unique(ref_bins):
        ref = ref_values[ref_bins == b]
        mask = bins == b
        if len(ref) < min_ref or not mask.any():
            continue
        v = values[mask][:, None]
        pct = ((ref < v).sum(1) + 0.5 * (ref == v).sum(1)) / len(ref)
        z[mask] = norm.ppf(np.clip(pct, 1e-6, 1 - 1e-6))
    return z


def finish_scores(scores: pd.DataFrame, base: pd.DataFrame, ref: pd.DataFrame | None,
                  edges: np.ndarray) -> pd.DataFrame:
    """Add S(B), size bin and novelty_q. ref=None means the scores are their own reference."""
    out = scores.merge(base, on="bgc_idx")
    out["novelty"] = out["model_mean_nll"] - out["marginal_mean_nll"]
    out["size_bin"] = np.digitize(out["n_terms"], edges) - 1
    ref = out if ref is None else ref
    out["novelty_q"] = quantile_z(out["novelty"].to_numpy(), out["size_bin"].to_numpy(),
                                  ref["novelty"].to_numpy(), ref["size_bin"].to_numpy())
    return out


def exclude_bgcs(df: pd.DataFrame, bgc_to_idx: dict, patterns) -> tuple:
    """Drop BGCs whose id contains any of the given substrings (e.g. 'BGC0002977')."""
    drop = {i for b, i in bgc_to_idx.items() if any(p in b for p in patterns)}
    return df[~df["bgc_idx"].isin(drop)].reset_index(drop=True), sorted(drop)
