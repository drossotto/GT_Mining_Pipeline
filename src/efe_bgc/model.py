"""Categorical exponential-family embedding (EFE) model.

Each BGC i has a context vector c_i; each domain j has four state-specific vectors
eta_{j,k}, one per BiG-SLiCE annotation state (0, 85, 170, 255). The logit for state k
is <c_i, eta_{j,k}>, and a softmax over the four logits gives P(x_ij = k).

Parameter names (context_embeddings, domain_embeddings.<state>) match the checkpoints
used for the paper, so those .pt files load directly.
"""

import torch
import torch.nn as nn

STATE_VALUES = [0, 85, 170, 255]
VALUE_TO_CLASS = {v: i for i, v in enumerate(STATE_VALUES)}


class EFEModule(nn.Module):
    def __init__(self, num_bgcs: int, num_domains: int, embedding_dim: int = 64):
        super().__init__()
        self.context_embeddings = nn.Embedding(num_bgcs, embedding_dim)
        self.domain_embeddings = nn.ModuleDict(
            {str(v): nn.Embedding(num_domains, embedding_dim) for v in STATE_VALUES}
        )

    def forward(self, bgc_idx: torch.Tensor, domain_idx: torch.Tensor) -> torch.Tensor:
        """Logits of shape (n, 4) for each (BGC, domain) pair."""
        c = self.context_embeddings(bgc_idx.long())
        return torch.cat(
            [(c * self.domain_embeddings[str(v)](domain_idx.long())).sum(1, keepdim=True)
             for v in STATE_VALUES],
            dim=1,
        )

    def domain_state_tensor(self) -> torch.Tensor:
        """All domain-state embeddings, shape (n_domains, 4, embedding_dim)."""
        return torch.stack(
            [self.domain_embeddings[str(v)].weight for v in STATE_VALUES], dim=1
        )


def load_model(path, num_bgcs: int, num_domains: int, embedding_dim: int = 64,
               device: str = "cpu") -> EFEModule:
    model = EFEModule(num_bgcs, num_domains, embedding_dim)
    model.load_state_dict(torch.load(path, map_location=device, weights_only=True))
    return model.to(device).eval()
