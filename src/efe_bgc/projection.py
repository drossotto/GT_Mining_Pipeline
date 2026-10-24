"""Two-dimensional autoencoder projection of 64-D context vectors (figures only).

Encoder 64 -> 32 -> 2 with ReLU, mirrored decoder; Adam (lr 5e-4, weight decay 1e-4),
mean-squared reconstruction error, 100 full-batch epochs, seed 84. The encoder fitted on
MIBiG is reused to place query BGCs on the MIBiG map. Novelty and density are always
computed in the full 64-D space, never on this projection.
"""

import numpy as np
import torch
import torch.nn as nn


class Autoencoder2D(nn.Module):
    def __init__(self, input_dim: int = 64):
        super().__init__()
        self.encoder = nn.Sequential(nn.Linear(input_dim, 32), nn.ReLU(), nn.Linear(32, 2))
        self.decoder = nn.Sequential(nn.Linear(2, 32), nn.ReLU(), nn.Linear(32, input_dim))

    def forward(self, x):
        return self.decoder(self.encoder(x))


def fit_autoencoder(X: np.ndarray, epochs: int = 100, lr: float = 5e-4,
                    weight_decay: float = 1e-4, seed: int = 84) -> Autoencoder2D:
    torch.manual_seed(seed)
    x = torch.tensor(np.asarray(X), dtype=torch.float32)
    auto = Autoencoder2D(x.shape[1])
    opt = torch.optim.Adam(auto.parameters(), lr=lr, weight_decay=weight_decay)
    loss_fn = nn.MSELoss()
    for _ in range(epochs):
        opt.zero_grad()
        loss = loss_fn(auto(x), x)
        loss.backward()
        opt.step()
    return auto.eval()


def project(auto: Autoencoder2D, X: np.ndarray) -> np.ndarray:
    with torch.no_grad():
        return auto.encoder(torch.tensor(np.asarray(X), dtype=torch.float32)).numpy()
