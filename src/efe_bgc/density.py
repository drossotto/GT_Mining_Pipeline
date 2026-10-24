"""Local k-nearest-neighbour density in embedding space.

log density = -log(mean distance to the k nearest neighbours, excluding self); higher
values mean tighter neighbourhoods. The 64-D context vectors are L2-normalised and
compared by cosine distance, k = 25 (sensitivity checked at k = 10 and 50).

For query BGCs placed among a reference set (e.g. PF06722 among MIBiG), neighbours are
searched in the reference set only.
"""

import numpy as np
from sklearn.decomposition import PCA
from sklearn.neighbors import NearestNeighbors


def l2_normalize(X: np.ndarray) -> np.ndarray:
    X = np.asarray(X, dtype=np.float64)
    return X / np.linalg.norm(X, axis=1, keepdims=True)


def log_knn_density(X: np.ndarray, k: int = 25, metric: str = "cosine",
                    reference: np.ndarray | None = None, normalize: bool = True):
    def prep(a):
        return l2_normalize(a) if normalize else np.asarray(a, dtype=np.float64)

    X = prep(X)
    if reference is None:
        nn = NearestNeighbors(n_neighbors=k + 1, metric=metric).fit(X)
        dist, _ = nn.kneighbors(X)
        dist = dist[:, 1:]
    else:
        nn = NearestNeighbors(n_neighbors=k, metric=metric).fit(prep(reference))
        dist, _ = nn.kneighbors(X)
    return -np.log(dist.mean(axis=1) + 1e-8)


def pca_2d(X: np.ndarray, seed: int = 42) -> np.ndarray:
    """2-D PCA of the L2-normalised vectors (the paper's 2-D density comparison)."""
    return PCA(n_components=2, random_state=seed).fit_transform(l2_normalize(X))