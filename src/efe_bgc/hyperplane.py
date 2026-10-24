"""Linear resistance hyperplane in context-vector space (Methods: linear recoverability).

Binary labels (RGI/CARD hit with >= 50% identity and >= 70 bits inside the region) are
separated by a LinearSVC on standardised 64-D context vectors, with balanced class
weights and default regularisation. Separability: five-fold stratified cross-validation
(ROC AUC, average precision). A classifier fitted to all BGCs gives the signed decision
function, the resistance hyperplane score.

Reconstructed from the Methods text; the paper's run reported ROC AUC 0.688 and average
precision 0.434.
"""

import numpy as np
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import LinearSVC


def _classifier(seed: int):
    return make_pipeline(StandardScaler(),
                         LinearSVC(class_weight="balanced", random_state=seed))


def cross_validate(X: np.ndarray, y: np.ndarray, n_splits: int = 5, seed: int = 42) -> dict:
    """Out-of-fold decision scores, then pooled ROC AUC and average precision."""
    oof = np.zeros(len(y))
    for train, test in StratifiedKFold(n_splits, shuffle=True, random_state=seed).split(X, y):
        oof[test] = _classifier(seed).fit(X[train], y[train]).decision_function(X[test])
    return {"roc_auc": float(roc_auc_score(y, oof)),
            "average_precision": float(average_precision_score(y, oof)),
            "n_positive": int(y.sum()), "n_negative": int(len(y) - y.sum())}


def hyperplane_scores(X: np.ndarray, y: np.ndarray, seed: int = 42) -> np.ndarray:
    return _classifier(seed).fit(X, y).decision_function(X)
