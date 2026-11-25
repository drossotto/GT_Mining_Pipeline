"""Linear resistance hyperplane in context-vector space (Methods: linear recoverability).

Binary labels (RGI/CARD hit with >= 50% identity and >= 70 bits inside the region) are
separated by a LinearSVC on standardised 64-D context vectors, with balanced class
weights, C = 1.0 and the iteration limit raised to 1e5 to ensure convergence.
Separability: five-fold stratified cross-validation (shuffled, seed 42; ROC AUC, average
precision). A classifier fitted to all BGCs gives the signed decision function, the
resistance hyperplane score.
"""

import numpy as np
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import LinearSVC


def _classifier(seed: int):
    return make_pipeline(StandardScaler(),
                         LinearSVC(C=1.0, class_weight="balanced", max_iter=100_000,
                                   random_state=seed))


def cross_validate(X: np.ndarray, y: np.ndarray, n_splits: int = 5, seed: int = 42) -> dict:
    """Pooled out-of-fold ROC AUC and average precision, plus per-fold values with their
    mean and (population) standard deviation. Rows should be in a fixed order (the
    pipeline passes BGCs sorted by identifier) so that the folds are reproducible."""
    oof = np.zeros(len(y))
    fold_auc, fold_ap = [], []
    for train, test in StratifiedKFold(n_splits, shuffle=True, random_state=seed).split(X, y):
        oof[test] = _classifier(seed).fit(X[train], y[train]).decision_function(X[test])
        fold_auc.append(float(roc_auc_score(y[test], oof[test])))
        fold_ap.append(float(average_precision_score(y[test], oof[test])))
    return {"roc_auc": float(roc_auc_score(y, oof)),
            "average_precision": float(average_precision_score(y, oof)),
            "fold_roc_auc": fold_auc, "fold_average_precision": fold_ap,
            "fold_roc_auc_mean": float(np.mean(fold_auc)),
            "fold_roc_auc_sd": float(np.std(fold_auc)),
            "fold_average_precision_mean": float(np.mean(fold_ap)),
            "fold_average_precision_sd": float(np.std(fold_ap)),
            "n_positive": int(y.sum()), "n_negative": int(len(y) - y.sum())}


def hyperplane_scores(X: np.ndarray, y: np.ndarray, seed: int = 42) -> np.ndarray:
    return _classifier(seed).fit(X, y).decision_function(X)
