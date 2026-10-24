"""efe_bgc: categorical exponential-family embeddings for BGC novelty scoring.

Modules
    data        BiG-SLiCE matrix -> long-form table and index maps
    model       the categorical EFE model
    train       model training
    scoring     internal and MIBiG-referenced novelty scores
    density     local k-nearest-neighbour density in embedding space
    projection  2-D autoencoder projection for figures
    hyperplane  linear resistance hyperplane (LinearSVC)
    prioritize  three-axis candidate prioritization
    cli         the `efe-bgc` command line
"""

__version__ = "1.0.0"
