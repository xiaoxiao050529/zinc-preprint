"""Record training medians for audit and validate that no imputation is needed."""
import numpy as np


class FoldFeatureImputer:
    def __init__(self, feature_names, target_features, random_state):
        if target_features:
            raise ValueError("The complete-data run excludes every missing column")
        self.feature_names = feature_names

    def fit(self, X, groups):
        values = self.transform(X)
        self.fit_row_count_ = len(values)
        self.fit_groups_ = sorted({str(group) for group in groups})
        self.fill_ = np.median(values, axis=0)
        self.methods_ = {}
        self.validation_ = {}
        return self

    def transform(self, X):
        values = np.asarray(X, dtype=float)
        if values.ndim != 2 or values.shape[1] != len(self.feature_names) or not np.isfinite(values).all():
            raise ValueError("Expected the complete matrix in its original feature order")
        return values
