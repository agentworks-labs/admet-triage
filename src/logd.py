"""Optional trained LogD(7.4) predictor, loaded from a bundle file.

The repo ships no weights. Point `--logd-model` at a bundle and the lipophilicity
used by the hERG flag comes from the model instead of Crippen cLogP; without one,
nothing changes.

A bundle is a joblib dump of a dict:

    {"model":       fitted estimator with .predict(X) -> array,
     "descriptors": ["MolWt", ...]   # RDKit descriptor names, in training order
     "morgan":      {"radius": 2, "n_bits": 2048} or None,
     "mae":         0.48,            # held-out MAE, the honest one
     "cv":          "scaffold-grouped 5-fold",
     "trained_on":  "free text: dataset and release"}

The bundle carries its own feature spec because the predictor and this repo are
built separately; the feature order is the model's, not ours. Unpickling needs
whatever library trained the estimator (scikit-learn, LightGBM, ...) installed.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import Descriptors, rdFingerprintGenerator

REQUIRED_KEYS = ("model", "descriptors", "mae", "cv", "trained_on")


class LogDModel:
    """A loaded bundle: featurises a molecule the way its estimator expects."""

    def __init__(self, bundle: dict, source: str = "bundle"):
        missing = [k for k in REQUIRED_KEYS if k not in bundle]
        if missing:
            raise ValueError(f"LogD bundle is missing {missing}")
        if not hasattr(bundle["model"], "predict"):
            raise ValueError("LogD bundle's 'model' has no .predict method")

        known = dict(Descriptors.descList)
        unknown = [n for n in bundle["descriptors"] if n not in known]
        if unknown:
            raise ValueError(f"RDKit has no descriptor named {unknown[:5]}")

        self.model = bundle["model"]
        self.descriptors = [(n, known[n]) for n in bundle["descriptors"]]
        self.mae = float(bundle["mae"])
        self.cv = bundle["cv"]
        self.trained_on = bundle["trained_on"]
        self.source = source

        morgan = bundle.get("morgan")
        self._fpgen = rdFingerprintGenerator.GetMorganGenerator(
            radius=morgan["radius"], fpSize=morgan["n_bits"]
        ) if morgan else None

        self.n_features = len(self.descriptors) + (morgan["n_bits"] if morgan else 0)
        expected = getattr(self.model, "n_features_in_",
                           getattr(self.model, "n_features_", None))
        # Without this check a bundle whose feature spec disagrees with its
        # estimator predicts nothing, every molecule falls back to cLogP, and the
        # run still prints the model's MAE as if it had been used.
        if expected is not None and int(expected) != self.n_features:
            raise ValueError(
                f"LogD bundle's feature spec gives {self.n_features} features "
                f"({len(self.descriptors)} descriptors"
                + (f" + {morgan['n_bits']} Morgan bits" if morgan else "")
                + f") but its estimator was fitted on {int(expected)}"
            )

    def features(self, mol) -> np.ndarray | None:
        vals = []
        for _, fn in self.descriptors:
            try:
                v = fn(mol)
                if v is None or not np.isfinite(v):
                    return None
            except Exception:
                return None
            vals.append(float(v))
        if self._fpgen is not None:
            vals.extend(self._fpgen.GetFingerprintAsNumPy(mol).astype(float))
        return np.asarray(vals, dtype=float).reshape(1, -1)

    def predict(self, mol) -> float | None:
        """LogD for one molecule, or None if it cannot be featurised or scored."""
        X = self.features(mol)
        if X is None:
            return None
        try:
            y = float(np.asarray(self.model.predict(X)).ravel()[0])
        except Exception:
            return None
        return y if np.isfinite(y) else None


def load(path: str | Path) -> LogDModel:
    import joblib

    path = Path(path)
    bundle = joblib.load(path)
    if not isinstance(bundle, dict):
        raise ValueError(f"{path} is not a LogD bundle (expected a dict)")
    return LogDModel(bundle, source=path.name)
