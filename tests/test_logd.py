"""The optional LogD model path: bundle validation, fallback, uncertainty band."""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import logd
import triage

CLOMIPRAMINE = "CN(C)CCCN1c2ccccc2CCc2ccc(Cl)cc21"  # basic amine, cLogP 4.53
ASPIRIN = "CC(=O)Oc1ccccc1C(=O)O"            # no basic centre


class _Constant:
    """Stand-in estimator: no trained weights ship with this repo."""

    def __init__(self, value, n_features_in_=None):
        self.value = value
        if n_features_in_ is not None:
            self.n_features_in_ = n_features_in_

    def predict(self, X):
        return [self.value] * len(X)


def _bundle(value, descriptors=("MolWt", "MolLogP"), morgan=None, mae=0.48):
    return {
        "model": _Constant(value),
        "descriptors": list(descriptors),
        "morgan": morgan,
        "mae": mae,
        "cv": "scaffold-grouped 5-fold",
        "trained_on": "test stub",
    }


def _describe(smiles, model=None):
    pains, brenk = triage._catalogs()
    return triage.describe(smiles, pains, brenk, model)


def test_no_model_keeps_clogp_behaviour():
    d = _describe(CLOMIPRAMINE)
    assert d["logd_source"] == "clogp"
    assert d["logd"] is None
    assert not d["herg_uncertain"]
    assert d["flag_herg_risk"] == (d["clogp"] > triage.RULES["herg_clogp"])


def test_model_value_drives_the_herg_flag():
    high = _describe(CLOMIPRAMINE, logd.LogDModel(_bundle(4.5)))
    low = _describe(CLOMIPRAMINE, logd.LogDModel(_bundle(0.5)))
    assert high["logd"] == 4.5 and high["logd_source"] == "model"
    assert high["flag_herg_risk"] and not low["flag_herg_risk"]
    # cLogP alone would flag both: the model, not the descriptor, decided.
    assert low["clogp"] > triage.RULES["herg_clogp"]


def test_uncertainty_band_is_the_models_own_mae():
    near = _describe(CLOMIPRAMINE, logd.LogDModel(_bundle(3.2, mae=0.48)))
    far = _describe(CLOMIPRAMINE, logd.LogDModel(_bundle(4.5, mae=0.48)))
    tight = _describe(CLOMIPRAMINE, logd.LogDModel(_bundle(3.2, mae=0.1)))
    assert near["herg_uncertain"] and not far["herg_uncertain"]
    assert not tight["herg_uncertain"]


def test_uncertainty_only_marked_for_basic_amines():
    d = _describe(ASPIRIN, logd.LogDModel(_bundle(3.1)))
    assert not d["flag_herg_risk"] and not d["herg_uncertain"]


def test_fingerprint_bits_are_appended_to_descriptors():
    m = logd.LogDModel(_bundle(2.0, morgan={"radius": 2, "n_bits": 64}))
    from rdkit import Chem
    X = m.features(Chem.MolFromSmiles(CLOMIPRAMINE))
    assert X.shape == (1, 2 + 64)
    assert set(X[0, 2:]) <= {0.0, 1.0}


def test_unscorable_molecule_falls_back_per_molecule():
    class _Broken(_Constant):
        def predict(self, X):
            raise RuntimeError("estimator blew up")

    bundle = _bundle(2.0)
    bundle["model"] = _Broken(2.0)
    d = _describe(CLOMIPRAMINE, logd.LogDModel(bundle))
    assert d["logd_source"] == "clogp" and d["logd"] is None


@pytest.mark.parametrize("key", ["model", "descriptors", "mae", "cv", "trained_on"])
def test_incomplete_bundle_is_rejected(key):
    bundle = _bundle(2.0)
    del bundle[key]
    with pytest.raises(ValueError, match="missing"):
        logd.LogDModel(bundle)


def test_feature_width_mismatch_is_rejected_at_load():
    """A spec that disagrees with the fitted estimator used to predict nothing:
    every molecule fell back to cLogP while the run still printed the model MAE."""
    bundle = _bundle(2.0, descriptors=("MolWt", "MolLogP"))
    bundle["model"] = _Constant(2.0, n_features_in_=3)
    with pytest.raises(ValueError, match="fitted on 3"):
        logd.LogDModel(bundle)


def test_feature_width_counts_morgan_bits():
    bundle = _bundle(2.0, descriptors=("MolWt", "MolLogP"),
                     morgan={"radius": 2, "n_bits": 64})
    bundle["model"] = _Constant(2.0, n_features_in_=66)
    model = logd.LogDModel(bundle)
    assert model.n_features == 66

    bundle["model"] = _Constant(2.0, n_features_in_=64)
    with pytest.raises(ValueError, match="Morgan bits"):
        logd.LogDModel(bundle)


def test_estimator_without_a_feature_count_is_accepted():
    """Not every estimator exposes one; the guard must not become a hard gate."""
    model = logd.LogDModel(_bundle(2.0))
    assert model.n_features == 2
    assert _describe(CLOMIPRAMINE, model)["logd_source"] == "model"


def test_undefined_descriptor_falls_back_without_scoring():
    """Gasteiger charges are undefined for selenium, so the partial-charge and
    BCUT2D descriptors come back NaN and the molecule cannot be featurised."""
    selenium = "CNC(=O)c1c([Se][Se]c2c(C(=O)NC)c3ccccc3n2C)n(C)c2ccccc12"
    model = logd.LogDModel(_bundle(2.0, descriptors=("MolWt", "MaxPartialCharge")))
    from rdkit import Chem
    assert model.features(Chem.MolFromSmiles(selenium)) is None
    d = _describe(selenium, model)
    assert d["logd_source"] == "clogp" and d["logd"] is None


def test_unknown_descriptor_name_is_rejected():
    with pytest.raises(ValueError, match="descriptor"):
        logd.LogDModel(_bundle(2.0, descriptors=["MolWt", "NotADescriptor"]))


def test_model_without_predict_is_rejected():
    bundle = _bundle(2.0)
    bundle["model"] = object()
    with pytest.raises(ValueError, match="predict"):
        logd.LogDModel(bundle)


def test_load_round_trips_a_bundle(tmp_path):
    joblib = pytest.importorskip("joblib")
    path = tmp_path / "logd.joblib"
    joblib.dump(_bundle(3.9), path)
    model = logd.load(path)
    assert model.mae == 0.48 and model.source == "logd.joblib"
    assert _describe(CLOMIPRAMINE, model)["logd"] == 3.9


def test_load_rejects_a_non_bundle(tmp_path):
    joblib = pytest.importorskip("joblib")
    path = tmp_path / "wrong.joblib"
    joblib.dump(["not", "a", "bundle"], path)
    with pytest.raises(ValueError, match="not a LogD bundle"):
        logd.load(path)
