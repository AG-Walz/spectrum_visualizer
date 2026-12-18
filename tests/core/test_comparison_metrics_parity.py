"""Parity tests: the prepared-feature metrics must give the same values as the old code.

The reference implementation below is the frame-based code that core.comparison_metrics
used before the per-pair work moved to numpy (pandas groupby, np.histogram, linregress,
and ms_entropy with cleaning on every call). The tests compare all metric values for
exact equality on random spectra.
"""
import math

import ms_entropy
import numpy as np
import pandas as pd
import pytest
from scipy.spatial.distance import cosine as cosine_distance
from scipy.stats import linregress

from core.comparison_metrics import (
    SpectrumFeatures,
    compute_all_metrics,
    compute_metrics_from_features,
)

LABELS = ["b2", "b3", "b4", "y1", "y2", "y3", "y4", "y5", "b3^2", "y4-H2O", "p"]


def _reference_metrics(query, reference, tolerance_da=0.02):
    """The frame-based metric code before the numpy rewrite (one call per pair)."""
    def matching():
        q = query[query["is_annotated"]].groupby("annotation")["intensity"].max()
        r = reference[reference["is_annotated"]].groupby("annotation")["intensity"].max()
        shared = sorted(set(q.index) & set(r.index))
        if not shared:
            return np.array([]), np.array([])
        return q.reindex(shared).to_numpy(), r.reindex(shared).to_numpy()

    def r2(x, y):
        if len(x) < 2:
            return float("nan")
        return float(linregress(x, y).rvalue ** 2)

    def cos(x, y):
        if len(x) == 0 or not np.any(x) or not np.any(y):
            return float("nan")
        return 1.0 - float(cosine_distance(x, y))

    def r2_binned():
        if query.empty or reference.empty:
            return float("nan")
        mz_min = float(np.floor(min(query["mz"].min(), reference["mz"].min())))
        mz_max = float(np.ceil(max(query["mz"].max(), reference["mz"].max())))
        if mz_max <= mz_min:
            return float("nan")
        edges = np.linspace(mz_min, mz_max, 1001)
        q, _ = np.histogram(query["mz"], bins=edges, weights=query["intensity"])
        r, _ = np.histogram(reference["mz"], bins=edges, weights=reference["intensity"])
        mask = (q > 0) & (r > 0)
        if mask.sum() < 2:
            return float("nan")
        return float(linregress(q[mask], r[mask]).rvalue ** 2)

    def entropy():
        if query.empty or reference.empty:
            return float("nan")
        a = np.column_stack([query["mz"].values, query["intensity"].values])
        b = np.column_stack([reference["mz"].values, reference["intensity"].values])
        return float(ms_entropy.calculate_entropy_similarity(a, b, ms2_tolerance_in_da=tolerance_da))

    x, y = matching()
    n_shared = len(x)
    qa = int(query[query["is_annotated"]]["annotation"].nunique())
    ra = int(reference[reference["is_annotated"]]["annotation"].nunique())
    return {
        "R2m": r2(x, y), "R2b": r2_binned(), "Cos": cos(x, y), "Ent": entropy(),
        "Dice": float(2 * n_shared / (qa + ra)) if qa + ra else float("nan"),
        "Jacc": float(n_shared / (qa + ra - n_shared)) if qa + ra - n_shared else float("nan"),
        "ShR": float(n_shared / min(qa, ra)) if min(qa, ra) else float("nan"),
        "query_peak_count": len(query), "reference_peak_count": len(reference),
        "query_annotation_count": qa, "reference_annotation_count": ra, "shared": n_shared,
    }


def _random_frame(rng, n_peaks, intensity_dtype=np.float64):
    mz = np.sort(rng.uniform(100.0, 1500.0, n_peaks))
    intensity = rng.uniform(0.0, 1.0, n_peaks).astype(intensity_dtype)
    if n_peaks:
        intensity = intensity / intensity.max()
    annotated = rng.random(n_peaks) < 0.5
    # Labels repeat on purpose (isotopes / charge states share a label)
    annotation = np.where(annotated, rng.choice(LABELS, n_peaks), "unannotated")
    return pd.DataFrame({
        "mz": mz, "intensity": intensity,
        "annotation": annotation, "is_annotated": annotated,
    })


def _assert_same(expected, actual):
    assert set(expected) == set(actual)
    for key, value in expected.items():
        if isinstance(value, float) and math.isnan(value):
            assert math.isnan(actual[key]), key
        else:
            assert actual[key] == value, key


@pytest.mark.parametrize("seed", range(40))
def test_random_pairs_match_reference_exactly(seed):
    rng = np.random.default_rng(seed)
    dtype = np.float32 if seed % 3 == 0 else np.float64
    query = _random_frame(rng, int(rng.integers(0, 60)), dtype)
    reference = _random_frame(rng, int(rng.integers(1, 60)), dtype)
    expected = _reference_metrics(query, reference)
    _assert_same(expected, compute_all_metrics(query, reference))
    _assert_same(expected, compute_metrics_from_features(
        SpectrumFeatures(query), SpectrumFeatures(reference)))


def test_prepared_features_are_reusable_across_pairs():
    rng = np.random.default_rng(7)
    query = SpectrumFeatures(_random_frame(rng, 40))
    references = [_random_frame(rng, 30) for _ in range(5)]
    for reference in references:
        _assert_same(compute_all_metrics(query, reference),
                     compute_metrics_from_features(query, SpectrumFeatures(reference)))


def test_identical_matched_intensities_give_nan_not_an_error():
    # linregress raised ValueError when all x values were identical. That stopped the
    # whole analysis. The metric is now NaN, the same as for identical y values.
    query = pd.DataFrame({"mz": [100.0, 200.0, 300.0], "intensity": [1.0, 1.0, 1.0],
                          "annotation": ["b2", "y1", "y2"], "is_annotated": [True] * 3})
    reference = pd.DataFrame({"mz": [100.0, 200.0, 300.0], "intensity": [0.2, 1.0, 0.5],
                              "annotation": ["b2", "y1", "y2"], "is_annotated": [True] * 3})
    metrics = compute_all_metrics(query, reference)
    assert math.isnan(metrics["R2m"])
    assert metrics["shared"] == 3
