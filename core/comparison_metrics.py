"""Spectrum pair scoring layer.

Given two already-annotated spectra (a query and a reference of the same
peptide), produces:

- Three intensity-based similarity scores (cosine, R² matched, R² binned),
  computed from the shared-annotation intensity vectors.
- A spectral-entropy similarity (Li et al., Nature Methods 2021).
- `compute_all_metrics`, which combines those with three set-overlap metrics
  (Dice, Jaccard, SharedRatio) into the seven-metric row used by the
  comparison table, export spreadsheet, and mirror-plot corner overlay.
- `SpectrumFeatures` / `compute_metrics_from_features`: the same row from per-spectrum
  arrays that are prepared once. The load stage compares each query with every reference
  of its peptidoform, so it prepares each spectrum once and does only numpy work per pair.

Called by core.pipeline.load_annotate and core.plotting.plot_worker.
"""
import logging
import math

import ms_entropy
import numpy as np
import pandas as pd
from scipy.spatial.distance import cosine as _cosine_distance

from core.defaults import DEFAULTS

logger = logging.getLogger(__name__)


# ============================================================================
# Per-spectrum features (prepared once, reused for every pair)
# ============================================================================

class SpectrumFeatures:
    """The arrays the pair metrics need from one annotated spectrum, prepared once.
    Before this class, each pair did pandas boolean indexing and a groupby on both frames.
    A query is compared with every reference of its peptidoform, so that work was repeated
    queries x references times. The values here are the same values that the frame-based
    code computed, so the metrics do not change.
    """
    __slots__ = ("mz", "intensity", "peak_count", "labels", "label_max",
                 "mz_min", "mz_max", "sorted_mz", "cumulative_intensity", "_entropy_peaks")

    def __init__(self, frame: pd.DataFrame):
        self.peak_count = len(frame)
        # Keep the frame dtypes: the histogram and the regression then see the same values.
        self.mz = frame["mz"].to_numpy() if self.peak_count else np.array([])
        self.intensity = frame["intensity"].to_numpy() if self.peak_count else np.array([])
        if self.peak_count:
            self.mz_min = float(self.mz.min())
            self.mz_max = float(self.mz.max())
        else:
            self.mz_min = self.mz_max = float("nan")
        # Sorted m/z and the cumulative intensity in that order: np.histogram computes these
        # for each call (weighted, explicit bin edges). They do not depend on the bins.
        sorting_index = np.argsort(self.mz)
        self.sorted_mz = self.mz[sorting_index]
        weights = np.asarray(self.intensity)
        self.cumulative_intensity = np.concatenate(
            (np.zeros(1, dtype=weights.dtype), weights[sorting_index].cumsum()))

        # Annotated labels and their maximum intensity, sorted by label. This is what
        # groupby("annotation")["intensity"].max() gave: a label that occurs more than once
        # (isotopes, other charge states) keeps its highest peak. Missing labels are ignored,
        # as groupby ignores them.
        annotated = frame.loc[frame["is_annotated"].to_numpy(dtype=bool), ["annotation", "intensity"]] \
            if self.peak_count else frame
        annotated = annotated[annotated["annotation"].notna()] if len(annotated) else annotated
        if len(annotated):
            labels = annotated["annotation"].to_numpy()
            values = annotated["intensity"].to_numpy()
            order = np.argsort(labels, kind="stable")
            labels, values = labels[order], values[order]
            unique_labels, starts = np.unique(labels, return_index=True)
            self.labels = unique_labels
            self.label_max = np.maximum.reduceat(values, starts)
        else:
            self.labels = np.array([], dtype=object)
            self.label_max = np.array([])
        self._entropy_peaks: dict = {}

    @property
    def annotation_count(self) -> int:
        """Number of distinct annotated ion labels."""
        return len(self.labels)

    def entropy_peaks(self, tolerance_da: float):
        """The spectrum as ms_entropy cleans it for this tolerance (cached), or the error.
        ms_entropy.calculate_entropy_similarity cleans both spectra on every call with
        min_ms2_difference_in_da = 2 * tolerance. This method does the same cleaning once.
        """
        if tolerance_da not in self._entropy_peaks:
            try:
                peaks = np.column_stack([self.mz, self.intensity])
                self._entropy_peaks[tolerance_da] = ms_entropy.clean_spectrum(
                    peaks, min_ms2_difference_in_da=2 * tolerance_da, min_ms2_difference_in_ppm=-1,
                )
            except (ValueError, FloatingPointError) as error:
                self._entropy_peaks[tolerance_da] = error
        return self._entropy_peaks[tolerance_da]


def _features(frame_or_features) -> SpectrumFeatures:
    """Accept a frame or prepared features; return features."""
    if isinstance(frame_or_features, SpectrumFeatures):
        return frame_or_features
    return SpectrumFeatures(frame_or_features)


# ============================================================================
# Intensity-aligned helpers (private — used by the R²/cosine scorers below)
# ============================================================================

def _matching_from_features(query: SpectrumFeatures,
                            reference: SpectrumFeatures) -> tuple[np.ndarray, np.ndarray]:
    """Intensities of the ion labels that both spectra annotated, aligned by sorted label."""
    if not query.annotation_count or not reference.annotation_count:
        return np.array([]), np.array([])
    _shared, query_index, reference_index = np.intersect1d(
        query.labels, reference.labels, assume_unique=True, return_indices=True,
    )
    if not len(query_index):
        return np.array([]), np.array([])
    return query.label_max[query_index], reference.label_max[reference_index]


def _get_matching_intensities(
    query_frame: pd.DataFrame,
    reference_frame: pd.DataFrame,
) -> tuple[np.ndarray, np.ndarray]:
    """Aligns 2 spectra on the ions they both annotated returning their intensities as parallel arrays.
    Each array is ordered by annotation and has length equal to the number of shared annotations.
    A label that occurs more than once keeps its highest intensity.
    Returns a pair of arrays in the form (query, reference) of length n-shared.
    """
    return _matching_from_features(_features(query_frame), _features(reference_frame))


def _biased_covariance(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """np.cov(x, y, bias=1) for two 1-D arrays, with the same operations in the same order.
    np.cov also checks and converts its arguments, which costs more than the arithmetic for
    short arrays. The result is the same to the last bit.
    """
    stacked = np.empty((2, len(x)), dtype=np.result_type(x, y, np.float64))
    stacked[0] = x
    stacked[1] = y
    stacked -= stacked.mean(axis=1)[:, None]
    covariance = np.dot(stacked, stacked.T.conj())
    covariance *= np.true_divide(1, stacked.shape[1])
    return covariance


def _binned_sums(features: "SpectrumFeatures", bin_edges: np.ndarray) -> np.ndarray:
    """np.histogram(mz, bins=bin_edges, weights=intensity)[0], from the prepared sorted arrays.
    This is the cumulative-sum algorithm that np.histogram uses for explicit bin edges and
    fewer than 65,536 peaks, so the result is the same to the last bit. Larger spectra use
    np.histogram directly.
    """
    if features.peak_count >= 65536:
        return np.histogram(features.mz, bins=bin_edges, weights=features.intensity)[0]
    sorted_mz = features.sorted_mz
    bin_index = np.concatenate((
        sorted_mz.searchsorted(bin_edges[:-1], "left"),
        sorted_mz.searchsorted(bin_edges[-1:], "right"),
    ))
    cumulative = np.zeros(bin_edges.shape, features.cumulative_intensity.dtype)
    cumulative += features.cumulative_intensity[bin_index]
    return np.diff(cumulative)


def _squared_pearson(x: np.ndarray, y: np.ndarray) -> float:
    """rvalue ** 2 of scipy.stats.linregress(x, y), with the same arithmetic.
    linregress also computes a p-value and standard errors, which cost about 0.2 ms per call.
    This function does only the r computation, with the same np.cov call, so the result is
    the same to the last bit. linregress raises ValueError when all x values are identical;
    this function returns NaN for that case, as it does for identical y values.
    """
    if len(x) < 2:
        return float("nan")
    x = np.asarray(x)
    y = np.asarray(y)
    if np.amax(x) == np.amin(x):
        return float("nan")
    ssxm, ssxym, _, ssym = _biased_covariance(x, y).flat
    if ssxm == 0.0 or ssym == 0.0:
        return float("nan") if ssxym == 0 else 0.0
    r = ssxym / np.sqrt(ssxm * ssym)
    r = min(max(r, -1.0), 1.0)
    return float(r ** 2)


def _r2_from_arrays(query_intensities: np.ndarray, reference_intensities: np.ndarray) -> float:
    """Squared Pearson correlation (R²) from already-aligned intensity arrays; NaN with fewer than 2 points.
    """
    return _squared_pearson(query_intensities, reference_intensities)


def _cosine_from_arrays(query_intensities: np.ndarray, reference_intensities: np.ndarray) -> float:
    """Cosine similarity from already-aligned intensity arrays; NaN if either side is all-zero.
    """
    if len(query_intensities) == 0 or not np.any(query_intensities) or not np.any(reference_intensities):
        return float("nan")
    return 1.0 - float(_cosine_distance(query_intensities, reference_intensities))


# ============================================================================
# Public intensity scorers
# ============================================================================

def _r2_binned_from_features(query: SpectrumFeatures, reference: SpectrumFeatures,
                             n_bins: int = 1000) -> float:
    """R2b from prepared features; see compute_r2_binned."""
    if not query.peak_count or not reference.peak_count:
        return float("nan")
    mz_min = float(np.floor(min(query.mz_min, reference.mz_min)))
    mz_max = float(np.ceil(max(query.mz_max, reference.mz_max)))
    if mz_max <= mz_min:
        return float("nan")
    bin_edges = np.linspace(mz_min, mz_max, n_bins + 1)
    query_sums = _binned_sums(query, bin_edges)
    reference_sums = _binned_sums(reference, bin_edges)
    shared_mask = (query_sums > 0) & (reference_sums > 0)
    if shared_mask.sum() < 2:
        return float("nan")
    return _squared_pearson(query_sums[shared_mask], reference_sums[shared_mask])


def compute_r2_binned(
    query_frame: pd.DataFrame,
    reference_frame: pd.DataFrame,
    n_bins: int = 1000,
) -> float:
    """R² on intensity profiles after binning both spectra onto a shared m/z grid (R2b column).
    The grid spans the combined m/z range (edges rounded to integers) with n_bins bins. All
    peaks count, not only annotated ones. Only bins with signal in both spectra enter the fit;
    NaN with fewer than 2 such bins or for an empty spectrum.
    """
    return _r2_binned_from_features(_features(query_frame), _features(reference_frame), n_bins)


# ============================================================================
# Spectral-entropy similarity + composite metric row
# ============================================================================

def _entropy_from_features(query: SpectrumFeatures, reference: SpectrumFeatures,
                           tolerance_da: float) -> float:
    """Entropy similarity from prepared features; see compute_spectral_entropy_similarity."""
    if not query.peak_count or not reference.peak_count:
        return float("nan")
    query_peaks = query.entropy_peaks(tolerance_da)
    reference_peaks = reference.entropy_peaks(tolerance_da)
    for peaks in (query_peaks, reference_peaks):
        if isinstance(peaks, Exception):
            logger.warning(f"Entropy similarity failed: {peaks}")
            return float("nan")
    try:
        similarity = ms_entropy.calculate_entropy_similarity(
            query_peaks, reference_peaks, ms2_tolerance_in_da=tolerance_da, clean_spectra=False,
        )
        return float(similarity)
    except (ValueError, FloatingPointError) as error:
        logger.warning(f"Entropy similarity failed: {error}")
        return float("nan")


def compute_spectral_entropy_similarity(
    query_frame: pd.DataFrame,
    reference_frame: pd.DataFrame,
    tolerance_da: float = DEFAULTS.mz_tolerance,
) -> float:
    """Wraper for spectral entropy similarity between two annotated spectra
    (Li et al., Nature Methods 2021). NaN for an empty spectrum or a numeric failure.
    """
    return _entropy_from_features(_features(query_frame), _features(reference_frame), tolerance_da)


def compute_metrics_from_features(
    query: SpectrumFeatures,
    reference: SpectrumFeatures,
    tolerance_da: float = DEFAULTS.mz_tolerance,
) -> dict[str, float | int]:
    """compute_all_metrics for prepared features. Use it when one spectrum is in many pairs."""
    # Align the query and reference spectra on their shared annotated ions
    query_intensities, reference_intensities = _matching_from_features(query, reference)
    n_shared = len(query_intensities)

    # Count unique ion labels per spectrum (duplicate isotopes/charges collapse to one)
    query_annotation_count = query.annotation_count
    reference_annotation_count = reference.annotation_count

    # Denominators for the three set-overlap metrics (Dice, Jaccard, SharedRatio)
    denom_dice = query_annotation_count + reference_annotation_count
    denom_jacc = query_annotation_count + reference_annotation_count - n_shared
    denom_shr = min(query_annotation_count, reference_annotation_count)

    # Assemble: 7 metrics + the context counts the export and UI table show alongside them
    return {
        "R2m": _r2_from_arrays(query_intensities, reference_intensities),
        "R2b": _r2_binned_from_features(query, reference),
        "Cos": _cosine_from_arrays(query_intensities, reference_intensities),
        "Ent": _entropy_from_features(query, reference, tolerance_da),
        "Dice": float(2 * n_shared / denom_dice) if denom_dice else float("nan"),
        "Jacc": float(n_shared / denom_jacc) if denom_jacc else float("nan"),
        "ShR": float(n_shared / denom_shr) if denom_shr else float("nan"),
        "query_peak_count": query.peak_count,
        "reference_peak_count": reference.peak_count,
        "query_annotation_count": query_annotation_count,
        "reference_annotation_count": reference_annotation_count,
        "shared": n_shared,
    }


def compute_all_metrics(
    query_frame: pd.DataFrame,
    reference_frame: pd.DataFrame,
    tolerance_da: float = DEFAULTS.mz_tolerance,
) -> dict[str, float | int]:
    """Compute one row of the comparison table: 7 similarity metrics (3 Intensity based: R2m, R2b, Cos,
    1 Entropy-based: Ent, 3 Ion-matching: Dice, Jacc, ShR) plus peak/annotation counts.
    Either argument can also be a prepared SpectrumFeatures.
    """
    return compute_metrics_from_features(
        _features(query_frame), _features(reference_frame), tolerance_da)


def rt_delta(query_rt: float | None, reference_rt: float | None) -> float:
    """Signed retention-time difference query - reference (seconds), NaN when meaningless (#113).
    Predicted (Koina) references carry retention_time 0.0 and a missing RT reads as None, so
    both are reported as NaN rather than as a difference the size of the query's own RT.
    Shared by the load-stage comparison rows and the export workers' summary rows so a
    peptide's ΔRT reads the same in every table.
    """
    if query_rt is None or reference_rt is None or not reference_rt:
        return float("nan")
    return float(query_rt) - float(reference_rt)


def format_metrics_text(metrics: dict[str, float | int]) -> str:
    """Format the 7 metrics as a multi-line string for the mirror-plot corner overlay.
    """
    # Format None and NaN as "N/A"
    def _fmt(value) -> str:
        if value is None or (isinstance(value, float) and math.isnan(value)):
            return "N/A"
        return f"{value:.3f}"

    return (
        f"R² Match: {_fmt(metrics.get('R2m'))}\n"
        f"R² Binned: {_fmt(metrics.get('R2b'))}\n"
        f"Cosine: {_fmt(metrics.get('Cos'))}\n"
        f"Entropy: {_fmt(metrics.get('Ent'))}\n"
        f"Dice: {_fmt(metrics.get('Dice'))}\n"
        f"Jaccard: {_fmt(metrics.get('Jacc'))}\n"
        f"Shared: {_fmt(metrics.get('ShR'))}"
    )


# Internal metric keys (as produced by compute_metrics) -> the human-readable
# column names they appear under in the export spreadsheet.
METRIC_KEY_TO_COLUMN_NAME = {
    "R2m": "R² match",
    "R2b": "R² binned",
    "Cos": "Cosine",
    "Ent": "Entropy",
    "Dice": "Dice",
    "Jacc": "Jaccard",
    "ShR": "SharedRatio",
}