"""Workspace analysis cache: the files one Load & Annotate run writes for every page to read.

Front-end neutral (no Streamlit import), so that the analysis job process and any front end
(the Streamlit app now, a Dash app later) share one writer. The Streamlit reader stays in
streamlit_app.utils.page_state, which imports the names below.
"""
import json
import logging
import os
import pickle
import shutil
import uuid
from datetime import datetime
from pathlib import Path

import pandas as pd

logger = logging.getLogger(__name__)

ANALYSIS_CACHE_DIR = "analysis_cache"

# Keys whose values are Polars LazyFrames (saved as Parquet)
_LAZYFRAME_KEYS = ("psm_frame", "peaks_frame", "sequence_frame", "heatmap_frame")

# Keys whose values are pickle-safe Python objects
_PICKLE_KEYS = ("annotated_queries", "reference_store", "peptidoform_psms")

# On-disk cache layout version. Bump whenever the pickled object shape changes
# (e.g. PSMs gaining their peak arrays in the PSMList-native migration) so caches
# written by an older code version are cleared and regenerated from inputs rather
# than hydrating semantically-stale objects. Distinct from the runtime
# "cache_version" re-render counter in session state.
# 2: PSM frame gained retention_time and the comparison frame gained rt_delta (#113).
# 3: psm_lookup keys contain the mzML file and the charge (#129).
CACHE_SCHEMA_VERSION = 3


def write_analysis_cache(workspace: Path, values: dict, settings: dict | None) -> int:
    """Write one run's results as the workspace's analysis cache; return its cache_version.
    values holds the session-state keys (psm_frame, peaks_frame, ..., comparison_frame,
    psm_lookup, annotated_queries, reference_store, peptidoform_psms). No session state is
    read, so the background job thread can call it. Files go to a staging folder that then
    replaces analysis_cache/, so a reader never sees a half-written cache.
    """
    cache_dir = Path(workspace) / ANALYSIS_CACHE_DIR
    try:
        previous_version = json.loads((cache_dir / "meta.json").read_text()).get("cache_version", 0)
    except (OSError, ValueError):
        previous_version = 0
    run_id = uuid.uuid4().hex
    staging = cache_dir.with_name(f"{ANALYSIS_CACHE_DIR}.staging-{run_id[:8]}")
    # No parents=True: if the workspace was deleted during the run, fail instead of
    # bringing the deleted workspace back with only an analysis cache in it.
    staging.mkdir()
    cache_version = previous_version + 1
    # "settings" and "run_id" are additive (readers that do not know them ignore them), so
    # no schema bump. run_id is unique per run, unlike cache_version, which restarts at 1
    # in every new workspace.
    metadata = {
        "saved_at": datetime.now().isoformat(),
        "cache_version": cache_version,
        "schema_version": CACHE_SCHEMA_VERSION,
        "settings": settings,
        "run_id": run_id,
    }
    try:
        _write_cache_files(staging, values, metadata)
    except BaseException:
        shutil.rmtree(staging, ignore_errors=True)
        raise

    # Swap: retire the previous cache, move the new one in, then delete the retired one
    retired = cache_dir.with_name(f"{ANALYSIS_CACHE_DIR}.old-{run_id[:8]}")
    if cache_dir.exists():
        os.replace(cache_dir, retired)
    os.replace(staging, cache_dir)
    shutil.rmtree(retired, ignore_errors=True)
    logger.info("Analysis cache saved to %s (version %d)", cache_dir, cache_version)
    return cache_version


def _write_cache_files(staging: Path, values: dict, metadata: dict) -> None:
    """Write every cache file of one run into staging; meta.json last."""
    # Polars LazyFrames -> Parquet (collect each frame to materialise it for write)
    for key in _LAZYFRAME_KEYS:
        frame = values.get(key)
        if frame is not None:
            frame.collect().write_parquet(staging / f"{key}.parquet")

    # comparison_frame (pandas) -> Parquet; write an empty frame as a placeholder for "no metrics"
    comparison_frame = values.get("comparison_frame")
    if comparison_frame is not None and not comparison_frame.empty:
        comparison_frame.to_parquet(staging / "comparison_frame.parquet")
    elif comparison_frame is not None:
        pd.DataFrame().to_parquet(staging / "comparison_frame.parquet")

    # psm_lookup dict (spectrum-id -> PSM metadata) -> JSON
    if values.get("psm_lookup") is not None:
        with open(staging / "psm_lookup.json", "w") as handle:
            json.dump(values["psm_lookup"], handle)

    # Complex Python objects (annotated_queries, reference_store, peptidoform_psms) -> pickle
    for key in _PICKLE_KEYS:
        if values.get(key) is not None:
            with open(staging / f"{key}.pkl", "wb") as handle:
                pickle.dump(values[key], handle, protocol=pickle.HIGHEST_PROTOCOL)

    # Metadata marker, written last. Its mtime keys _read_analysis_cache and tells every
    # session that a new version exists.
    with open(staging / "meta.json", "w") as handle:
        json.dump(metadata, handle)
