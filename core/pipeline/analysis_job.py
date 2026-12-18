"""The Load & Annotate analysis as one job: index, look up, deduplicate, stream, annotate,
compare, and write the workspace analysis cache.

Front-end neutral (no Streamlit import). A front end builds AnalysisInputs from its own
settings and starts `run_analysis` through core.jobs.start_job, which runs it in a separate
process. Used by streamlit_app.views.load_annotate; a Dash front end can use it the same way.
"""
from __future__ import annotations

import copy
import logging
from dataclasses import dataclass
from pathlib import Path

from core.analysis_cache import write_analysis_cache
from core.dataframes import build_psm_table, build_visualization_frames
from core.duplicates import deduplicate_psms, unique_resolved_paths
from core.helpers import format_time
from core.idxml_index import (
    DEFAULT_INDEX_DIR, ensure_idxml_index, load_indexed_psms, missing_from_index,
)
from core.jobs import JobFailed
from core.peptide_lookup import lookup_peptides
from core.pipeline.kwargs_builders import build_annotation_kwargs, build_koina_kwargs  # noqa: F401
from core.pipeline.load_annotate import build_comparison_frame, run_streaming_annotation

logger = logging.getLogger(__name__)

# core.jobs.start_job target of the analysis
ANALYSIS_TARGET = "core.pipeline.analysis_job:run_analysis"


def lookup_from_index(index_files: list, peptides: list[str], mzmls: list[str]) -> dict:
    """Return {peptidoform: PSMList} for the target peptides, read from the idXML index.
    Only the target-peptide rows are unpickled; grouping and mzML resolution as in core.
    """
    return lookup_peptides(load_indexed_psms(index_files, peptides), peptides, mzml_paths=mzmls)


@dataclass(frozen=True)
class AnalysisInputs:
    """Everything the job needs, resolved by the front end before the start (the job
    process reads no front-end state)."""
    workspace: Path
    idxmls: list[str]
    mzmls: list[str]
    peptides: list[str]
    workers: int
    reference_substring: str
    annotation_kwargs: dict
    koina_kwargs: dict
    settings: dict
    index_dir: Path = DEFAULT_INDEX_DIR


def run_analysis(job, inputs: AnalysisInputs) -> str:
    """Job body: index, look up, stream + annotate, then write the analysis cache.
    job is a core.jobs.JobReporter (or any object with progress, warn and elapsed).
    job.progress raises JobCancelled after a cancel request. Returns the one-line summary.
    Raises JobFailed when there is nothing to store.
    """
    # Step 1: index the idXMLs not indexed yet, then look up the target peptides. A path
    # that points to an already selected file (symlink) is read only once (#122).
    idxmls, duplicate_paths = unique_resolved_paths(inputs.idxmls)
    missing = missing_from_index(idxmls, inputs.index_dir)
    job.progress("Indexing idXML files", 0, len(missing), "files")
    index_files = ensure_idxml_index(
        idxmls, inputs.index_dir, workers=max(1, min(inputs.workers, len(missing) or 1)),
        progress_callback=lambda done, total, _message: job.progress(
            "Indexing idXML files", done, total, "files"),
        error_callback=job.warn,
    )
    job.progress("Looking up peptides")
    peptidoform_psms = lookup_from_index(index_files, inputs.peptides, inputs.mzmls)
    if not peptidoform_psms:
        raise JobFailed("None of the target peptides is in the selected idXML files. "
                        "The previous results (if any) are unchanged.")

    # Keep one PSM per (mzML file, spectrum, peptidoform): the same spectrum is often in
    # several idXML files of one search. Its comparison values are the same for each copy.
    job.progress("Removing duplicate PSMs")
    peptidoform_psms, duplicate_report = deduplicate_psms(peptidoform_psms, duplicate_paths)
    if duplicate_report.summary():
        logger.info(duplicate_report.summary())
    for warning in duplicate_report.warnings():
        logger.warning(warning)
        job.warn(warning)

    # Step 2: deep-copy peptidoforms (workers mutate metadata) and build the PSM table
    peptidoform_psms_copy = copy.deepcopy(peptidoform_psms)
    psm_frame, psm_lookup = build_psm_table(peptidoform_psms_copy)
    total_psms = sum(len(psm_list) for psm_list in peptidoform_psms_copy.values())
    # File phase total: the number of mzMLs the lookup resolved PSMs to
    total_files = max(1, len({
        psm.metadata.get("mzml_resolved_path")
        for psm_list in peptidoform_psms_copy.values() for psm in psm_list
        if psm.metadata.get("mzml_resolved_path")
    }))
    files_done = [0]

    def on_file_complete(name, loaded, not_found) -> None:
        files_done[0] += 1
        logger.info(f"Completed {Path(name).name}: {loaded} loaded, {not_found} not found")
        job.progress("Reading mzML files", min(files_done[0], total_files), total_files, "files")

    def on_grouping_progress(done: int, total: int) -> None:
        job.progress("Grouping PSMs by mzML file", done, total, "PSMs")
        if done == total:
            job.progress("Reading mzML files", 0, total_files, "files")

    def on_error(error: str) -> None:
        logger.error(f"Streaming error: {error}")
        job.warn(error)

    # Step 3: group the PSMs by mzML file, stream spectra (reading files), then annotate
    # and score each query. Each step reports its own progress, so the page never sits
    # at "0/N files" while an earlier step works (#121).
    query_total = [total_psms]

    def on_queries_loaded(count: int) -> None:
        query_total[0] = max(1, count)
        job.progress("Annotating and comparing spectra", 0, query_total[0], "spectra")

    job.progress("Grouping PSMs by mzML file", 0, total_psms, "PSMs")
    annotated_queries, reference_store, comparison_rows = run_streaming_annotation(
        peptidoform_psms=peptidoform_psms_copy,
        mzml_paths=inputs.mzmls,
        reference_substring=inputs.reference_substring,
        psm_lookup=psm_lookup,
        annotation_kwargs=inputs.annotation_kwargs,
        koina_kwargs=inputs.koina_kwargs,
        workers=inputs.workers,
        on_progress=lambda count: job.progress(
            "Annotating and comparing spectra", count, query_total[0], "spectra"),
        on_file_complete=on_file_complete,
        on_error=on_error,
        on_grouping_progress=on_grouping_progress,
        on_queries_loaded=on_queries_loaded,
    )
    if not annotated_queries:
        raise JobFailed("No spectra could be loaded. The previous results (if any) are unchanged.")

    # Step 4: build the visualization frames (query AND reference spectra, #94) and swap the
    # new results into the analysis cache. Last cancel point is here, before anything is written.
    job.progress("Saving results")
    frames = build_visualization_frames(
        annotated_queries, psm_frame=psm_frame, reference_store=reference_store)
    write_analysis_cache(inputs.workspace, {
        "psm_frame": psm_frame,
        "peaks_frame": frames["peaks"],
        "sequence_frame": frames["sequence"],
        "heatmap_frame": frames["heatmap"],
        "comparison_frame": build_comparison_frame(comparison_rows),
        "psm_lookup": psm_lookup,
        "annotated_queries": {
            psm_id: (query_psm, annotated_peaks_frame)
            for psm_id, query_psm, annotated_peaks_frame in annotated_queries
        },
        "reference_store": reference_store,
        "peptidoform_psms": peptidoform_psms,
    }, inputs.settings)
    summary = (f"Loaded {len(annotated_queries)} spectra and {len(comparison_rows)} "
               f"comparisons in {format_time(job.elapsed)}.")
    return f"{summary} {duplicate_report.summary()}".strip()
