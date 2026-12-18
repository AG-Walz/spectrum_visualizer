"""Load & Annotate action layer — called by load_annotate_page.py (and the Setup peptide picker).

The analysis (core.pipeline.analysis_job) runs as a separate job process (core.jobs, through
streamlit_app.utils.job_registry), so it continues while the user changes pages and after a
server restart: index the idXMLs (only files not indexed yet), look up the target peptides,
then stream, annotate and compare their spectra, and write the results to the workspace
analysis cache. Every page reloads that cache when the job finishes. Previous results are
replaced only when a run succeeds.
"""
from __future__ import annotations

import logging
from pathlib import Path

import streamlit as st

from streamlit_app.utils.job_registry import job_key_for, start_job
from streamlit_app.utils.progress_tracker import progress_status
from streamlit_app.utils.state import IDXML_INDEX_DIR, get_param, save_params
from streamlit_app.utils.page_state import analysis_settings
from core.defaults import DEFAULTS
from core.pipeline import build_annotation_kwargs, build_koina_kwargs
from core.pipeline.analysis_job import (  # noqa: F401  (lookup_from_index: used by the page)
    ANALYSIS_TARGET, AnalysisInputs, lookup_from_index,
)
from core.idxml_index import ensure_idxml_index, missing_from_index
from core.peptide_lookup import find_mzml_files

logger = logging.getLogger(__name__)


def index_idxmls(idxmls: list[str], workers: int) -> tuple[list, list[str]]:
    """Make sure every idXML has an up-to-date index; return (index_files, errors).
    Only files not indexed yet are parsed, under a live progress bar; when all are indexed
    this returns at once without drawing anything. Used by the Setup peptide picker.
    """
    errors: list[str] = []
    missing = missing_from_index(idxmls, IDXML_INDEX_DIR)
    if not missing:
        return ensure_idxml_index(idxmls, IDXML_INDEX_DIR, error_callback=errors.append), errors
    workers = max(1, min(workers, len(missing)))
    with progress_status(f"Indexing {len(missing)} idXML file(s) ({workers} workers)...") as tracker:
        index_files = ensure_idxml_index(
            idxmls, IDXML_INDEX_DIR, workers=workers,
            progress_callback=lambda done, total, _message: tracker.update(done, total, units="files"),
            error_callback=errors.append,
        )
        if errors:
            tracker.finalize(f"Indexed {len(missing)} idXML file(s) with {len(errors)} warnings",
                             state="error")
        else:
            tracker.finalize(f"Indexed {len(missing)} idXML file(s)")
    return index_files, errors


def add_missing_mzmls(params: dict, run_names: list[str], idxmls: list[str]) -> str:
    """Find mzML files for runs that no selected mzML matches, add the unambiguous ones to the
    selection (and params.json), and return a one-line report for the page.
    Searches the Setup mzML folder and, for each idXML, the folder above its own (pipeline
    layouts often keep idXML and mzML in sibling folders).
    """
    search_dirs = [get_param(params, "mzml_browser_dir", "")] + [
        str(Path(path).parent.parent) for path in idxmls]
    found, complete = find_mzml_files(run_names, [d for d in search_dirs if d and Path(d).is_dir()])
    selected = list(get_param(params, "selected_mzmls", []))
    added = [paths[0] for paths in found.values() if len(paths) == 1 and paths[0] not in selected]
    ambiguous = sorted(run for run, paths in found.items() if len(paths) > 1)
    missing = sorted(run for run, paths in found.items() if not paths)
    if added:
        st.session_state["selected_mzmls"] = selected + added
        save_params(params)

    report = [f"Added {len(added)} mzML file(s)."]
    if ambiguous:
        report.append(f"{len(ambiguous)} run(s) match several files; select the right one on "
                      f"the Setup page: {', '.join(ambiguous[:5])}.")
    if missing:
        report.append(f"No file found for {len(missing)} run(s): {', '.join(missing[:5])}.")
    if not complete:
        report.append("The search stopped early because the folders are very large; "
                      "point the Setup mzML browser at a smaller folder.")
    return " ".join(report)


def show_messages(messages: list[str], label: str) -> None:
    """Collapse warnings into one expander (first 20 shown) so they never flood the page."""
    if not messages:
        return
    with st.expander(f"{len(messages)} {label}", expanded=False):
        for message in messages[:20]:
            st.caption(message)
        if len(messages) > 20:
            st.caption(f"... and {len(messages) - 20} more")


def analysis_job_key() -> str:
    """Job-registry key of the active workspace (one analysis job per workspace)."""
    return job_key_for(st.session_state.workspace)


def start_analysis(params: dict, idxmls: list[str], peptides: list[str]) -> bool:
    """Start the analysis as a separate job process; False when this workspace already runs one."""
    getter = lambda key, default: get_param(params, key, default)
    inputs = AnalysisInputs(
        workspace=Path(st.session_state.workspace).resolve(),
        idxmls=list(idxmls),
        mzmls=list(get_param(params, "selected_mzmls", [])),
        peptides=list(peptides),
        workers=int(get_param(params, "workers", DEFAULTS.workers)),
        reference_substring=get_param(params, "reference_substring", ""),
        annotation_kwargs=build_annotation_kwargs(getter),
        koina_kwargs=build_koina_kwargs(getter),
        settings=analysis_settings(params),
        index_dir=IDXML_INDEX_DIR,
    )
    return start_job(analysis_job_key(), ANALYSIS_TARGET, inputs) is not None
