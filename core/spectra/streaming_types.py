"""Streaming carrier types + PSM helpers for the mzML loader (split out so
callers can import the types without pulling in pyopenms). The carrier the
pipeline streams is the psm_utils PSM itself, with its peaks attached to
psm.spectrum; these dataclasses just bundle it with its peptidoform.
"""
from dataclasses import dataclass
from typing import List, Tuple

from psm_utils import PSM


def source_label(psm) -> str:
    """Return the run name for plot titles / picker tables, read off the PSM.
    Koina references carry run="Koina:<model>"; falls back to "Koina" when unset.
    """
    return psm.run or "Koina"


@dataclass
class StreamingResult:
    """Single query spectrum (a carrier PSM) plus its peptidoform key and the
    matching reference PSMs (yielded by load_spectra_streaming and consumed by
    core.pipeline.load_annotate.process_query_result).
    """
    query_psm: PSM
    reference_psms: List[PSM]
    peptidoform: str


@dataclass
class LoadResult:
    """Per-file output from _load_spectra_from_mzml;
    peptidoform_psm_pairs is [(peptidoform, PSM), ...] so the orchestrator can
    extract each spectrum (carrier PSM) by peptidoform without rescanning.
    """
    display_name: str
    is_reference: bool
    peptidoform_psm_pairs: List[Tuple[str, PSM]]
    loaded_count: int
    not_found_count: int
    errors: List[str]


def psm_lookup_key(psm: PSM) -> str:
    """Return "mzML|spectrum_id|peptidoform/charge", the stable per-PSM key for joining the
    peaks/sequence/PSM DataFrames. mzML is the resolved mzML path of the PSM, or its run
    name when it has none. Native spectrum IDs (for example "scan=2915") repeat in every
    run, so a key without the file gave two spectra of different runs one PSM id (#129).
    The key has the same fields as the duplicate-PSM key of core.duplicates.
    """
    source = (psm.metadata or {}).get("mzml_resolved_path") or psm.run or ""
    return f"{source}|{psm.spectrum_id}|{psm.peptidoform}"
