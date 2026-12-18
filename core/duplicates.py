"""Duplicate inputs: the same idXML file selected twice, and the same PSM in several idXMLs (#122).

A search pipeline writes the same spectra into many idXML files: the intermediate files of
one search (comet, merger, feature_extractor, percolator, ...) and the final, FDR-filtered
file (`*filtered*`). Nextflow also links `results/` files to copies in `work/`. When the user
selects all of them, the app loads, annotates and compares the same spectrum many times.

- `unique_resolved_paths` removes selected paths that point to the same file (symlinks).
- `deduplicate_psms` keeps one PSM for each (mzML file, spectrum, peptidoform with charge).
  It prefers the PSM from a `*filtered*` idXML. The comparison of one spectrum gives the
  same values for each copy, so the comparison results do not change; only the copies go.
- `DuplicateReport` tells the user what was removed and why.
- `idxml_selection_warning` warns before a run when the selection mixes final results
  (`*filtered*`) with other idXML files, which are often intermediate files of the same search.

Called by cli.main and streamlit_app.views.load_annotate.
"""
from __future__ import annotations

import os
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

from psm_utils import PSM, PSMList

FINAL_RESULT_MARKER = "filtered"


def is_final_result(idxml_path: str) -> bool:
    """True when the idXML file name marks a final, FDR-filtered result (`*filtered*`)."""
    return FINAL_RESULT_MARKER in Path(idxml_path or "").name.lower()


def unique_resolved_paths(paths: Iterable[str]) -> Tuple[List[str], List[Tuple[str, str]]]:
    """Remove paths that resolve to the same file as an earlier path.
    Returns (kept, removed): kept holds the first path of each file, as given; removed holds
    (removed_path, kept_path) pairs. A path that cannot be resolved is kept as it is.
    """
    kept: List[str] = []
    removed: List[Tuple[str, str]] = []
    first_path_of: Dict[str, str] = {}
    for path in paths:
        try:
            real_path = os.path.realpath(path)
        except OSError:
            real_path = path
        if real_path in first_path_of:
            removed.append((path, first_path_of[real_path]))
            continue
        first_path_of[real_path] = path
        kept.append(path)
    return kept, removed


@dataclass
class DuplicateReport:
    """What deduplicate_psms removed, and the facts the user needs to judge the selection."""
    total_psms: int = 0
    unique_psms: int = 0
    # idXML files that contributed at least one removed copy
    files_with_duplicates: int = 0
    # Files without "filtered" in the name that share spectra with a "filtered" file
    intermediate_files: List[str] = field(default_factory=list)
    # Unique PSMs that come only from such intermediate files (no final-result copy)
    intermediate_only_psms: int = 0
    # Selected paths removed because they point to an already selected file
    duplicate_paths: List[Tuple[str, str]] = field(default_factory=list)

    @property
    def removed_psms(self) -> int:
        return self.total_psms - self.unique_psms

    def summary(self) -> str:
        """One line for the run summary and the CLI log; empty when nothing was removed."""
        parts = []
        if self.duplicate_paths:
            parts.append(f"Skipped {len(self.duplicate_paths)} idXML path(s) that point to an "
                         f"already selected file (symlinks).")
        if self.removed_psms:
            parts.append(
                f"Removed {self.removed_psms:,} duplicate PSMs: {self.total_psms:,} PSMs are "
                f"{self.unique_psms:,} unique spectra (same mzML file, spectrum and peptidoform). "
                f"The copies come from {self.files_with_duplicates} idXML file(s) that contain "
                f"the same spectra. The PSM from a `*{FINAL_RESULT_MARKER}*` idXML is kept.")
        return " ".join(parts)

    def warnings(self) -> List[str]:
        """Warnings about the selection itself (mixed intermediate and final files)."""
        if not self.intermediate_files:
            return []
        examples = ", ".join(Path(path).name for path in self.intermediate_files[:3])
        return [
            f"{len(self.intermediate_files)} selected idXML file(s) without "
            f"'{FINAL_RESULT_MARKER}' in the name contain the same spectra as "
            f"`*{FINAL_RESULT_MARKER}*` files (for example {examples}). They are probably "
            f"intermediate files of the same search. {self.intermediate_only_psms:,} PSM(s) "
            f"come only from these files and are probably not FDR-filtered. Select only the "
            f"`*{FINAL_RESULT_MARKER}*` files to use the final results only."
        ]


def _spectrum_key(psm: PSM, real_paths: Dict[str, str]) -> tuple:
    """Identity of a PSM's spectrum and peptidoform: (mzML file, spectrum id, peptidoform/charge).
    The mzML file is the real path of the resolved mzML, so a symlinked copy counts as the
    same file. A PSM without a resolved mzML uses its run name and idXML folder instead, so
    unresolved PSMs from different folders never merge.
    """
    metadata = psm.metadata
    mzml_path = metadata.get("mzml_resolved_path") or ""
    if mzml_path:
        real_path = real_paths.get(mzml_path)
        if real_path is None:
            # Cached: a large run has many PSMs but few distinct mzML paths
            real_path = real_paths[mzml_path] = os.path.realpath(mzml_path)
        source = ("mzml", real_path)
    else:
        source = ("run", (psm.run or "").lower(),
                  str(Path(metadata.get("idxml_resolved_path", "") or "").parent))
    return source, psm.spectrum_id, str(psm.peptidoform)


def _idxml_of(psm: PSM) -> str:
    metadata = psm.metadata
    return metadata.get("idxml_resolved_path") or metadata.get("idxml_file") or ""


def deduplicate_psms(
    peptidoform_psms: Dict[str, PSMList],
    duplicate_paths: Optional[List[Tuple[str, str]]] = None,
) -> Tuple[Dict[str, PSMList], DuplicateReport]:
    """Keep one PSM for each (mzML file, spectrum, peptidoform with charge); return (psms, report).
    The kept PSM is the first one from a '*filtered*' idXML, else the first one. It takes the
    position of the first copy, so the order of the remaining PSMs does not change.
    duplicate_paths (from unique_resolved_paths) is only copied into the report.
    """
    real_paths: Dict[str, str] = {}
    report = DuplicateReport(duplicate_paths=list(duplicate_paths or []))
    deduplicated: Dict[str, PSMList] = {}
    files_with_duplicates: set = set()
    intermediate_files: Dict[str, None] = {}
    intermediate_only = 0

    for peptidoform, psm_list in peptidoform_psms.items():
        groups: Dict[tuple, List[PSM]] = {}
        for psm in psm_list:
            report.total_psms += 1
            groups.setdefault(_spectrum_key(psm, real_paths), []).append(psm)

        kept_psms: List[PSM] = []
        for copies in groups.values():
            final = [psm for psm in copies if is_final_result(_idxml_of(psm))]
            kept = final[0] if final else copies[0]
            kept_psms.append(kept)
            if len(copies) > 1:
                files_with_duplicates.update(_idxml_of(psm) for psm in copies if psm is not kept)
            if final:
                for psm in copies:
                    if not is_final_result(_idxml_of(psm)):
                        intermediate_files.setdefault(_idxml_of(psm))
        deduplicated[peptidoform] = PSMList(psm_list=kept_psms)
        report.unique_psms += len(kept_psms)

    # A kept PSM from an intermediate file has no final-result copy: probably not FDR-filtered
    for psm_list in deduplicated.values():
        intermediate_only += sum(1 for psm in psm_list if _idxml_of(psm) in intermediate_files)
    report.files_with_duplicates = len(files_with_duplicates)
    report.intermediate_files = sorted(intermediate_files)
    report.intermediate_only_psms = intermediate_only
    return deduplicated, report


def idxml_selection_warning(idxml_paths: List[str]) -> str:
    """Warn before a run when the selection mixes '*filtered*' idXMLs with other idXMLs.
    The check uses the file names only, so it is fast. It returns "" when all selected files
    are final results, or when none is (then the app cannot tell which are intermediate).
    """
    final = [path for path in idxml_paths if is_final_result(path)]
    others = len(idxml_paths) - len(final)
    if not final or not others:
        return ""
    return (
        f"{others} of the {len(idxml_paths)} selected idXML files have no "
        f"'{FINAL_RESULT_MARKER}' in the name. If they come from the same searches as the "
        f"{len(final)} `*{FINAL_RESULT_MARKER}*` files, they are intermediate files: they hold "
        f"the same spectra again, and most of their PSMs are not FDR-filtered. The run removes "
        f"duplicate PSMs, but PSMs that occur only in intermediate files stay in the results."
    )
