"""Tests for core.duplicates: duplicate idXML paths and duplicate PSMs (#122)."""
from pathlib import Path

from psm_utils import PSM, Peptidoform, PSMList

from core.duplicates import (
    deduplicate_psms,
    idxml_selection_warning,
    is_final_result,
    unique_resolved_paths,
)


def _psm(spectrum_id, idxml, mzml="/data/run1.mzML", peptidoform="PEPTIDEK/2", run="run1", score=0.0):
    psm = PSM(peptidoform=Peptidoform(peptidoform), spectrum_id=spectrum_id, run=run, score=score)
    psm.metadata["idxml_resolved_path"] = idxml
    psm.metadata["idxml_file"] = Path(idxml).name
    if mzml:
        psm.metadata["mzml_resolved_path"] = mzml
    return psm


def test_unique_resolved_paths_drops_symlinks(tmp_path):
    target = tmp_path / "work" / "a_pout_filtered.idXML"
    target.parent.mkdir()
    target.write_text("x")
    link = tmp_path / "results" / "a_pout_filtered.idXML"
    link.parent.mkdir()
    link.symlink_to(target)
    other = tmp_path / "results" / "b.idXML"
    other.write_text("y")
    kept, removed = unique_resolved_paths([str(link), str(other), str(target), str(link)])
    assert kept == [str(link), str(other)]
    assert removed == [(str(target), str(link)), (str(link), str(link))]


def test_deduplicate_prefers_filtered_and_keeps_order():
    psms = [
        _psm("scan=1", "/s/comet.idXML", score=1.0),
        _psm("scan=2", "/s/comet.idXML"),
        _psm("scan=1", "/s/x_pout_filtered.idXML", score=2.0),
        _psm("scan=1", "/s/merger.idXML"),
        _psm("scan=3", "/s/x_pout_filtered.idXML"),
    ]
    result, report = deduplicate_psms({"PEPTIDEK": PSMList(psm_list=psms)})
    kept = list(result["PEPTIDEK"])
    assert [psm.spectrum_id for psm in kept] == ["scan=1", "scan=2", "scan=3"]
    # scan=1 is kept from the filtered file, at the position of its first copy
    assert kept[0].metadata["idxml_file"] == "x_pout_filtered.idXML"
    assert kept[0].score == 2.0
    assert (report.total_psms, report.unique_psms, report.removed_psms) == (5, 3, 2)
    assert report.files_with_duplicates == 2
    assert report.intermediate_files == ["/s/comet.idXML", "/s/merger.idXML"]
    # scan=2 exists only in comet.idXML (an intermediate file of the same search)
    assert report.intermediate_only_psms == 1
    assert "Removed 2 duplicate PSMs" in report.summary()
    assert report.warnings() and "intermediate" in report.warnings()[0]


def test_different_file_charge_or_peptidoform_is_not_a_duplicate():
    psms = [
        _psm("scan=1", "/s/a.idXML", mzml="/data/run1.mzML"),
        _psm("scan=1", "/s/a.idXML", mzml="/data/run2.mzML", run="run2"),
        _psm("scan=1", "/s/a.idXML", peptidoform="PEPTIDEK/3"),
    ]
    result, report = deduplicate_psms({"PEPTIDEK": PSMList(psm_list=psms)})
    assert len(result["PEPTIDEK"]) == 3
    assert report.removed_psms == 0
    assert report.summary() == ""
    assert report.warnings() == []


def test_symlinked_mzml_counts_as_same_file(tmp_path):
    target = tmp_path / "work" / "run1.mzML"
    target.parent.mkdir()
    target.write_text("")
    link = tmp_path / "results" / "run1.mzML"
    link.parent.mkdir()
    link.symlink_to(target)
    psms = [
        _psm("scan=1", "/s/a_filtered.idXML", mzml=str(link)),
        _psm("scan=1", "/w/a_filtered.idXML", mzml=str(target)),
    ]
    result, report = deduplicate_psms({"PEPTIDEK": PSMList(psm_list=psms)})
    assert len(result["PEPTIDEK"]) == 1
    assert report.removed_psms == 1
    assert report.warnings() == []  # both copies are final results


def test_unresolved_psms_from_different_folders_stay_apart():
    psms = [
        _psm("scan=1", "/illumina/a.idXML", mzml=""),
        _psm("scan=1", "/pac/a.idXML", mzml=""),
        _psm("scan=1", "/pac/b.idXML", mzml=""),
    ]
    result, report = deduplicate_psms({"PEPTIDEK": PSMList(psm_list=psms)})
    assert len(result["PEPTIDEK"]) == 2
    assert report.removed_psms == 1


def test_duplicate_paths_go_into_the_summary():
    _, report = deduplicate_psms({}, duplicate_paths=[("/r/a.idXML", "/w/a.idXML")])
    assert "Skipped 1 idXML path(s)" in report.summary()


def test_selection_warning_only_for_a_mix():
    assert idxml_selection_warning(["/s/a_pout_filtered.idXML", "/s/b_pout_filtered.idXML"]) == ""
    assert idxml_selection_warning(["/s/comet.idXML", "/s/merger.idXML"]) == ""
    warning = idxml_selection_warning(["/s/a_pout_filtered.idXML", "/s/comet.idXML", "/s/merger.idXML"])
    assert "2 of the 3 selected idXML files" in warning
    assert is_final_result("/x/A_POUT_FILTERED.idXML")
    assert not is_final_result("/filtered/comet.idXML")  # the folder name does not count
