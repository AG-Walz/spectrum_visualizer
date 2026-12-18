"""Tests for the cached path resolution in build_mzml_to_matches_map (#120).

The grouping step must resolve each distinct path once, not once per PSM. The result
must stay the same as before: same keys, same drop rules, and same handling of
same-basename mzMLs in different folders (#58, #66, #85).
"""
import logging
from pathlib import Path

from psm_utils import PSM, Peptidoform, PSMList

from core.peptide_lookup import lookup_peptides
from core.spectra.spectrum_streaming import build_mzml_to_matches_map


def _key(path) -> str:
    return str(Path(path).resolve()).lower()


def _psm(run, spectrum_id, mzml_resolved="", idxml_path=""):
    psm = PSM(peptidoform=Peptidoform("PEPTIDEK/2"), spectrum_id=spectrum_id, run=run)
    if mzml_resolved:
        psm.metadata["mzml_resolved_path"] = mzml_resolved
    if idxml_path:
        psm.metadata["idxml_resolved_path"] = idxml_path
        psm.metadata["idxml_file"] = Path(idxml_path).name
    return psm


def _count_resolve_calls(monkeypatch):
    calls = [0]
    original = Path.resolve

    def counting_resolve(self, *args, **kwargs):
        calls[0] += 1
        return original(self, *args, **kwargs)

    monkeypatch.setattr(Path, "resolve", counting_resolve)
    return calls


def test_resolve_calls_do_not_grow_with_psm_count(monkeypatch):
    available = {
        _key("/illumina/sample.mzML"): Path("/illumina/sample.mzML"),
        _key("/pac/sample.mzML"): Path("/pac/sample.mzML"),
        _key("/data/other.mzML"): Path("/data/other.mzML"),
    }

    def grouped(n):
        psms = []
        for i in range(n):
            psms.append(_psm("sample", f"index={i}", mzml_resolved="/illumina/sample.mzML"))
            psms.append(_psm("sample", f"index={i}", idxml_path="/pac/sample.idXML"))
            psms.append(_psm("other", f"index={i}"))
        return {"PEPTIDEK": PSMList(psm_list=psms)}

    small, large = grouped(10), grouped(1000)
    calls = _count_resolve_calls(monkeypatch)
    build_mzml_to_matches_map(small, available)
    calls_small = calls[0]
    calls[0] = 0
    result = build_mzml_to_matches_map(large, available)
    assert calls[0] == calls_small
    assert {key: len(matches) for key, matches in result.items()} == {
        _key("/illumina/sample.mzML"): 1000,
        _key("/pac/sample.mzML"): 1000,
        _key("/data/other.mzML"): 1000,
    }


def test_same_run_different_idxml_folders_still_split():
    # One cache entry per (mzml_resolved_path, run, idxml_resolved_path): two PSMs with the
    # same run but idXMLs in different folders must still go to different mzMLs.
    available = {
        _key("/illumina/sample.mzML"): Path("/illumina/sample.mzML"),
        _key("/pac/sample.mzML"): Path("/pac/sample.mzML"),
    }
    grouped = {"PEPTIDEK": PSMList(psm_list=[
        _psm("sample", "index=1", idxml_path="/pac/sample.idXML"),
        _psm("sample", "index=2", idxml_path="/illumina/sample.idXML"),
        _psm("sample", "index=3", idxml_path="/pac/sample.idXML"),
    ])}
    result = build_mzml_to_matches_map(grouped, available)
    assert [psm.spectrum_id for psm, _ in result[_key("/pac/sample.mzML")]] == ["index=1", "index=3"]
    assert [psm.spectrum_id for psm, _ in result[_key("/illumina/sample.mzML")]] == ["index=2"]


def test_symlinked_mzml_path_resolves_to_target_key(tmp_path):
    target = tmp_path / "work" / "run.mzML"
    target.parent.mkdir()
    target.write_text("")
    link = tmp_path / "results" / "run.mzML"
    link.parent.mkdir()
    link.symlink_to(target)
    available = {_key(target): target}
    grouped = {"PEPTIDEK": PSMList(psm_list=[
        _psm("run", "index=1", mzml_resolved=str(link)),
        _psm("run", "index=2", mzml_resolved=str(target)),
    ])}
    result = build_mzml_to_matches_map(grouped, available)
    assert list(result) == [_key(target)]
    assert len(result[_key(target)]) == 2


def test_ambiguous_run_warns_once_and_drops_every_psm(caplog):
    available = {
        _key("/illumina/sample.mzML"): Path("/illumina/sample.mzML"),
        _key("/pac/sample.mzML"): Path("/pac/sample.mzML"),
    }
    grouped = {"PEPTIDEK": PSMList(psm_list=[
        _psm("sample", f"index={i}", idxml_path="/idx/sample.idXML") for i in range(50)
    ])}
    with caplog.at_level(logging.WARNING, logger="core.spectra.spectrum_streaming"):
        result = build_mzml_to_matches_map(grouped, available)
    assert result == {}
    ambiguous = [r for r in caplog.records if "ambiguous" in r.getMessage()]
    assert len(ambiguous) == 1
    assert any("dropped 50/50" in r.getMessage() for r in caplog.records)


def test_lookup_warns_once_per_ambiguous_run(tmp_path, caplog):
    # Two same-stem mzMLs of different size in different folders: the run is ambiguous.
    for folder, size in (("a", 1), ("b", 2)):
        (tmp_path / folder).mkdir()
        (tmp_path / folder / "sample.mzML").write_text("x" * size)
    psms = []
    for i in range(20):
        psm = PSM(peptidoform=Peptidoform("PEPTIDEK/2"), spectrum_id=f"index={i}", run="sample")
        psm.metadata["idxml_resolved_path"] = str(tmp_path / "idx" / "sample.idXML")
        psms.append(psm)
    mzmls = [str(tmp_path / "a" / "sample.mzML"), str(tmp_path / "b" / "sample.mzML")]
    with caplog.at_level(logging.WARNING, logger="core.peptide_lookup"):
        grouped = lookup_peptides(PSMList(psm_list=psms), ["PEPTIDEK"], mzml_paths=mzmls)
    assert len(grouped["PEPTIDEK"]) == 20
    assert all(not psm.metadata.get("mzml_resolved_path") for psm in grouped["PEPTIDEK"])
    assert len([r for r in caplog.records if "ambiguous" in r.getMessage()]) == 1


def test_grouping_reports_progress(monkeypatch):
    # #121: the grouping step reports a PSM counter, so the page does not sit at 0/N files
    import core.spectra.spectrum_streaming as streaming
    monkeypatch.setattr(streaming, "GROUPING_PROGRESS_INTERVAL", 10)
    available = {_key("/data/other.mzML"): Path("/data/other.mzML")}
    grouped = {"PEPTIDEK": PSMList(psm_list=[_psm("other", f"index={i}") for i in range(25)])}
    calls = []
    build_mzml_to_matches_map(grouped, available, progress_callback=lambda d, t: calls.append((d, t)))
    assert calls == [(0, 25), (10, 25), (20, 25), (25, 25)]
