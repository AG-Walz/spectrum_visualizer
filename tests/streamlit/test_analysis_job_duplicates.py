"""End-to-end test of the Load & Annotate job on synthetic files with duplicate inputs.

Checks #122 (duplicate paths and PSMs removed, and reported) and #121 (a grouping stage
before the mzML read, and a query total for the annotation stage).
"""
import pytest

from core.defaults import DEFAULTS
from core.pipeline import build_annotation_kwargs, build_koina_kwargs
from streamlit_app.utils.job_registry import AnalysisJob
from streamlit_app.views.load_annotate import load_annotate_actions as actions
from tests.synthetic_dataset import PEPTIDE, build_dataset


@pytest.fixture
def run_job(tmp_path, monkeypatch):
    dataset = build_dataset(tmp_path / "data")
    monkeypatch.setattr(actions, "IDXML_INDEX_DIR", tmp_path / "index")
    stored = {}
    monkeypatch.setattr(actions, "write_analysis_cache",
                        lambda workspace, values, settings: stored.update(values))
    getter = lambda key, default: default
    inputs = actions.AnalysisInputs(
        workspace=tmp_path / "ws", idxmls=dataset["idxmls"], mzmls=dataset["mzmls"],
        peptides=[PEPTIDE], workers=1, reference_substring="syn",
        annotation_kwargs=build_annotation_kwargs(getter),
        koina_kwargs={**build_koina_kwargs(getter), "koina_enabled": False},
        settings={},
    )
    job = AnalysisJob(job_id=1)
    phases = []
    original_progress = job.progress

    def recording_progress(phase, current=0, total=0, units=""):
        phases.append((phase, current, total))
        original_progress(phase, current, total, units)

    job.progress = recording_progress
    summary = actions._run_analysis_job(job, inputs)
    return summary, job, phases, stored


def test_duplicates_are_removed_and_reported(run_job):
    summary, job, _phases, stored = run_job
    assert "6 comparisons" in summary
    assert "Skipped 1 idXML path(s)" in summary
    assert "Removed 1 duplicate PSMs" in summary
    assert any("intermediate files" in warning and "1 PSM(s) come only" in warning
               for warning in job.warnings)
    comparison = stored["comparison_frame"]
    assert len(comparison) == 6
    assert len(comparison[["query_spectrum_id", "ref_spectrum_id"]].drop_duplicates()) == 6
    # The query PSM of scan=1 comes from the '*filtered*' idXML
    psm_frame = stored["psm_frame"].collect()
    query_scan_1 = psm_frame.filter(
        (psm_frame["spectrum_id"] == "scan=1") & (psm_frame["source_file"] == "query"))
    assert query_scan_1["idxml_file"].to_list() == ["query_pout_filtered.idXML"]
    assert psm_frame.height == 5


def test_grouping_stage_comes_before_the_mzml_read(run_job):
    _summary, _job, phases, _stored = run_job
    names = [phase for phase, _current, _total in phases]
    assert "Grouping PSMs by mzML file" in names
    assert names.index("Grouping PSMs by mzML file") < names.index("Reading mzML files")
    # The annotation stage counts query spectra (2), not all PSMs (5)
    annotation = [(current, total) for phase, current, total in phases
                  if phase == "Annotating and comparing spectra"]
    assert annotation[0] == (0, 2) and annotation[-1] == (2, 2)
