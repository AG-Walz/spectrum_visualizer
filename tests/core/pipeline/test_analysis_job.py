"""End-to-end tests of the Load & Annotate job (core.pipeline.analysis_job) on synthetic files.

Checks #122 (duplicate paths and PSMs removed, and reported), #121 (a grouping stage
before the mzML read, and a query total for the annotation stage) and #123 (the job runs
as a separate process through core.jobs and writes the analysis cache).
"""
import time

import pytest

from core.analysis_cache import ANALYSIS_CACHE_DIR
from core.jobs import DONE, JobState, read_job, start_job
from core.pipeline import build_annotation_kwargs, build_koina_kwargs
from core.pipeline import analysis_job as actions
from tests.synthetic_dataset import PEPTIDE, build_dataset


class RecordingReporter:
    """Stands in for core.jobs.JobReporter and records every progress call."""

    def __init__(self):
        self.phases = []
        self.warnings = []
        self.started = time.time()

    @property
    def elapsed(self):
        return time.time() - self.started

    def progress(self, phase, current=0, total=0, units=""):
        self.phases.append((phase, current, total))

    def warn(self, message):
        self.warnings.append(message)


def _inputs(tmp_path, dataset):
    getter = lambda key, default: default
    return actions.AnalysisInputs(
        workspace=tmp_path / "ws", idxmls=dataset["idxmls"], mzmls=dataset["mzmls"],
        peptides=[PEPTIDE], workers=1, reference_substring="syn",
        annotation_kwargs=build_annotation_kwargs(getter),
        koina_kwargs={**build_koina_kwargs(getter), "koina_enabled": False},
        settings={}, index_dir=tmp_path / "index",
    )


@pytest.fixture
def run_job(tmp_path, monkeypatch):
    dataset = build_dataset(tmp_path / "data")
    stored = {}
    monkeypatch.setattr(actions, "write_analysis_cache",
                        lambda workspace, values, settings: stored.update(values))
    job = RecordingReporter()
    summary = actions.run_analysis(job, _inputs(tmp_path, dataset))
    return summary, job, job.phases, stored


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


def test_analysis_runs_as_a_separate_process(tmp_path):
    # The same call a Streamlit page or a Dash callback makes
    dataset = build_dataset(tmp_path / "data")
    workspace = tmp_path / "ws"
    workspace.mkdir()
    state = start_job(workspace, actions.ANALYSIS_TARGET, _inputs(tmp_path, dataset))
    assert isinstance(state, JobState) and state.pid
    for _ in range(1200):
        state = read_job(workspace)
        if not state.is_running:
            break
        time.sleep(0.1)
    assert state.status == DONE, state.error_traceback
    assert "6 comparisons" in state.summary
    assert any("intermediate files" in warning for warning in state.warnings)
    assert (workspace / ANALYSIS_CACHE_DIR / "meta.json").exists()


def test_same_native_id_in_two_runs_gets_two_psm_ids(tmp_path, monkeypatch):
    # #129: query.mzML and query2.mzML both hold scan=1 and scan=2 of PEPTIDEK/2
    dataset = build_dataset(tmp_path / "data", second_query_run=True)
    stored = {}
    monkeypatch.setattr(actions, "write_analysis_cache",
                        lambda workspace, values, settings: stored.update(values))
    summary = actions.run_analysis(RecordingReporter(), _inputs(tmp_path, dataset))
    assert "Loaded 4 spectra and 12 comparisons" in summary
    assert len(stored["annotated_queries"]) == 4
    comparison = stored["comparison_frame"]
    assert comparison.groupby("psm_id")["Query"].nunique().max() == 1
    assert comparison["psm_id"].nunique() == 4
    assert len(stored["psm_lookup"]) == stored["psm_frame"].collect().height == 7
