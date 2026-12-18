"""Tests for the background job processes (core.jobs) and the session-free cache writer."""
import json
import os
import threading

import pandas as pd
import polars as pl
import pytest

from core.jobs import CANCELLED, DONE, FAILED, read_job, request_cancel, start_job
from streamlit_app.utils.job_registry import get_job, job_key_for
from streamlit_app.utils.page_state import (
    ANALYSIS_CACHE_DIR, _read_analysis_cache, write_analysis_cache,
)


def _wait(workspace, timeout=60):
    """Poll the state file until the job has ended (as a page does)."""
    for _ in range(timeout * 20):
        state = read_job(workspace)
        if state is not None and not state.is_running:
            return state
        threading.Event().wait(0.05)
    raise AssertionError("job did not finish")


def _wait_for_phase(workspace, phase, timeout=60):
    for _ in range(timeout * 20):
        state = read_job(workspace)
        if state is not None and state.phase == phase:
            return state
        threading.Event().wait(0.05)
    raise AssertionError(f"job never reached {phase}")


class TestJobProcesses:
    """core.jobs runs the target in a separate process and records the outcome in a file."""

    def test_done_job_keeps_its_summary_and_warnings(self, tmp_path):
        state = start_job(tmp_path, "tests.job_targets:done", "x")
        assert state.pid and state.pid != os.getpid()
        state = _wait(tmp_path)
        assert state.status == DONE and state.summary == "done with x"
        assert state.warnings == ["a warning"]
        # The Streamlit adapter reads the same file
        assert get_job(job_key_for(tmp_path)).summary == "done with x"

    def test_second_start_is_refused_while_running(self, tmp_path):
        release = tmp_path / "release"
        assert start_job(tmp_path, "tests.job_targets:wait_for_file", str(release)) is not None
        assert start_job(tmp_path, "tests.job_targets:done", "y") is None
        release.touch()
        assert _wait(tmp_path).status == DONE
        assert start_job(tmp_path, "tests.job_targets:done", "z") is not None
        assert _wait(tmp_path).summary == "done with z"

    def test_cancel_stops_at_the_next_progress_report(self, tmp_path):
        start_job(tmp_path, "tests.job_targets:loop_with_progress", None)
        state = _wait_for_phase(tmp_path, "Looping")
        request_cancel(state)
        assert read_job(tmp_path).cancel_requested
        assert _wait(tmp_path).status == CANCELLED

    def test_second_cancel_stops_a_job_without_progress_reports(self, tmp_path):
        start_job(tmp_path, "tests.job_targets:sleep_without_progress", None)
        state = _wait_for_phase(tmp_path, "Sleeping")
        request_cancel(state)
        request_cancel(state)
        assert _wait(tmp_path, timeout=20).status == CANCELLED

    def test_expected_and_unexpected_failures(self, tmp_path):
        (tmp_path / "a").mkdir()
        (tmp_path / "b").mkdir()
        start_job(tmp_path / "a", "tests.job_targets:expected_failure", None)
        state = _wait(tmp_path / "a")
        assert state.status == FAILED and state.error == "nothing found" and state.error_traceback == ""
        start_job(tmp_path / "b", "tests.job_targets:unexpected_failure", None)
        state = _wait(tmp_path / "b")
        assert state.status == FAILED and "ValueError" in state.error_traceback

    def test_a_dead_process_shows_as_failed(self, tmp_path):
        start_job(tmp_path, "tests.job_targets:die", None)
        state = _wait(tmp_path)
        assert state.status == FAILED
        assert "stopped before the job ended" in state.error


class TestWriteAnalysisCache:
    """write_analysis_cache swaps a complete cache in and counts versions up."""

    def _values(self, rows):
        return {
            "psm_frame": pl.DataFrame({"id": list(range(rows))}).lazy(),
            "comparison_frame": pd.DataFrame(),
            "psm_lookup": {"scan=1|PEPTIDE": 0},
            "annotated_queries": {0: ("psm", "frame")},
        }

    def test_reader_returns_the_new_results_after_a_rewrite(self, tmp_path):
        # Regression: the reader's cache key ignored the meta.json mtime, so a session
        # reloading after a background run got the previous run's objects back.
        cache_dir = tmp_path / ANALYSIS_CACHE_DIR
        write_analysis_cache(tmp_path, self._values(1), {"mz_tolerance": 0.02})
        first = _read_analysis_cache(str(cache_dir), (cache_dir / "meta.json").stat().st_mtime_ns)
        write_analysis_cache(tmp_path, self._values(3), {"mz_tolerance": 0.05})
        second = _read_analysis_cache(str(cache_dir), (cache_dir / "meta.json").stat().st_mtime_ns)
        assert first["_meta"]["cache_version"] == 1
        assert second["_meta"]["cache_version"] == 2
        assert second["_meta"]["settings"] == {"mz_tolerance": 0.05}

    def test_failed_write_leaves_no_staging_folder(self, tmp_path):
        values = {**self._values(1), "annotated_queries": {0: lambda: None}}  # not picklable
        with pytest.raises(Exception):
            write_analysis_cache(tmp_path, values, None)
        assert list(tmp_path.iterdir()) == []

    def test_versions_count_up_and_no_staging_folder_remains(self, tmp_path):
        assert write_analysis_cache(tmp_path, self._values(1), {"mz_tolerance": 0.02}) == 1
        assert write_analysis_cache(tmp_path, self._values(3), {"mz_tolerance": 0.05}) == 2
        cache_dir = tmp_path / ANALYSIS_CACHE_DIR
        meta = json.loads((cache_dir / "meta.json").read_text())
        assert meta["cache_version"] == 2 and meta["settings"] == {"mz_tolerance": 0.05}
        assert pl.read_parquet(cache_dir / "psm_frame.parquet").height == 3
        assert [path.name for path in tmp_path.iterdir()] == [ANALYSIS_CACHE_DIR]
