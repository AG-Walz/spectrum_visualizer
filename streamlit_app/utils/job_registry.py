"""Background analysis jobs of the Streamlit app: a thin adapter over core.jobs.

Each job runs as a separate process (core.jobs), not as a thread of the Streamlit server.
The job writes its state to <workspace>/.jobs/; every page reads that file for progress
and reloads the analysis cache when the job finishes. A restart of the server does not
stop a job, and the pages find it again in the workspace. A future Dash front end uses
core.jobs directly in the same way.

No Streamlit import on purpose, so streamlit_app.utils.state can import this module.
"""
from __future__ import annotations

from pathlib import Path
from typing import Any, Optional

from core.jobs import (  # noqa: F401  (re-exported for the pages)
    CANCELLED, DONE, FAILED, RUNNING, JobCancelled, JobFailed, JobState,
    read_job, request_cancel,
)
from core.jobs import start_job as _start_job

# The page code calls a job state an AnalysisJob
AnalysisJob = JobState
ANALYSIS_KIND = "analysis"


def job_key_for(workspace) -> str:
    """Registry key of a workspace: its resolved path, so every session agrees on it."""
    return str(Path(workspace).resolve())


def get_job(key: str) -> Optional[JobState]:
    """Return the latest analysis job of the workspace key, running or finished, or None."""
    return read_job(key, ANALYSIS_KIND)


def start_job(key: str, target: str, inputs: Any) -> Optional[JobState]:
    """Start target(reporter, inputs) as a job process of the workspace key; None when one
    already runs there."""
    return _start_job(key, target, inputs, kind=ANALYSIS_KIND)


def cancel_job(job: JobState) -> None:
    """First call: stop at the next progress report. Second call: stop the process now."""
    request_cancel(job)
