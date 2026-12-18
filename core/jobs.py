"""Background jobs as separate processes, with their state in a file (#123).

Front-end neutral: no Streamlit or Dash import. A front end starts a job with `start_job`,
reads its state with `read_job` (for example once a second) and cancels it with
`request_cancel`. The Streamlit app uses it through streamlit_app.utils.job_registry; a
Dash app can use the same calls from a callback and a dcc.Interval.

Why a process and not a thread of the web server:

- The job does not share the GIL with the web server. Streamlit reruns and the server's
  garbage collection held the GIL for seconds at a time, so a job thread almost stopped.
- A restart of the web server does not stop the job. The page reads the state file again.
- A second cancel request stops the process at once, also in the middle of a long step.

The job runs in a fresh interpreter (`python -m core.jobs <job dir>`), not a fork: a
forked copy of a server process can hang (polars, thread pools).

Layout, per workspace and job kind:

    <workspace>/.jobs/<kind>-<time>-<id>/
        inputs.pkl    (target "module:function" and its inputs)
        state.json    (written by the job; replaced atomically)
        cancel        (created by request_cancel)
        job.log       (stdout and stderr of the job process)

The target is a function target(reporter, inputs) -> summary. It reports progress with
reporter.progress(phase, current, total, units), which raises JobCancelled after a
cancel request, and warnings with reporter.warn(message). It raises JobFailed for an
expected failure; its message is shown without a traceback.
"""
from __future__ import annotations

import importlib
import json
import logging
import os
import pickle
import shutil
import signal
import subprocess
import sys
import time
import traceback
import uuid
from contextlib import contextmanager
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, Optional

RUNNING, DONE, FAILED, CANCELLED = "running", "done", "failed", "cancelled"
JOBS_DIR = ".jobs"
# Old job folders kept per workspace and kind (for their logs)
KEEP_JOBS = 5
# Minimum time between two state-file writes for progress within one phase
WRITE_INTERVAL = 0.5
PROJECT_ROOT = Path(__file__).resolve().parents[1]

logger = logging.getLogger(__name__)


class JobCancelled(Exception):
    """Raised inside the job (from reporter.progress) after a cancel request."""


class JobFailed(Exception):
    """An expected failure (for example no target peptide found); shown without a traceback."""


@dataclass
class JobState:
    """Progress and outcome of one job, as stored in its state.json."""
    job_id: str
    kind: str
    job_dir: str
    status: str = RUNNING
    phase: str = "Starting"
    current: int = 0
    total: int = 0
    units: str = ""
    started_at: float = field(default_factory=time.time)
    updated_at: float = field(default_factory=time.time)
    finished_at: Optional[float] = None
    summary: str = ""
    error: str = ""
    error_traceback: str = ""
    warnings: list = field(default_factory=list)
    pid: Optional[int] = None

    @property
    def is_running(self) -> bool:
        return self.status == RUNNING

    @property
    def elapsed(self) -> float:
        return (self.finished_at or time.time()) - self.started_at

    @property
    def cancel_requested(self) -> bool:
        return (Path(self.job_dir) / "cancel").exists()


def _write_state(state: JobState) -> None:
    """Replace state.json atomically, so a reader never sees half a file."""
    path = Path(state.job_dir) / "state.json"
    staging = path.with_name(f"state.json.{uuid.uuid4().hex[:8]}.tmp")
    staging.write_text(json.dumps(asdict(state)))
    os.replace(staging, path)


def _read_state(job_dir: Path) -> Optional[JobState]:
    try:
        data = json.loads((job_dir / "state.json").read_text())
    except (OSError, ValueError):
        return None
    known = JobState.__dataclass_fields__
    return JobState(**{key: value for key, value in data.items() if key in known})


# ============================================================================
# Front-end side: start, read, cancel
# ============================================================================

# Popen objects of the jobs this process started. poll() reaps a finished child, so a
# finished job never looks alive as a zombie process.
_CHILDREN: dict[int, subprocess.Popen] = {}


def _jobs_root(workspace) -> Path:
    return Path(workspace) / JOBS_DIR


def _job_dirs(workspace, kind: str) -> list[Path]:
    root = _jobs_root(workspace)
    if not root.is_dir():
        return []
    return sorted(path for path in root.iterdir() if path.is_dir() and path.name.startswith(f"{kind}-"))


def _process_alive(pid: Optional[int]) -> bool:
    if not pid:
        return False
    child = _CHILDREN.get(pid)
    if child is not None:
        return child.poll() is None
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    # A zombie (finished, not reaped by its parent) still answers kill(0)
    try:
        return Path(f"/proc/{pid}/stat").read_text().split(") ", 1)[1][:1] != "Z"
    except (OSError, IndexError):
        return True


def read_job(workspace, kind: str = "analysis") -> Optional[JobState]:
    """Return the state of the newest job of this kind in workspace, or None.
    A job that is "running" in its file but whose process has ended shows as failed.
    """
    for job_dir in reversed(_job_dirs(workspace, kind)):
        state = _read_state(job_dir)
        if state is None:
            continue
        # Started less than 30 s ago without a pid yet: the process is still starting
        starting = state.pid is None and time.time() - state.started_at < 30
        if state.is_running and not starting and not _process_alive(state.pid):
            state = _read_state(job_dir) or state  # it may have finished just now
            if state.is_running:
                state.status = FAILED
                state.error = "The job process stopped before the job ended."
                log = job_dir / "job.log"
                if log.exists():
                    state.error_traceback = log.read_text(errors="replace")[-5000:]
                state.finished_at = state.updated_at
        return state
    return None


@contextmanager
def _workspace_lock(workspace, kind: str):
    """Exclusive lock for one workspace and job kind (POSIX only; no lock elsewhere)."""
    root = _jobs_root(workspace)
    root.mkdir(parents=True, exist_ok=True)
    try:
        import fcntl
    except ImportError:  # pragma: no cover - not POSIX
        yield
        return
    with open(root / f"{kind}.lock", "w") as handle:
        fcntl.flock(handle, fcntl.LOCK_EX)
        try:
            yield
        finally:
            fcntl.flock(handle, fcntl.LOCK_UN)


def start_job(workspace, target: str, inputs: Any, kind: str = "analysis") -> Optional[JobState]:
    """Start target(reporter, inputs) in a new process; return its state, or None when a job
    of this kind already runs in workspace. target is "package.module:function"; inputs must
    be picklable.
    """
    with _workspace_lock(workspace, kind):
        current = read_job(workspace, kind)
        if current is not None and current.is_running:
            return None
        # Sortable by start time (nanoseconds), so read_job finds the newest job even
        # when two jobs start within one second
        now_ns = time.time_ns()
        job_id = (f"{time.strftime('%Y%m%d-%H%M%S', time.localtime(now_ns / 1e9))}"
                  f"-{now_ns % 1_000_000_000:09d}-{uuid.uuid4().hex[:6]}")
        job_dir = _jobs_root(workspace) / f"{kind}-{job_id}"
        job_dir.mkdir(parents=True)
        with open(job_dir / "inputs.pkl", "wb") as handle:
            pickle.dump({"target": target, "inputs": inputs}, handle, protocol=pickle.HIGHEST_PROTOCOL)
        state = JobState(job_id=job_id, kind=kind, job_dir=str(job_dir))
        _write_state(state)

        env = dict(os.environ)
        env["PYTHONPATH"] = os.pathsep.join(
            [str(PROJECT_ROOT), *filter(None, [env.get("PYTHONPATH")])])
        with open(job_dir / "job.log", "ab") as log:
            process = subprocess.Popen(
                [sys.executable, "-m", "core.jobs", str(job_dir)],
                cwd=os.getcwd(), env=env, stdin=subprocess.DEVNULL,
                stdout=log, stderr=subprocess.STDOUT, start_new_session=True,
            )
        _CHILDREN[process.pid] = process
        state.pid = process.pid
        _write_state(state)

        # Keep the newest KEEP_JOBS folders of this kind
        for old_dir in _job_dirs(workspace, kind)[:-KEEP_JOBS]:
            shutil.rmtree(old_dir, ignore_errors=True)
    return state


def request_cancel(state: JobState) -> None:
    """Ask the job to stop at its next progress report. A second request stops the
    process (and its worker processes) at once."""
    cancel_file = Path(state.job_dir) / "cancel"
    if cancel_file.exists() and _process_alive(state.pid):
        try:
            os.killpg(state.pid, signal.SIGTERM)
        except (ProcessLookupError, PermissionError):
            pass
        return
    cancel_file.touch()


# ============================================================================
# Job side: progress reporter and process entry point
# ============================================================================

class JobReporter:
    """Handed to the target inside the job process: writes progress to state.json."""

    def __init__(self, state: JobState):
        self.state = state
        self._last_write = 0.0
        self._cancel_file = Path(state.job_dir) / "cancel"

    @property
    def elapsed(self) -> float:
        return self.state.elapsed

    def progress(self, phase: str, current: int = 0, total: int = 0, units: str = "") -> None:
        """Record progress (written at most every WRITE_INTERVAL s within one phase);
        raise JobCancelled after a cancel request."""
        state = self.state
        phase_changed = phase != state.phase
        state.phase, state.current, state.total, state.units = phase, current, total, units
        state.updated_at = time.time()
        if phase_changed or state.updated_at - self._last_write >= WRITE_INTERVAL or current == total:
            _write_state(state)
            self._last_write = state.updated_at
        if self._cancel_file.exists():
            raise JobCancelled()

    def warn(self, message: str) -> None:
        self.state.warnings.append(message)


def _resolve_target(target: str):
    module_name, function_name = target.split(":")
    return getattr(importlib.import_module(module_name), function_name)


def run_job_dir(job_dir: Path) -> JobState:
    """Run the job stored in job_dir in this process and write its final state."""
    job_dir = Path(job_dir)
    state = _read_state(job_dir) or JobState(job_id=job_dir.name, kind="", job_dir=str(job_dir))
    state.pid = os.getpid()
    state.status = RUNNING
    _write_state(state)
    reporter = JobReporter(state)
    try:
        with open(job_dir / "inputs.pkl", "rb") as handle:
            payload = pickle.load(handle)
        state.summary = _resolve_target(payload["target"])(reporter, payload["inputs"]) or ""
        state.status = DONE
    except JobCancelled:
        state.status = CANCELLED
    except JobFailed as error:
        state.error = str(error)
        state.status = FAILED
    except BaseException as error:  # noqa: BLE001 - every failure must reach the state file
        state.error = str(error) or type(error).__name__
        state.error_traceback = traceback.format_exc()
        state.status = FAILED
    finally:
        state.finished_at = time.time()
        state.updated_at = state.finished_at
        _write_state(state)
    return state


def _main() -> None:
    logging.basicConfig(level=os.environ.get("MSPECVIZ_LOG_LEVEL", "INFO").upper(),
                        format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
                        datefmt="%H:%M:%S")

    # SIGTERM (second cancel request): stop the worker processes of this job too
    def on_term(_signum, _frame):
        raise JobCancelled()

    signal.signal(signal.SIGTERM, on_term)
    run_job_dir(Path(sys.argv[1]))


if __name__ == "__main__":
    # Run the imported module core.jobs, not this __main__ copy: the targets raise
    # core.jobs.JobFailed / JobCancelled, which are other classes than the __main__ ones.
    from core.jobs import _main as main
    main()
