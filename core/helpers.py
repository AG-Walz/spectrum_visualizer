"""Shared text-parsing, time-formatting, input-validation, and parallel-dispatch utilities.
"""
import gc
import os
from collections import Counter
from contextlib import contextmanager
from pathlib import Path
from typing import Any, Callable, Dict, Iterable, Iterator, List, Sequence, Tuple
from joblib import Parallel, delayed


def available_cpu_count() -> int:
    """Number of CPU cores this process may actually use.

    Prefers the scheduler affinity mask (respects cgroup / taskset limits on
    Linux) and falls back to the total core count, then to 1 — so the workers
    slider never offers more processes than the host can really run.
    """
    try:
        return len(os.sched_getaffinity(0))
    except AttributeError:
        return os.cpu_count() or 1


class DuplicateBasenameError(ValueError):
    """The exact same file (same folder and basename) is selected twice — refuse to start.
    """


def ensure_unique_basenames(paths: Iterable[str], kind: str) -> None:
    """Raise DuplicateBasenameError if the same file is selected more than once.

    Identity is (parent directory, basename): same-basename files in *different*
    folders are allowed — they're disambiguated downstream by their source directory
    (see peptide_lookup's idxml_source provenance), which lets e.g. illumina/ and pac/
    copies of a sample be compared in one run.
    """
    keys = [(str(Path(path).parent), Path(path).name) for path in paths]
    duplicates = sorted(
        str(Path(parent) / name) for (parent, name), count in Counter(keys).items()
        if count > 1
    )
    if duplicates:
        raise DuplicateBasenameError(
            f"The same {kind} file is selected more than once: {duplicates}."
        )


def basenames_shared_across_dirs(paths: Iterable[str]) -> Dict[str, List[str]]:
    """Group selected paths by basename, keeping only basenames that appear in more
    than one directory.

    Used to inform the user that same-named files from different source folders will
    be disambiguated by their folder rather than rejected.
    """
    by_name: Dict[str, List[str]] = {}
    for path in paths:
        by_name.setdefault(Path(path).name, []).append(str(path))
    return {name: shared for name, shared in by_name.items() if len(shared) > 1}

def parse_peptide_list(text: str) -> List[str]:
    """Parse newline-separated peptide list, uppercased and stripped.
    """
    return [line.strip().upper() for line in text.splitlines() if line.strip()]


def format_time(seconds: float) -> str:
    """Format seconds as human-readable duration (e.g. "2m 30s").
    """
    if seconds < 60:
        return f"{seconds:.0f}s"
    if seconds < 3600:
        minutes = int(seconds // 60)
        remaining_seconds = int(seconds % 60)
        return f"{minutes}m {remaining_seconds}s"
    hours = int(seconds // 3600)
    minutes = int((seconds % 3600) // 60)
    return f"{hours}h {minutes}m"


def _carry(task: Any, worker: Callable) -> Tuple[Any, bool, Any]:
    """Wrapper that catches exceptions from a worker and returns them as values 
    (task, ok, result_or_error) with ok as a boolean flag.
    """
    args = task if isinstance(task, tuple) else (task,)
    try:
        return task, True, worker(*args)
    except Exception as error:
        return task, False, error


def run_tasks(
    tasks: Sequence[Any],
    worker: Callable,
    workers: int = 1,
) -> Iterator[Tuple[Any, bool, Any]]:
    """Utility that dispatches a function (worker) across a list of tasks,
     either one at a time (workers = 1) or in parallel across multiple processes;
     returns (task, ok, result_or_error) tuples.
     """
    # If empty input return nothing
    if not tasks:
        return
    # Cap worker count: never spawn more processes than there are tasks
    workers = max(1, min(workers, len(tasks)))

    # Sequential path: keep tracebacks readable when debugging a single worker
    if workers == 1:
        for task in tasks:
            yield _carry(task, worker)
        return

    # Parallel path: joblib streams results as soon as each worker finishes. Run the executor
    # under its context manager so that if the consumer stops early — e.g. a Streamlit rerun
    # (navigation, a widget click) aborts the loop draining these results — the loky pool is
    # terminated cleanly instead of being left with pending jobs, which otherwise surfaces as
    # loky's "A worker stopped while some jobs were given to the executor" warning.
    with Parallel(n_jobs=workers, return_as="generator_unordered") as parallel:
        yield from parallel(delayed(_carry)(task, worker) for task in tasks)


@contextmanager
def gc_paused():
    """Pause Python's cyclic garbage collector for a bulk build of many objects.
    Each automatic full collection walks every object of the process. In a web server
    that already holds a large analysis in memory, a bulk build of 300,000 PSMs started
    many such collections: with 1.7 million objects in memory, 26 s instead of 11 s.
    The objects built here form no garbage cycles, so the pause frees nothing late.
    """
    was_enabled = gc.isenabled()
    gc.disable()
    try:
        yield
    finally:
        if was_enabled:
            gc.enable()
