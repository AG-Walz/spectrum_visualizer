"""Job targets for the core.jobs tests. They run in a separate process (python -m core.jobs)."""
import os
import time
from pathlib import Path

from core.jobs import JobFailed


def done(reporter, inputs):
    reporter.progress("Working", 1, 1, "steps")
    reporter.warn("a warning")
    return f"done with {inputs}"


def wait_for_file(reporter, path):
    while not Path(path).exists():
        time.sleep(0.05)
    return "released"


def loop_with_progress(reporter, _inputs):
    step = 0
    while True:
        step += 1
        reporter.progress("Looping", step, 0, "steps")
        time.sleep(0.02)


def sleep_without_progress(reporter, _inputs):
    reporter.progress("Sleeping")
    time.sleep(600)


def expected_failure(reporter, _inputs):
    raise JobFailed("nothing found")


def unexpected_failure(reporter, _inputs):
    raise ValueError("boom")


def die(reporter, _inputs):
    reporter.progress("About to die")
    os._exit(3)
