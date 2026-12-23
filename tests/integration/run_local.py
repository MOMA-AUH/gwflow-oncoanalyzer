"""Exercise the same workflow a user runs, against a fresh Conda installation."""

import argparse
import json
import os
import platform
import shutil
import subprocess
import sys
import time
from importlib.metadata import version
from importlib.resources import files
from pathlib import Path

from gwf.backends.local import get_socket_path

ROOT = Path(__file__).resolve().parents[2]
GWFLOW = Path(sys.prefix, "bin", "gwflow")
TASK = "summary__example"


def gwflow(*args):
    return subprocess.run([GWFLOW, "-b", "local", *args], text=True, check=True,
                          stdout=subprocess.PIPE if "--json" in args else None)


def status():
    row, = json.loads(gwflow("status", TASK, "--json").stdout)["tasks"]
    return row


def exercise(work):
    def run(expected):
        gwflow("run", TASK)
        gwflow("wait", TASK, "--interval", "1", "--timeout", "600")
        assert (work / "results/summary/count.txt").read_text() == f"{expected}\n"
        row = status()
        assert row["next_action"] == "reuse" and row["attempt_id"], row
        return row["attempt_id"]

    first = run(2)
    gwflow("clean", TASK, "--delete")
    assert status()["next_action"] == "reuse"
    assert run(2) == first
    (work / "profile.toml").write_text("[count]\nminimum_length = 2\n")
    assert status()["next_action"] == "run"
    second = run(1)
    assert first != second
    return {"initial_attempt": first, "changed_attempt": second}


def setup(work):
    for name in ("workflow.py", "profile.toml", "lines.txt"):
        shutil.copy(ROOT / "example" / name, work)
    package = files("gwflow_oncoanalyzer")
    assert Path(package).resolve().is_relative_to(Path(sys.prefix).resolve())
    return {
        "gwflow": version("gwflow"),
        "package": version("gwflow-oncoanalyzer"),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workdir", required=True, type=Path, help="Empty or new scratch directory")
    args = parser.parse_args()
    if not __debug__:
        parser.error("The fixture requires Python assertions enabled")
    if platform.system() != "Linux" or platform.machine() != "x86_64" or sys.version_info[:2] != (3, 12):
        parser.error("Use native x86-64 Linux with Python 3.12")
    if not os.access(GWFLOW, os.X_OK):
        parser.error("Install gwflow in the active Python environment")
    work = args.workdir.resolve()
    work.mkdir(parents=True, exist_ok=True)
    if any(work.iterdir()):
        parser.error("--workdir must be empty")
    os.chdir(work)
    evidence = setup(work)
    gwflow("config", "set", "backend", "local")
    with (work / "workers.log").open("w") as log:
        worker = subprocess.Popen([GWFLOW, "-b", "local", "workers", "-n", "2", "--max-memory", "4g"],
                                  stdout=log, stderr=subprocess.STDOUT)
        try:
            socket = get_socket_path(str(work))
            deadline = time.monotonic() + 30
            while not socket.is_socket():
                if worker.poll() is not None or time.monotonic() > deadline:
                    raise RuntimeError(f"Local worker startup failed. See {work / 'workers.log'}")
                time.sleep(0.1)
            evidence.update(exercise(work))
        finally:
            worker.terminate()
            worker.wait(timeout=30)
    (work / "fixture-evidence.json").write_text(json.dumps(evidence, indent=2) + "\n")
    print(f"Fixture passed. Results and logs are in {work}")


if __name__ == "__main__":
    main()
