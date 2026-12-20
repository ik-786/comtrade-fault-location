"""Runs the task's verifier on this machine, without Docker.

    python scripts/run_local.py --oracle          # reference locator, expect reward 1
    python scripts/run_local.py --null            # no locator, expect reward 0
    python scripts/run_local.py --wrong NAME      # reference with one plausible mistake, expect 0
    python scripts/run_local.py --solution FILE   # any candidate locator
    python scripts/run_local.py --all             # all of the above, fails on any surprise
    python scripts/run_local.py --matrix          # which hidden record catches which mistake

It mirrors the container layout in a scratch directory (APP_DIR, TESTS_DIR,
LOGS_DIR). Docker is the reference way to run the task; this is for fast
iteration and for CI.
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "validation"))
sys.path.insert(0, str(ROOT / "tests"))
import wrong_solutions  # noqa: E402
from check import check  # noqa: E402

REFERENCE = ROOT / "solution" / "faultloc.py"
DATA = ROOT / "tests" / "data"


def variant(name: str) -> str:
    w = next(w for w in wrong_solutions.WRONG if w.name == name)
    return wrong_solutions.apply(REFERENCE.read_text(), [w])


def run(mode: str, name: str | None = None, candidate: Path | None = None, quiet: bool = False) -> int:
    with tempfile.TemporaryDirectory(prefix="cfl_") as tmp:
        tmp = Path(tmp)
        app, tests, logs = tmp / "app", tmp / "tests", tmp / "logs"
        shutil.copytree(ROOT / "environment" / "app", app)
        shutil.copytree(ROOT / "tests", tests)
        env = {**os.environ, "APP_DIR": str(app), "TESTS_DIR": str(tests), "LOGS_DIR": str(logs)}
        if mode == "oracle":
            subprocess.run(["bash", str(ROOT / "solution" / "solve.sh")], env=env, check=True)
        elif mode == "wrong":
            (app / "faultloc.py").write_text(variant(name))
        elif mode == "candidate":
            shutil.copy(candidate, app / "faultloc.py")
        proc = subprocess.run(["bash", str(tests / "test.sh")], env=env, capture_output=True, text=True)
        reward = int((logs / "reward.txt").read_text().strip())
        if not quiet:
            print(proc.stdout[-3000:])
        return reward


def _one(code_path: Path, rec: dict) -> str:
    p = subprocess.run([sys.executable, str(code_path), str(DATA / rec["record"]), str(DATA / rec["case"])],
                       capture_output=True, text=True, timeout=300)
    if p.returncode:
        return "crash"
    return "-" if check(p.stdout, rec, DATA) is None else "**wrong**"


def matrix(jobs: int) -> int:
    records = json.loads((DATA / "records.json").read_text())
    print("| mistake | records it fails | which |")
    print("|---|---|---|")
    problems = 0
    with tempfile.TemporaryDirectory() as tmp:
        for w in [None] + wrong_solutions.WRONG:
            code = REFERENCE.read_text() if w is None else wrong_solutions.apply(REFERENCE.read_text(), [w])
            f = Path(tmp) / f"{'reference' if w is None else w.name}.py"
            f.write_text(code)
            with ThreadPoolExecutor(jobs) as ex:
                row = list(ex.map(lambda r: _one(f, r), records))
            failed = [r["name"].split("_", 1)[0] for r, x in zip(records, row) if x != "-"]
            label = "reference" if w is None else f"`{w.name}`"
            print(f"| {label} | {len(failed)} of {len(records)} | {' '.join(failed)} |", flush=True)
            problems += (w is None and failed != []) or (w is not None and not failed)
    return 1 if problems else 0


def main() -> int:
    p = argparse.ArgumentParser()
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("--oracle", action="store_true")
    g.add_argument("--null", action="store_true")
    g.add_argument("--wrong", choices=[w.name for w in wrong_solutions.WRONG])
    g.add_argument("--solution", type=Path)
    g.add_argument("--all", action="store_true")
    g.add_argument("--matrix", action="store_true")
    p.add_argument("--jobs", type=int, default=os.cpu_count() or 1)
    a = p.parse_args()
    if a.matrix:
        return matrix(a.jobs)
    if a.all:
        failures = 0
        checks = [("oracle", None, 1), ("null", None, 0)] + [("wrong", w.name, 0) for w in wrong_solutions.WRONG]
        for mode, name, want in checks:
            got = run(mode, name, quiet=True)
            label = mode if name is None else f"wrong {name}"
            print(f"{label:34s} reward {got} (want {want})  {'ok' if got == want else 'UNEXPECTED'}", flush=True)
            failures += got != want
        return 1 if failures else 0
    if a.solution:
        reward = run("candidate", candidate=a.solution)
    else:
        reward = run("oracle" if a.oracle else "null" if a.null else "wrong", a.wrong)
    print(f"reward: {reward}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
