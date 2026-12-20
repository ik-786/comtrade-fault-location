"""Verifier for the COMTRADE fault location task.

Runs /app/faultloc.py on 26 disturbance records the agent has not seen. The
expected answers are the faults the records were simulated with
(dev/make_data.py), not the output of a reference locator. A record passes when
the fault type is exact, the distance is within 1% of the line length and the
inception time is within 2 ms (tests/check.py). Every record must pass.
"""

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from check import check  # noqa: E402

APP = Path(os.environ.get("APP_DIR", "/app"))
LOCATOR = APP / "faultloc.py"
DATA = HERE / "data"
RECORDS = json.loads((DATA / "records.json").read_text())


@pytest.mark.parametrize("rec", RECORDS, ids=[r["name"] for r in RECORDS])
def test_record(rec, tmp_path):
    assert LOCATOR.exists(), "/app/faultloc.py does not exist"
    proc = subprocess.run([sys.executable, "-I", "-S", str(HERE / "sandbox.py"), str(LOCATOR),
                           str(DATA / rec["record"]), str(DATA / rec["case"])],
                          capture_output=True, text=True, timeout=120, cwd=tmp_path)
    assert proc.returncode == 0, f"faultloc.py exited with {proc.returncode}: {proc.stderr[-1500:]}"
    problem = check(proc.stdout, rec, DATA)
    assert problem is None, problem


def test_data_present():
    assert len(RECORDS) == 26
