"""Compares one locator answer with the simulated fault (used by test_outputs.py)."""

import json
import math
from pathlib import Path

DISTANCE_TOL = 0.01  # fraction of the line length
TIME_TOL = 0.002  # seconds
TYPES = {"AG", "BG", "CG", "AB", "BC", "CA", "ABG", "BCG", "CAG", "ABC"}


def check(stdout: str, rec: dict, data: Path):
    """None if the answer is right, otherwise what is wrong with it."""
    lines = [ln for ln in stdout.splitlines() if ln.strip()]
    if len(lines) != 1:
        return f"expected one line of JSON, got {len(lines)}"
    try:
        got = json.loads(lines[0])
    except json.JSONDecodeError as e:
        return f"output is not JSON: {e}"
    if not isinstance(got, dict) or not {"fault_type", "distance_km", "inception_s"} <= set(got):
        return f"missing keys in {got}"
    if got["fault_type"] not in TYPES:
        return f"unknown fault type {got['fault_type']!r}"
    try:
        d, t = float(got["distance_km"]), float(got["inception_s"])
    except (TypeError, ValueError):
        return "distance_km and inception_s must be numbers"
    if not (math.isfinite(d) and math.isfinite(t)):
        return "non-finite numbers"
    want = rec["expected"]
    length = json.loads((data / rec["case"]).read_text())["line"]["length_km"]
    problems = []
    if got["fault_type"] != want["fault_type"]:
        problems.append(f"fault type {got['fault_type']}, expected {want['fault_type']}")
    if abs(d - want["distance_km"]) > DISTANCE_TOL * length:
        problems.append(f"distance {d:.3f} km, expected {want['distance_km']:.3f} km "
                        f"(tolerance {DISTANCE_TOL * length:.3f} km)")
    if abs(t - want["inception_s"]) > TIME_TOL:
        problems.append(f"inception {t * 1e3:.2f} ms, expected {want['inception_s'] * 1e3:.2f} ms")
    return "; ".join(problems) or None
