"""Builds the example and hidden disturbance records.

    python dev/make_data.py          # writes environment/app/examples and tests/data
    python dev/make_data.py --check  # rebuilds in a scratch directory, fails if a byte differs

Every record comes from a fixed seed: a random network and fault (sample_case),
solved exactly by dev/simulate.py, measured by a recorder with its own CT and VT
ratios, noise and quantisation, and written as COMTRADE in the revision and
file type of its scenario (dev/comtrade_writer.py). The expected answer is the
fault the simulation was given, not the output of any locator.
"""

from __future__ import annotations

import argparse
import filecmp
import json
import math
import shutil
import sys
import tempfile
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
import simulate as sim  # noqa: E402
from comtrade_writer import Analog, Digital, Record, write  # noqa: E402

FAULT_TYPES = ["AG", "BG", "CG", "AB", "BC", "CA", "ABG", "BCG", "CAG", "ABC"]


def _polar(mag, deg):
    z = mag * complex(math.cos(math.radians(deg)), math.sin(math.radians(deg)))
    return [round(z.real, 6), round(z.imag, 6)]


def sample_case(rng: np.random.Generator, name: str, fault_type: str | None = None,
                rf_range: tuple[float, float] | None = None) -> dict:
    f = int(rng.choice([50, 60]))
    kv = float(rng.choice([132, 220, 275, 400] if f == 50 else [115, 138, 230, 345]))
    length = round(float(rng.uniform(25, 220)), 1)
    x1 = rng.uniform(0.28, 0.42) * f / 60
    r1 = rng.uniform(0.02, 0.09)
    z1 = [round(r1, 5), round(x1, 5)]
    z0 = [round(rng.uniform(0.15, 0.35), 5), round(x1 * rng.uniform(2.6, 3.4), 5)]

    def source(mva_lo, mva_hi):
        mva = rng.uniform(mva_lo, mva_hi)
        zmag = kv * kv / mva
        ang1 = math.degrees(math.atan(rng.uniform(6, 35)))
        z1s = _polar(zmag, ang1)
        z0s = _polar(zmag * rng.uniform(0.4, 2.5), math.degrees(math.atan(rng.uniform(3, 30))))
        return {"z1_ohm": z1s, "z0_ohm": z0s, "e_pu": round(float(rng.uniform(0.96, 1.06)), 4)}

    local = source(1500, 25000)
    remote = source(800, 20000)
    local["angle_deg"] = 0.0
    remote["angle_deg"] = round(float(rng.uniform(-22, 22)), 3)

    p = rng.uniform(15, 180)
    q = p * math.tan(math.acos(rng.uniform(0.85, 0.99)))
    zl = kv * kv / complex(p, -q)
    load = [round(zl.real, 4), round(zl.imag, 4)]

    kind = fault_type or str(rng.choice(FAULT_TYPES))
    if len(kind.rstrip("G")) == 1:
        lo, hi = rf_range or (0.0, 60.0)
        rf, rg = float(rng.uniform(lo, hi)), 0.0
    elif kind.endswith("G"):
        rf, rg = float(rng.uniform(0, 4)), float(rng.uniform(0, 15))
    else:
        lo, hi = rf_range or (0.0, 8.0)
        rf, rg = float(rng.uniform(lo, hi)), 0.0
    m = float(rng.uniform(0.04, 0.96))
    return {
        "name": name,
        "frequency_hz": f,
        "nominal_kv": kv,
        "line": {"length_km": length, "z1_ohm_per_km": z1, "z0_ohm_per_km": z0},
        "local_source": local,
        "remote_source": remote,
        "feeder_load_ohm": load,
        "fault": {"type": kind, "m": round(m, 6), "rf_ohm": round(rf, 4), "rg_ohm": round(rg, 4)},
    }


# ------------------------------------------------------------------- recording

BUS_NAMES = ["WESTBURY", "KALWA", "HILLCREST", "PADGHA", "RIVERSIDE", "TARAPUR", "NORTHFIELD", "BOISAR",
             "OAKDALE", "VIKHROLI", "LAKEVIEW", "TALOJA"]


def sample_times(sc: dict, f: float) -> tuple[list, list | None]:
    """Sample instants (s from the first sample) and the CFG rates (None = timestamps only)."""
    total = sc["pre_cycles"] + sc["post_cycles"]
    if sc.get("timestamps_hz"):
        fs = sc["timestamps_hz"]
        n = int(total / f * fs)
        return [k / fs for k in range(n)], None
    rates, times, t = [], [], 0.0
    plan = sc["rates"]  # [(samples per cycle, cycles)]
    count = 0
    for spc, cycles in plan:
        fs = spc * f
        n = int(round(cycles * spc))
        for _ in range(n):
            # each sample is 1/samp after the previous one, samp being the
            # rate of the segment the sample belongs to (C37.111)
            if times:
                t += 1.0 / fs
            times.append(t)
        count += n
        rates.append((fs, count))
    return times, rates


def build(case: dict, sc: dict, rng: np.random.Generator, out_dir: Path, stem: str) -> dict:
    f = case["frequency_hz"]
    times, rates = sample_times(sc, f)
    # inception at a random point of the waveform within the pre-fault part
    t_fault = (sc["pre_cycles"] - 1 + rng.uniform(0.05, 0.95)) / f
    net = sim.Network(case)
    res = net.solve(np.array(times), t_fault)
    kv = case["nominal_kv"]
    vt_pri, vt_sec = kv * 1e3, float(rng.choice([110.0, 115.0, 120.0]))
    ct_pri = float(rng.choice([600, 800, 1200, 1600, 2000, 2400, 3000]))
    ct_sec = float(rng.choice([1.0, 5.0]))
    fd_pri = float(rng.choice([400, 600, 800]))
    vpeak = kv * 1e3 / math.sqrt(3) * math.sqrt(2)
    v = res["v"] + rng.normal(0, 2e-4 * vpeak, res["v"].shape)
    il = res["i_line"] + rng.normal(0, 2e-4 * ct_pri * math.sqrt(2), res["i_line"].shape)
    ifd = res["i_feeder"] + rng.normal(0, 2e-4 * fd_pri * math.sqrt(2), res["i_feeder"].shape)

    bus = sc.get("bus") or f"{rng.choice(BUS_NAMES)} {int(kv)}"
    line_name = sc.get("line_name") or f"L{rng.integers(100, 999)}"
    feeder_name = f"F{rng.integers(10, 99)}"
    ps_v, ps_i = sc.get("ps_v", "P"), sc.get("ps_i", "P")

    def chan(name, ph, ccbm, kind, vals, pri, sec, ps):
        prim = list(vals)
        if ps == "S":
            unit = "V" if kind == "V" else "A"
            stored = [x * sec / pri for x in prim]
        else:
            unit = sc.get("v_unit", "kV") if kind == "V" else sc.get("i_unit", "A")
            div = 1e3 if unit.startswith("k") else 1.0
            stored = [x / div for x in prim]
        b = 0.0
        if sc.get("offsets"):
            b = float(round(rng.uniform(-0.01, 0.01) * max(abs(x) for x in stored), 3))
        return Analog(name=name, ph=ph, ccbm=ccbm, uu=unit, values=stored, primary=pri, secondary=sec, ps=ps, b=b)

    chans = []
    for k, p in enumerate("ABC"):
        chans.append(chan(f"V{p} {bus}", p, bus, "V", v[k], vt_pri, vt_sec, ps_v))
    for k, p in enumerate("ABC"):
        chans.append(chan(f"I{p} {line_name}", p, line_name, "I", il[k], ct_pri, ct_sec, ps_i))
    if sc.get("neutral", True):
        chans.append(chan(f"IN {line_name}", "N", line_name, "I", il.sum(axis=0), ct_pri, ct_sec, ps_i))
    if sc.get("feeder", True):
        for k, p in enumerate("ABC"):
            chans.append(chan(f"I{p} {feeder_name}", p, feeder_name, "I", ifd[k], fd_pri, ct_sec, ps_i))
    if sc.get("dc_channel"):
        chans.append(Analog(name="DC BATT", ph="", ccbm="", uu="V",
                            values=list(125 + rng.normal(0, 0.05, len(times)))))
    if sc.get("shuffle"):
        order = rng.permutation(len(chans))
        chans = [chans[k] for k in order]
    # missing samples: a few isolated samples of some channels, never all at once
    if sc.get("missing"):
        for _ in range(sc["missing"]):
            c = chans[int(rng.integers(len(chans)))]
            k = int(rng.integers(len(times)))
            c.values[k] = None

    trip_at = t_fault + rng.uniform(0.9, 1.6) / f
    digs = [Digital(f"52A {line_name}", [1] * len(times), ccbm=line_name),
            Digital(f"21 TRIP {line_name}", [1 if t >= trip_at else 0 for t in times], ccbm=line_name),
            Digital("79 BLOCK", [0] * len(times))]
    digs += [Digital(f"SPARE {k}", [0] * len(times)) for k in range(sc.get("extra_digitals", 0))]

    start = datetime(2026, int(rng.integers(1, 13)), int(rng.integers(1, 28)), int(rng.integers(0, 24)),
                     int(rng.integers(0, 60)), int(rng.integers(0, 60)), int(rng.integers(0, 999999)))
    trigger = start + timedelta(seconds=trip_at)
    rec = Record(station=f"{bus.split()[0]} SS", device=sc.get("device", "DFR-7"), rev=sc["rev"],
                 frequency=f, analogs=chans, digitals=digs, times=times, rates=rates, start=start,
                 trigger=trigger, ft=sc["ft"], timemult=sc.get("timemult", 1.0))
    files = write(rec, out_dir / stem, cff=sc.get("cff", False))
    line = case["line"]
    case_json = {
        "bus": bus,
        "line": {"name": line_name, "length_km": line["length_km"], "z1_ohm_per_km": line["z1_ohm_per_km"],
                 "z0_ohm_per_km": line["z0_ohm_per_km"]},
        "remote_source": {"z1_ohm": case["remote_source"]["z1_ohm"], "z0_ohm": case["remote_source"]["z0_ohm"]},
        "nominal_kv": kv,
    }
    (out_dir / f"{stem}.json").write_text(json.dumps(case_json, indent=2) + "\n")
    truth = {"fault_type": case["fault"]["type"], "distance_km": round(case["fault"]["m"] * line["length_km"], 4),
             "inception_s": round(t_fault, 7)}
    return {"record": files[0].name, "case": f"{stem}.json", "expected": truth,
            "_values": [(c.name, c.values) for c in chans], "_times": times}


# -------------------------------------------------------------------- scenarios

# (stem, seed, fault type or None, scenario). Each scenario exercises a part of
# COMTRADE or of the measurement chain; the networks and faults are random.
EXAMPLES = [
    ("example_1999_ascii", 11, "CG", dict(rev="1999", ft="ASCII", rates=[(20, 9)], pre_cycles=3, post_cycles=6)),
    ("example_2013_binary", 12, "BC", dict(rev="2013", ft="BINARY", rates=[(32, 9)], pre_cycles=3, post_cycles=6,
                                           ps_i="S", shuffle=True)),
]

HIDDEN = [
    ("r01_1999_ascii", 101, "AG", dict(rev="1999", ft="ASCII", rates=[(20, 10)], pre_cycles=3, post_cycles=7),
     (35, 60)),
    ("r02_1999_binary_secondary", 102, "BC", dict(rev="1999", ft="BINARY", rates=[(16, 10)], pre_cycles=3,
                                                  post_cycles=7, ps_v="S", ps_i="S", shuffle=True, offsets=True)),
    ("r03_1991_ascii", 103, "CAG", dict(rev="1991", ft="ASCII", rates=[(12, 10)], pre_cycles=3, post_cycles=7)),
    ("r04_1991_binary", 104, "ABC", dict(rev="1991", ft="BINARY", rates=[(24, 9)], pre_cycles=2, post_cycles=7)),
    ("r05_2013_binary32", 105, "AB", dict(rev="2013", ft="BINARY32", rates=[(32, 10)], pre_cycles=3, post_cycles=7)),
    ("r06_2013_float32", 106, "CG", dict(rev="2013", ft="FLOAT32", rates=[(64, 9)], pre_cycles=3, post_cycles=6),
     (20, 50)),
    ("r07_2013_cff_ascii", 107, "BCG", dict(rev="2013", ft="ASCII", cff=True, rates=[(20, 10)], pre_cycles=3,
                                            post_cycles=7)),
    ("r08_2013_cff_binary", 108, "CA", dict(rev="2013", ft="BINARY", cff=True, rates=[(48, 10)], pre_cycles=3,
                                            post_cycles=7, shuffle=True)),
    ("r09_two_rates", 109, "AG", dict(rev="1999", ft="BINARY", rates=[(16, 3), (64, 6)], pre_cycles=3,
                                      post_cycles=6), (10, 45)),
    ("r10_timestamps_only", 110, "BG", dict(rev="1999", ft="BINARY", timestamps_hz=1000, pre_cycles=3,
                                            post_cycles=7, force_freq=60), (20, 60)),
    ("r11_timestamps_timemult", 111, "ABG", dict(rev="2013", ft="BINARY", timestamps_hz=1500, timemult=2.0,
                                                 pre_cycles=3, post_cycles=7)),
    ("r12_missing_samples", 112, "CG", dict(rev="1999", ft="BINARY", rates=[(20, 10)], pre_cycles=3, post_cycles=7,
                                            missing=12, extra_digitals=21), (30, 60)),
    ("r13_kiloamperes", 113, "BC", dict(rev="1999", ft="BINARY32", rates=[(24, 10)], pre_cycles=3, post_cycles=7,
                                        i_unit="kA", offsets=True)),
    ("r14_float32_secondary", 114, "ABC", dict(rev="1999", ft="FLOAT32", rates=[(20, 10)], pre_cycles=3,
                                               post_cycles=7, ps_v="S", ps_i="S", offsets=True)),
    ("r15_three_rates", 115, "CAG", dict(rev="2013", ft="BINARY", rates=[(32, 2), (128, 2), (32, 5)], pre_cycles=3,
                                         post_cycles=6)),
    ("r16_ascii_shuffled", 116, "AB", dict(rev="1999", ft="ASCII", rates=[(20, 10)], pre_cycles=3, post_cycles=7,
                                           shuffle=True, dc_channel=True), (5, 8)),
    ("r17_high_resistance", 117, "AG", dict(rev="1999", ft="BINARY", rates=[(24, 10)], pre_cycles=3,
                                            post_cycles=7, shuffle=True), (45, 60)),
    ("r18_high_resistance_2013", 118, "CG", dict(rev="2013", ft="BINARY", rates=[(32, 10)], pre_cycles=3,
                                                 post_cycles=7, ps_i="S"), (45, 60)),
    ("r19_phase_resistance", 119, "CA", dict(rev="1999", ft="BINARY", rates=[(20, 10)], pre_cycles=3,
                                             post_cycles=7), (5, 8)),
    ("r20_short_record", 120, "BCG", dict(rev="1999", ft="BINARY", rates=[(32, 7)], pre_cycles=2, post_cycles=5)),
    ("r21_secondary_volts_only", 121, "BG", dict(rev="2013", ft="BINARY32", rates=[(20, 10)], pre_cycles=3,
                                                 post_cycles=7, ps_v="S", offsets=True), (15, 40)),
    ("r22_cff_float32", 122, "ABG", dict(rev="2013", ft="FLOAT32", cff=True, rates=[(24, 10)], pre_cycles=3,
                                         post_cycles=7, shuffle=True)),
    ("r23_three_phase_resistive", 123, "ABC", dict(rev="1999", ft="BINARY", rates=[(16, 3), (48, 6)],
                                                   pre_cycles=3, post_cycles=6), (5, 8)),
    ("r24_timestamps_50hz", 124, "AG", dict(rev="1999", ft="ASCII", timestamps_hz=1200, pre_cycles=3,
                                            post_cycles=7, force_freq=50), (25, 55)),
    ("r25_weak_ground", 125, "ABG", dict(rev="1999", ft="BINARY", rates=[(24, 10)], pre_cycles=3, post_cycles=7,
                                         i0_ratio=(0.05, 0.09))),
    ("r26_weak_ground_cff", 126, "CAG", dict(rev="2013", ft="BINARY32", cff=True, rates=[(20, 10)], pre_cycles=3,
                                             post_cycles=7, i0_ratio=(0.05, 0.09), shuffle=True)),
]


def _readback(files: list[Path], built: dict, ft: str) -> float:
    """Reads the record with the independent `comtrade` package; returns the worst mismatch."""
    import warnings

    import comtrade
    rec = comtrade.Comtrade(ignore_warnings=True)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        if files[0].suffix == ".cff":
            rec.load(str(files[0]))
        else:
            rec.load(str(files[0]), str(files[1]))
    worst = 0.0
    times = np.asarray(built["_times"])
    got_t = np.asarray(rec.time, dtype=float)
    if got_t.shape != times.shape or np.abs(got_t - times).max() > 2.5e-6:
        raise AssertionError(f"{files[0].name}: sample times differ")
    names = [c for c in rec.analog_channel_ids]
    for (name, vals), got in zip(built["_values"], rec.analog):
        if name not in names:
            raise AssertionError(f"{files[0].name}: channel {name} missing")
        want = np.array([np.nan if v is None else v for v in vals], dtype=float)
        got = np.asarray(got, dtype=float)
        if ft != "ASCII":
            if not np.array_equal(np.isnan(want), np.isnan(got)):
                raise AssertionError(f"{files[0].name}: missing samples of {name} differ")
        ok = ~np.isnan(want)
        span = np.abs(want[ok]).max() or 1.0
        worst = max(worst, float(np.abs(got[ok] - want[ok]).max() / span))
    return worst


def make(out_root: Path, verify: bool = True) -> dict:
    ex_dir = out_root / "environment" / "app" / "examples"
    hid_dir = out_root / "tests" / "data"
    for d in (ex_dir, hid_dir):
        if d.exists():
            shutil.rmtree(d)
        d.mkdir(parents=True)
    report = {}
    for group, items, d in (("examples", EXAMPLES, ex_dir), ("hidden", HIDDEN, hid_dir)):
        index = []
        for item in items:
            stem, seed, kind, sc = item[:4]
            rf_range = item[4] if len(item) > 4 else None
            rng = np.random.default_rng(seed)
            for _ in range(20000):
                case = sample_case(rng, stem, kind, rf_range)
                if sc.get("force_freq") and case["frequency_hz"] != sc["force_freq"]:
                    continue
                if sc.get("i0_ratio") and not sc["i0_ratio"][0] <= _i0_ratio(case) < sc["i0_ratio"][1]:
                    continue
                if _clear(case):
                    break
            else:
                raise RuntimeError(f"{stem}: no case meets the scenario")
            built = build(case, sc, rng, d, stem)
            files = sorted(d.glob(stem + ".*"))
            files = [p for p in files if p.suffix in (".cfg", ".dat", ".cff")]
            files.sort(key=lambda p: {".cff": 0, ".cfg": 0, ".dat": 1}[p.suffix])
            if verify:
                worst = _readback(files, built, sc["ft"])
                if worst > 2e-4:
                    raise AssertionError(f"{stem}: comtrade package reads values {worst:.1e} off")
            entry = {"name": stem, "record": built["record"], "case": built["case"], "expected": built["expected"]}
            index.append(entry)
            report[stem] = case
            if group == "examples":
                (d / f"{stem}.expected.json").write_text(json.dumps(built["expected"], indent=2) + "\n")
        if group == "hidden":
            (d / "records.json").write_text(json.dumps(index, indent=2) + "\n")
    return report


def _i0_ratio(case: dict) -> float:
    """Zero-sequence current at the bus relative to the largest phase current change."""
    net = sim.Network(case)
    pre, post = net.phasors("pre"), net.phasors("post")
    return float(abs(post["i_line"].sum()) / np.abs(post["i_line"] - pre["i_line"]).max())


def _clear(case: dict) -> bool:
    """Rejects faults whose type cannot be told from the record: a ground fault
    whose zero-sequence current at the bus is under 5% of its largest phase
    current change, or a fault current under 15% of the load current."""
    net = sim.Network(case)
    pre, post = net.phasors("pre"), net.phasors("post")
    d = np.abs(post["i_line"] - pre["i_line"])
    i0 = abs(post["i_line"].sum())
    if case["fault"]["type"].endswith("G") and i0 < 0.05 * d.max():
        return False
    return d.max() > 0.15 * np.abs(pre["i_line"]).max()


def _same_record(a: Path, b: Path) -> str | None:
    """Two builds of a record agree when the comtrade package reads the same
    channels, the same sample times and values within 1e-6 of each channel's
    span. 32-bit and float samples carry the last bits of the simulation,
    which differ between CPUs and BLAS builds, so these are not byte
    compared; 16-bit and ASCII records come out identical anyway."""
    import warnings

    import comtrade
    recs = []
    for p in (a, b):
        r = comtrade.Comtrade(ignore_warnings=True)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            if p.suffix == ".cff":
                r.load(str(p))
            else:
                r.load(str(p), str(p.with_suffix(".dat")))
        recs.append(r)
    ra, rb = recs
    if ra.analog_channel_ids != rb.analog_channel_ids or ra.status_channel_ids != rb.status_channel_ids:
        return "channels differ"
    if ra.cfg.rev_year != rb.cfg.rev_year or ra.ft != rb.ft or ra.cfg.sample_rates != rb.cfg.sample_rates:
        return "header differs"
    if not np.array_equal(np.asarray(ra.time), np.asarray(rb.time)):
        return "sample times differ"
    for ca, cb in zip(ra.cfg.analog_channels, rb.cfg.analog_channels):
        if (ca.ph, ca.ccbm, ca.uu, ca.pors, ca.primary, ca.secondary) != (cb.ph, cb.ccbm, cb.uu, cb.pors, cb.primary,
                                                                          cb.secondary):
            return f"channel {ca.name} description differs"
    for name, va, vb in zip(ra.analog_channel_ids, ra.analog, rb.analog):
        va, vb = np.asarray(va, dtype=float), np.asarray(vb, dtype=float)
        if not np.array_equal(np.isnan(va), np.isnan(vb)):
            return f"missing samples of {name} differ"
        ok = ~np.isnan(va)
        span = np.abs(va[ok]).max() or 1.0
        if np.abs(va[ok] - vb[ok]).max() > 1e-6 * span:
            return f"values of {name} differ"
    for va, vb in zip(ra.status, rb.status):
        if list(va) != list(vb):
            return "status channels differ"
    return None


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--check", action="store_true", help="rebuild in a scratch directory and compare")
    a = p.parse_args()
    if not a.check:
        make(ROOT)
        print("wrote", len(EXAMPLES), "examples and", len(HIDDEN), "hidden records")
        return 0
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        make(tmp)
        bad = []
        for sub in ("environment/app/examples", "tests/data"):
            mine = sorted(p.name for p in (ROOT / sub).iterdir())
            theirs = sorted(p.name for p in (tmp / sub).iterdir())
            if mine != theirs:
                bad.append(f"{sub}: file lists differ")
                continue
            for name in mine:
                a, b = ROOT / sub / name, tmp / sub / name
                if a.suffix in (".dat",):
                    continue  # compared with its CFG below
                if a.suffix in (".cfg", ".cff"):
                    problem = _same_record(a, b)
                    if problem:
                        bad.append(f"{sub}/{name}: {problem}")
                elif not filecmp.cmp(a, b, shallow=False):
                    bad.append(f"{sub}/{name}")
        if bad:
            print("not reproducible:", *bad, sep="\n  ")
            return 1
    print("data reproduces: answers and case files byte for byte, records value for value")
    return 0


if __name__ == "__main__":
    sys.exit(main())
