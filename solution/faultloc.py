"""Reference fault locator for a COMTRADE disturbance record.

    python faultloc.py RECORD CASE_JSON

RECORD is a .cfg file (with its .dat beside it) or a 2013 single-file .cff.
CASE_JSON describes the protected line and the remote source. Prints one JSON
object: the fault type, the distance from the recording bus in km and the
fault inception time in seconds after the first sample.

Standard library only. The method:

1. Read the record: every revision and data file type, sampling rates or
   timestamps, missing-data markers, a*x+b scaling, PS secondary-to-primary
   conversion and unit prefixes.
2. Detect the inception from the departure of the bus voltages and line
   currents from a sinusoid fitted to the first cycle.
3. Estimate pre- and post-fault phasors by least squares on the actual sample
   times, with decaying exponentials in the post-fault model to absorb the DC
   offset.
4. The remote source EMF follows from the pre-fault phasors. For each fault
   type, find the distance and fault resistances whose network reproduces the
   measured post-fault line currents from the measured bus voltages; the type
   with the smallest residual is the answer.
"""

from __future__ import annotations

import cmath
import json
import math
import struct
import sys
from pathlib import Path

PH = "ABC"
TYPES = ["AG", "BG", "CG", "AB", "BC", "CA", "ABG", "BCG", "CAG", "ABC"]
LEAK = 1e-6
PREFIX = {"": 1.0, "k": 1e3, "K": 1e3, "M": 1e6, "m": 1e-3}


# --------------------------------------------------------------------- COMTRADE

def _fields(line: str) -> list[str]:
    return [f.strip() for f in line.split(",")]


def read_record(path: Path):
    path = Path(path)
    if path.suffix.lower() == ".cff":
        cfg_text, dat, ft_hint = _split_cff(path.read_bytes())
    else:
        cfg_text = path.read_bytes().decode("latin-1")
        dat_path = next((p for p in (path.with_suffix(".dat"), path.with_suffix(".DAT")) if p.exists()), None)
        if dat_path is None:
            raise SystemExit(f"no DAT file next to {path}")
        dat = dat_path.read_bytes()
    lines = [ln for ln in cfg_text.replace("\r\n", "\n").replace("\r", "\n").split("\n")]
    while lines and not lines[-1].strip():
        lines.pop()
    it = iter(lines)
    head = _fields(next(it))
    rev = head[2] if len(head) > 2 and head[2] else "1991"
    counts = _fields(next(it))
    na = int(counts[1].rstrip("Aa"))
    nd = int(counts[2].rstrip("Dd"))
    analogs = []
    for _ in range(na):
        f = _fields(next(it))
        ch = {"name": f[1], "ph": f[2], "ccbm": f[3], "uu": f[4], "a": float(f[5]), "b": float(f[6]),
              "primary": 1.0, "secondary": 1.0, "ps": "P"}
        if len(f) >= 13:
            ch["primary"], ch["secondary"], ch["ps"] = float(f[10] or 1), float(f[11] or 1), (f[12] or "P").upper()
        analogs.append(ch)
    for _ in range(nd):
        next(it)
    freq = float(_fields(next(it))[0])
    nrates = int(_fields(next(it))[0])
    rates = []
    for _ in range(max(nrates, 1)):
        f = _fields(next(it))
        rates.append((float(f[0]), int(f[1])))
    next(it)  # start time
    next(it)  # trigger time
    ft = _fields(next(it))[0].upper()
    timemult = 1.0
    if rev != "1991":
        try:
            timemult = float(_fields(next(it))[0] or 1)
        except StopIteration:
            pass
    nwords = (nd + 15) // 16
    if ft == "ASCII":
        rows = []
        for ln in dat.decode("latin-1").replace("\r", "\n").split("\n"):
            if not ln.strip():
                continue
            f = _fields(ln)
            vals = []
            for x in f[2:2 + na]:
                vals.append(None if x == "" or x == "99999" else float(x))
            rows.append((int(f[0]), int(f[1]) if f[1] not in ("", "FFFFFFFF") else None, vals))
    else:
        code = {"BINARY": "h", "BINARY32": "i", "FLOAT32": "f"}[ft]
        st = struct.Struct("<II" + code * na + "H" * nwords)
        missing = {"BINARY": -32768, "BINARY32": -2147483648}.get(ft)
        rows = []
        for off in range(0, len(dat) - st.size + 1, st.size):
            u = st.unpack_from(dat, off)
            vals = []
            for x in u[2:2 + na]:
                if (missing is not None and x == missing) or (ft == "FLOAT32" and (x != x or x < -3.4e38)):
                    vals.append(None)
                else:
                    vals.append(float(x))
            rows.append((u[0], u[1] if u[1] != 0xFFFFFFFF else None, vals))
    n = len(rows)
    if nrates >= 1 and rates[0][0] > 0:
        # each sample is 1/samp after the previous one, samp being the rate of
        # the segment the sample belongs to; samples past the last endsamp
        # continue at the last rate
        times, t = [], 0.0
        for k in range(n):
            samp = next((s for s, end in rates if k < end), rates[-1][0])
            if k:
                t += 1.0 / samp
            times.append(t)
    else:
        times = [r[1] * timemult * 1e-6 for r in rows]
        t0 = times[0]
        times = [t - t0 for t in times]
    data = []
    for j, ch in enumerate(analogs):
        mult = ch["a"]
        scale = 1.0
        if ch["ps"] == "S" and ch["primary"] > 0 and ch["secondary"] > 0:
            scale = ch["primary"] / ch["secondary"]
        unit = ch["uu"].strip()
        pref = unit[:-1] if len(unit) > 1 else ""
        scale *= PREFIX.get(pref, 1.0)
        data.append([None if r[2][j] is None else (r[2][j] * mult + ch["b"]) * scale for r in rows])
    return {"freq": freq, "times": times, "analogs": analogs, "data": data}


def _split_cff(raw: bytes):
    """Sections of a 2013 CFF file: CFG text, DAT bytes and the DAT file type.

    Each section starts with a line "--- file type: KIND ---". A binary DAT
    section gives its size in bytes ("--- file type: DAT BINARY: 1234 ---"),
    which must be used because binary data can contain any byte."""
    sections, pos = {}, 0
    marker = b"--- file type:"
    while True:
        start = raw.find(marker, pos)
        if start < 0:
            break
        eol = raw.find(b"\n", start)
        head = raw[start + len(marker):eol].decode("latin-1").strip().rstrip("-").strip()
        body_start = eol + 1
        kind, _, size = head.partition(":")
        words = kind.split()
        if words[0].upper() == "DAT":
            ft = words[1].upper() if len(words) > 1 else "ASCII"
            if size.strip():
                n = int(size.strip())
                sections["DAT"] = (raw[body_start:body_start + n], ft)
                pos = body_start + n
                continue
            nxt = raw.find(marker, body_start)
            sections["DAT"] = (raw[body_start:nxt if nxt >= 0 else len(raw)], ft)
            pos = body_start
            continue
        nxt = raw.find(marker, body_start)
        sections[words[0].upper()] = raw[body_start:nxt if nxt >= 0 else len(raw)]
        pos = body_start
    dat, ft = sections["DAT"]
    return sections["CFG"].decode("latin-1"), dat, ft


def pick(rec, ccbm: str, prefix: str):
    """The A, B, C channels of one circuit (ccbm) whose unit starts with V or A."""
    out = {}
    for ch, vals in zip(rec["analogs"], rec["data"]):
        if ch["ccbm"].strip().upper() != ccbm.strip().upper():
            continue
        unit = ch["uu"].strip()
        if not unit or unit[-1].upper() != prefix:
            continue
        ph = ch["ph"].strip().upper()
        if ph in PH and ph not in out:
            out[ph] = vals
    missing = [p for p in PH if p not in out]
    if missing:
        raise SystemExit(f"no phase {missing} channel for {ccbm} ({prefix})")
    return [out[p] for p in PH]


# ------------------------------------------------------------------ linear algebra

def solve(a, b):
    """Solve a x = b by Gaussian elimination with partial pivoting (complex or real)."""
    n = len(a)
    m = [list(row) + [b[i]] for i, row in enumerate(a)]
    for c in range(n):
        p = max(range(c, n), key=lambda r: abs(m[r][c]))
        m[c], m[p] = m[p], m[c]
        piv = m[c][c]
        for r in range(c + 1, n):
            f = m[r][c] / piv
            if f:
                for k in range(c, n + 1):
                    m[r][k] -= f * m[c][k]
    x = [0] * n
    for r in range(n - 1, -1, -1):
        s = m[r][n] - sum(m[r][k] * x[k] for k in range(r + 1, n))
        x[r] = s / m[r][r]
    return x


def inv3(a):
    cols = [solve(a, [1 if i == j else 0 for i in range(3)]) for j in range(3)]
    return [[cols[j][i] for j in range(3)] for i in range(3)]


def matvec(a, x):
    return [sum(a[i][k] * x[k] for k in range(3)) for i in range(3)]


def madd(*ms):
    return [[sum(m[i][j] for m in ms) for j in range(3)] for i in range(3)]


def mscale(a, s):
    return [[a[i][j] * s for j in range(3)] for i in range(3)]


def seq_to_phase(z1, z0):
    zs, zm = (z0 + 2 * z1) / 3, (z0 - z1) / 3
    return [[zs if i == j else zm for j in range(3)] for i in range(3)]


# ------------------------------------------------------------------------ phasors

def lstsq(rows, ys):
    """Least squares via the normal equations (small, well-scaled problems)."""
    n = len(rows[0])
    ata = [[0.0] * n for _ in range(n)]
    aty = [0.0] * n
    for r, y in zip(rows, ys):
        for i in range(n):
            ri = r[i]
            aty[i] += ri * y
            for j in range(i, n):
                ata[i][j] += ri * r[j]
    for i in range(n):
        for j in range(i):
            ata[i][j] = ata[j][i]
    return solve(ata, aty)


def phasor(times, vals, t_ref, omega, t_lo, t_hi, taus=()):
    """Peak phasor (referred to t_ref) of samples in [t_lo, t_hi]."""
    rows, ys = [], []
    for t, v in zip(times, vals):
        if v is None or t < t_lo or t > t_hi:
            continue
        tt = t - t_ref
        r = [math.cos(omega * tt), -math.sin(omega * tt), 1.0]
        r += [math.exp(-(t - t_lo) / tau) for tau in taus]
        rows.append(r)
        ys.append(v)
    c = lstsq(rows, ys)
    return complex(c[0], c[1])


def inception(times, sigs, omega, t_cycle):
    """First sample where any signal leaves the sinusoid fitted to the first cycle."""
    end = times[0] + t_cycle
    fits = []
    for vals in sigs:
        rows, ys = [], []
        for t, v in zip(times, vals):
            if v is not None and t <= end + 1e-12:
                rows.append([math.cos(omega * t), math.sin(omega * t), 1.0])
                ys.append(v)
        c = lstsq(rows, ys)
        res = [abs(y - (c[0] * r[0] + c[1] * r[1] + c[2])) for r, y in zip(rows, ys)]
        amp = math.hypot(c[0], c[1]) or 1.0
        fits.append((c, max(res) / amp, amp))
    for k, t in enumerate(times):
        if t <= end:
            continue
        for (c, noise, amp), vals in zip(fits, sigs):
            v = vals[k]
            if v is None:
                continue
            dev = abs(v - (c[0] * math.cos(omega * t) + c[1] * math.sin(omega * t) + c[2])) / amp
            if dev > max(6 * noise, 0.01):
                prev = times[k - 1]
                return prev + 0.5 * (t - prev)
    raise SystemExit("no fault found in the record")


# --------------------------------------------------------------------- locating

def fault_y(kind, p):
    rf = max(p[0], 1e-3)
    g = 1 / rf
    y = [[0.0] * 3 for _ in range(3)]
    phases = [PH.index(c) for c in kind.rstrip("G")] if kind != "ABC" else [0, 1, 2]
    grounded = kind.endswith("G")
    if len(phases) == 1:
        y[phases[0]][phases[0]] = g
    elif len(phases) == 2 and not grounded:
        a, b = phases
        y[a][a] = y[b][b] = g / 2
        y[a][b] = y[b][a] = -g / 2
    else:
        gn = 1 / max(p[1], 1e-3) if grounded else 0.0
        den = len(phases) * g + gn
        for a in phases:
            y[a][a] += g
            for b in phases:
                y[a][b] -= g * g / den
    for i in range(3):
        y[i][i] += LEAK
    return y


class Model:
    def __init__(self, zl, zr, v, i, er):
        self.zl, self.zr, self.v, self.i, self.er = zl, zr, v, i, er
        self.scale = math.sqrt(sum(abs(x) ** 2 for x in i))
        self._cache = {}

    def _y12(self, m):
        key = round(m, 12)
        if key not in self._cache:
            y1 = inv3(mscale(self.zl, m))
            y2 = inv3(madd(mscale(self.zl, 1 - m), self.zr))
            j = [a + b for a, b in zip(matvec(y1, self.v), matvec(y2, self.er))]
            self._cache[key] = (y1, y2, j)
        return self._cache[key]

    def residual(self, kind, m, p):
        y1, y2, j = self._y12(m)
        yf = fault_y(kind, p)
        vf = solve(madd(y1, y2, yf), j)
        pred = matvec(y1, [a - b for a, b in zip(self.v, vf)])
        return math.sqrt(sum(abs(a - b) ** 2 for a, b in zip(self.i, pred))) / self.scale


def golden(f, lo, hi, tol):
    g = (math.sqrt(5) - 1) / 2
    a, b = lo, hi
    c, d = b - g * (b - a), a + g * (b - a)
    fc, fd = f(c), f(d)
    while b - a > tol:
        if fc < fd:
            b, d, fd = d, c, fc
            c = b - g * (b - a)
            fc = f(c)
        else:
            a, c, fc = c, d, fd
            d = a + g * (b - a)
            fd = f(d)
    return (a + b) / 2


def fit_params(model, kind, m, start):
    """Fault resistances (ohm) minimising the residual at distance m."""
    nparam = 2 if kind in ("ABG", "BCG", "CAG") else 1
    p = list(start)
    for _ in range(3 if nparam == 2 else 1):
        for k in range(nparam):
            def f(x, k=k):
                q = list(p)
                q[k] = x * x  # resistances are non-negative
                return model.residual(kind, m, q)
            x = golden(f, 0.0, 15.0, 1e-4)
            p[k] = x * x
    return p, model.residual(kind, m, p)


def locate(model, kind):
    best = None
    grid = [0.005 + 0.99 * k / 60 for k in range(61)]
    for m in grid:
        p, r = fit_params(model, kind, m, [1.0, 1.0])
        if best is None or r < best[0]:
            best = (r, m, p)
    r, m0, p0 = best
    step = 0.99 / 60
    state = {"p": p0}

    def f(m):
        p, r = fit_params(model, kind, m, state["p"])
        state["p"] = p
        return r
    m = golden(f, max(0.001, m0 - step), min(0.999, m0 + step), 1e-7)
    p, r = fit_params(model, kind, m, state["p"])
    return r, m, p


# --------------------------------------------------------------------------- main

def main(argv):
    rec = read_record(Path(argv[1]))
    case = json.loads(Path(argv[2]).read_text())
    freq = rec["freq"]
    omega = 2 * math.pi * freq
    cyc = 1 / freq
    times = rec["times"]
    v = pick(rec, case["bus"], "V")
    i = pick(rec, case["line"]["name"], "A")
    t_f = inception(times, v + i, omega, cyc)

    pre_lo, pre_hi = max(times[0], t_f - 2 * cyc - 0.25 * cyc), t_f - 0.25 * cyc
    post_lo, post_hi = t_f + 0.5 * cyc, times[-1]
    taus = (0.005, 0.02, 0.08)  # decaying DC offset, absorbed by a few fixed exponentials
    vpre = [phasor(times, x, t_f, omega, pre_lo, pre_hi) for x in v]
    ipre = [phasor(times, x, t_f, omega, pre_lo, pre_hi) for x in i]
    vpost = [phasor(times, x, t_f, omega, post_lo, post_hi, taus) for x in v]
    ipost = [phasor(times, x, t_f, omega, post_lo, post_hi, taus) for x in i]

    line = case["line"]
    length = line["length_km"]
    zl = seq_to_phase(complex(*line["z1_ohm_per_km"]) * length, complex(*line["z0_ohm_per_km"]) * length)
    zr = seq_to_phase(complex(*case["remote_source"]["z1_ohm"]), complex(*case["remote_source"]["z0_ohm"]))
    # remote EMF from the pre-fault state (positive sequence only, so average the phases)
    er_ph = [a - b for a, b in zip(vpre, matvec(madd(zl, zr), ipre))]
    a = cmath.exp(2j * math.pi / 3)
    e1 = (er_ph[0] + a * er_ph[1] + a * a * er_ph[2]) / 3
    er = [e1, e1 * a * a, e1 * a]

    model = Model(zl, zr, vpost, ipost, er)
    results = sorted((locate(model, k) + (k,) for k in TYPES), key=lambda x: x[0])
    r, m, p, kind = results[0]
    out = {"fault_type": kind, "distance_km": round(m * length, 4), "inception_s": round(t_f, 6)}
    print(json.dumps(out))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
