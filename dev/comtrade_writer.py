"""Minimal COMTRADE writer (IEEE C37.111 1991, 1999 and 2013 revisions).

Writes CFG + DAT pairs or a single 2013 CFF file, in ASCII, BINARY (int16),
BINARY32 (int32) or FLOAT32 data, with one or several sampling rates or with
timestamps only (nrates = 0), missing-data markers and status channels.
make_data.py reads every file back with the independent `comtrade` package and
compares the values, so a writer bug cannot slip into the hidden data.
"""

from __future__ import annotations

import math
import struct
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path

MISSING = {"BINARY": -32768, "BINARY32": -2147483648}
INT_RANGE = {"ASCII": 99998, "BINARY": 32767, "BINARY32": 2147483647}


@dataclass
class Analog:
    name: str
    ph: str
    ccbm: str
    uu: str
    values: list  # engineering values in channel units (secondary if ps == "S"); None = missing
    primary: float = 1.0
    secondary: float = 1.0
    ps: str = "P"
    skew: float = 0.0
    a: float | None = None  # chosen from the data when None
    b: float = 0.0


@dataclass
class Digital:
    name: str
    values: list
    ph: str = ""
    ccbm: str = ""
    y: int = 0


@dataclass
class Record:
    station: str
    device: str
    rev: str  # "1991", "1999", "2013"
    frequency: float
    analogs: list
    digitals: list
    times: list  # seconds from the first sample, used for DAT timestamps
    rates: list | None  # [(samp, endsamp)], or None for nrates = 0 (timestamps only)
    start: datetime
    trigger: datetime
    ft: str = "ASCII"
    timemult: float = 1.0
    time_code: str = "+0"
    local_code: str = "+0"
    tmq_code: str = "F"
    leapsec: int = 0
    header: str = ""
    extra_lines: list = field(default_factory=list)


def _num(x: float) -> str:
    if float(x).is_integer() and abs(x) < 1e15:
        return str(int(x))
    s = f"{x:.10g}"
    return s


def _date(d: datetime, rev: str) -> str:
    if rev == "1991":
        return d.strftime("%m/%d/%y,%H:%M:%S.") + f"{d.microsecond:06d}"
    return d.strftime("%d/%m/%Y,%H:%M:%S.") + f"{d.microsecond:06d}"


def _scale(ch: Analog, ft: str):
    vals = [v for v in ch.values if v is not None]
    if ch.a is None:
        span = max(abs(v - ch.b) for v in vals) or 1.0
        top = INT_RANGE.get(ft, 32767)
        if ft == "FLOAT32":
            ch.a = 1.0
        else:
            # a round number of significant digits, like real recorders
            raw = span / (0.97 * top)
            e = math.floor(math.log10(raw))
            ch.a = math.ceil(raw / 10 ** (e - 3)) * 10 ** (e - 3)
    raws = []
    for v in ch.values:
        if v is None:
            raws.append(None)
        elif ft == "FLOAT32":
            raws.append((v - ch.b) / ch.a)
        else:
            raws.append(int(round((v - ch.b) / ch.a)))
    return raws


def cfg_text(rec: Record, raws: list) -> str:
    lines = []
    if rec.rev == "1991":
        lines.append(f"{rec.station},{rec.device}")
    else:
        lines.append(f"{rec.station},{rec.device},{rec.rev}")
    na, nd = len(rec.analogs), len(rec.digitals)
    lines.append(f"{na + nd},{na}A,{nd}D")
    for n, (ch, r) in enumerate(zip(rec.analogs, raws), 1):
        present = [x for x in r if x is not None]
        lo, hi = (min(present), max(present))
        if rec.ft != "FLOAT32":
            lo, hi = int(lo), int(hi)
        fields = [str(n), ch.name, ch.ph, ch.ccbm, ch.uu, _num(ch.a), _num(ch.b), _num(ch.skew), _num(lo), _num(hi)]
        if rec.rev != "1991":
            fields += [_num(ch.primary), _num(ch.secondary), ch.ps]
        lines.append(",".join(fields))
    for n, d in enumerate(rec.digitals, 1):
        if rec.rev == "1991":
            lines.append(f"{n},{d.name},{d.y}")
        else:
            lines.append(f"{n},{d.name},{d.ph},{d.ccbm},{d.y}")
    lines.append(_num(rec.frequency))
    if rec.rates is None:
        lines.append("0")
        lines.append(f"0,{len(rec.times)}")
    else:
        lines.append(str(len(rec.rates)))
        lines += [f"{_num(s)},{e}" for s, e in rec.rates]
    lines.append(_date(rec.start, rec.rev))
    lines.append(_date(rec.trigger, rec.rev))
    lines.append(rec.ft)
    if rec.rev != "1991":
        lines.append(_num(rec.timemult))
    if rec.rev == "2013":
        lines.append(f"{rec.time_code},{rec.local_code}")
        lines.append(f"{rec.tmq_code},{rec.leapsec}")
    lines += rec.extra_lines
    return "\r\n".join(lines) + "\r\n"


def dat_bytes(rec: Record, raws: list) -> bytes:
    n = len(rec.times)
    stamps = [int(round(t * 1e6 / rec.timemult)) for t in rec.times]
    nd = len(rec.digitals)
    words = (nd + 15) // 16
    if rec.ft == "ASCII":
        out = []
        for k in range(n):
            row = [str(k + 1), str(stamps[k])]
            row += ["99999" if r[k] is None else str(r[k]) for r in raws]
            row += [str(int(d.values[k])) for d in rec.digitals]
            out.append(",".join(row))
        return ("\r\n".join(out) + "\r\n").encode("ascii")
    code = {"BINARY": "h", "BINARY32": "i", "FLOAT32": "f"}[rec.ft]
    st = struct.Struct("<II" + code * len(raws) + "H" * words)
    out = bytearray()
    for k in range(n):
        vals = []
        for r in raws:
            v = r[k]
            if v is None:
                v = MISSING[rec.ft]
            vals.append(v)
        w = [0] * words
        for j, d in enumerate(rec.digitals):
            if d.values[k]:
                w[j // 16] |= 1 << (j % 16)
        out += st.pack(k + 1, stamps[k], *vals, *w)
    return bytes(out)


def write(rec: Record, path_stem: Path, cff: bool = False) -> list[Path]:
    raws = [_scale(ch, rec.ft) for ch in rec.analogs]
    cfg = cfg_text(rec, raws)
    dat = dat_bytes(rec, raws)
    if cff:
        assert rec.rev == "2013"
        p = path_stem.with_suffix(".cff")
        parts = [b"--- file type: CFG ---\r\n", cfg.encode("ascii"),
                 b"--- file type: INF ---\r\n",
                 b"--- file type: HDR ---\r\n", rec.header.encode("ascii") + (b"\r\n" if rec.header else b"")]
        if rec.ft == "ASCII":
            parts += [b"--- file type: DAT ASCII ---\r\n", dat]
        else:
            parts += [f"--- file type: DAT {rec.ft}: {len(dat)} ---\r\n".encode("ascii"), dat]
        p.write_bytes(b"".join(parts))
        return [p]
    c, d = path_stem.with_suffix(".cfg"), path_stem.with_suffix(".dat")
    c.write_bytes(cfg.encode("ascii"))
    d.write_bytes(dat)
    out = [c, d]
    if rec.header:
        h = path_stem.with_suffix(".hdr")
        h.write_bytes(rec.header.encode("ascii") + b"\r\n")
        out.append(h)
    return out
