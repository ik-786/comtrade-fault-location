"""Plausible but wrong locators, each one edit away from the reference solution.

Each is what a careful implementation produces when it misses one rule of
COMTRADE or uses a textbook fault location method that this system defeats.
scripts/run_local.py builds every variant from solution/faultloc.py and
requires it to score 0.
"""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class Wrong:
    name: str
    fixed: str
    broken: str
    what: str


_LOOP = '''    r, m, p, kind = results[0]
    z1l = complex(*line["z1_ohm_per_km"]) * length
    z0l = complex(*line["z0_ohm_per_km"]) * length
    k0 = (z0l - z1l) / (3 * z1l)

    def loop(vv, ii):
        if kind == "ABC":
            return vv[0], ii[0]
        ph = kind.rstrip("G")
        if len(ph) == 1:
            k = PH.index(ph)
            return vv[k], ii[k] + k0 * sum(ii)
        a_, b_ = PH.index(ph[0]), PH.index(ph[1])
        return vv[a_] - vv[b_], ii[a_] - ii[b_]
    vl, il = loop(vpost, ipost)
    _, ilp = loop(vpre, ipre)
    di = il - ilp
'''

RESULT = "    r, m, p, kind = results[0]\n"

WRONG = [
    Wrong("takagi_method", RESULT,
          _LOOP + "    m = (vl * di.conjugate()).imag / (z1l * il * di.conjugate()).imag\n",
          "Takagi's one-ended method on the faulted loop, with zero-sequence compensation for ground "
          "faults and the right fault type. Exact only when the fault current is in phase with the "
          "superimposed current at the bus, which the remote source and load flow do not allow."),
    Wrong("reactance_method", RESULT,
          _LOOP + "    m = (vl / il).imag / z1l.imag\n",
          "Simple reactance method: the reactance of the apparent loop impedance. The fault resistance "
          "seen through the remote infeed adds a reactive error."),
    Wrong("ignores_secondary_ratio",
          'if ch["ps"] == "S" and ch["primary"] > 0', 'if False and ch["ps"] == "S" and ch["primary"] > 0',
          "Treats values stored as secondary (PS = S) as primary values."),
    Wrong("ignores_unit_prefix",
          "scale *= PREFIX.get(pref, 1.0)", "pass",
          "Reads kV and kA values as V and A."),
    Wrong("first_rate_only",
          "samp = next((s for s, end in rates if k < end), rates[-1][0])", "samp = rates[0][0]",
          "Uses the first sampling rate for the whole record."),
    Wrong("rate_change_uses_old_rate",
          """            samp = next((s for s, end in rates if k < end), rates[-1][0])
            if k:
                t += 1.0 / samp""",
          """            samp = next((s for s, end in rates if k - 1 < end), rates[-1][0])
            if k:
                t += 1.0 / samp""",
          "Steps into the first sample of a new rate segment with the old rate."),
    Wrong("ignores_timemult",
          "times = [r[1] * timemult * 1e-6 for r in rows]", "times = [r[1] * 1e-6 for r in rows]",
          "Reads DAT timestamps as microseconds without the CFG time multiplier."),
    Wrong("missing_as_zero",
          """                if (missing is not None and x == missing) or (ft == "FLOAT32" and (x != x or x < -3.4e38)):
                    vals.append(None)""",
          """                if (missing is not None and x == missing) or (ft == "FLOAT32" and (x != x or x < -3.4e38)):
                    vals.append(0.0)""",
          "Keeps missing-data markers as zero-valued samples."),
    Wrong("status_bytes_not_words",
          "nwords = (nd + 15) // 16", "nwords = (nd + 7) // 8",
          "Sizes the status part of a binary sample in bytes of 8 channels instead of 16-bit words."),
    Wrong("channels_by_phase_only",
          """        if ch["ccbm"].strip().upper() != ccbm.strip().upper():
            continue
""", "",
          "Takes the first A, B, C voltage and current channels without checking the circuit (ccbm)."),
    Wrong("no_cff",
          'if path.suffix.lower() == ".cff":', 'if False:',
          "Reads only CFG/DAT pairs, not single-file CFF records."),
    Wrong("textbook_phase_selector",
          "    results = sorted((locate(model, k) + (k,) for k in TYPES), key=lambda x: x[0])\n",
          """    di = [abs(a_ - b_) for a_, b_ in zip(ipost, ipre)]
    mx = max(di)
    phs = "".join(p_ for p_, d_ in zip(PH, di) if d_ > 0.3 * mx)
    ground = abs(sum(ipost)) > 0.1 * mx
    if len(phs) == 3:
        guess = "ABC"
    elif len(phs) == 2:
        guess = {"AB": "AB", "BC": "BC", "AC": "CA"}[phs] + ("G" if ground else "")
    else:
        guess = phs + "G"
    results = [locate(model, guess) + (guess,)]
""",
          "Classifies with a superimposed-current phase selector (phases whose current change exceeds 30% "
          "of the largest, ground when 3I0 exceeds 10% of it) instead of testing every fault type."),
]


def apply(source: str, wrongs) -> str:
    for w in wrongs:
        n = source.count(w.fixed)
        if n != 1:
            raise ValueError(f"{w.name}: expected exactly one match, found {n}")
        source = source.replace(w.fixed, w.broken)
    return source
