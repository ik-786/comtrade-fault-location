"""Checks dev/simulate.py against an independent formulation.

simulate.py reduces the network to nine branch currents and solves the ODE in
closed form. This script builds the same network from its branches instead, as
a nodal circuit (bus S, fault point F, bus R), and integrates it with the
trapezoidal rule and a 5 microsecond step, EMTP style, with two backward Euler
half steps at the fault instant. The waveforms must agree to a small fraction
of their amplitude; the steady states are also compared with a nodal phasor
solution.

    python dev/check_simulator.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import simulate as sim  # noqa: E402
from make_data import sample_case  # noqa: E402


def branches(net_case):
    w = 2 * np.pi * net_case["frequency_hz"]
    line = net_case["line"]
    L = line["length_km"]
    zl = sim.seq_to_phase(complex(*line["z1_ohm_per_km"]) * L, complex(*line["z0_ohm_per_km"]) * L)
    zs = sim.seq_to_phase(complex(*net_case["local_source"]["z1_ohm"]), complex(*net_case["local_source"]["z0_ohm"]))
    zr = sim.seq_to_phase(complex(*net_case["remote_source"]["z1_ohm"]), complex(*net_case["remote_source"]["z0_ohm"]))
    m = net_case["fault"]["m"]
    zload = np.eye(3) * complex(*net_case["feeder_load_ohm"])
    # (from node, to node, impedance); node 0 = ES, 1 = S, 2 = F, 3 = R, 4 = ER, -1 = ground
    return w, [(0, 1, zs), (1, 2, m * zl), (2, 3, (1 - m) * zl), (3, 4, zr), (1, -1, zload)]


def phasor_check(case):
    net = sim.Network(case)
    w, br = branches(case)
    es, er = net.U[:3], net.U[3:]
    out = {}
    for which, yf in (("pre", np.eye(3) * sim.LEAK),
                      ("post", sim.fault_conductance(case["fault"]["type"], case["fault"]["rf_ohm"],
                                                     case["fault"].get("rg_ohm", 0.0)) + np.eye(3) * sim.LEAK)):
        Y = np.zeros((9, 9), dtype=complex)  # nodes S, F, R
        J = np.zeros(9, dtype=complex)
        idx = {1: 0, 2: 3, 3: 6}
        for a, b, z in br:
            y = np.linalg.inv(z)
            for n1, n2 in ((a, b), (b, a)):
                if n1 in idx:
                    i = idx[n1]
                    Y[i:i + 3, i:i + 3] += y
                    if n2 in idx:
                        j = idx[n2]
                        Y[i:i + 3, j:j + 3] -= y
                    elif n2 == 0:
                        J[i:i + 3] += y @ es
                    elif n2 == 4:
                        J[i:i + 3] += y @ er
        Y[3:6, 3:6] += yf
        V = np.linalg.solve(Y, J)
        ph = net.phasors(which)
        il = np.linalg.inv(br[1][2]) @ (V[0:3] - V[3:6])
        out[which] = max(np.abs(V[0:3] - ph["v"]).max() / np.abs(V[0:3]).max(),
                         np.abs(il - ph["i_line"]).max() / np.abs(il).max())
    return out


def emtp(case, times, t_fault, dt=5e-6):
    net = sim.Network(case)
    w, br = branches(case)
    yf_post = sim.fault_conductance(case["fault"]["type"], case["fault"]["rf_ohm"],
                                    case["fault"].get("rg_ohm", 0.0)) + np.eye(3) * sim.LEAK
    yf_pre = np.eye(3) * sim.LEAK
    idx = {1: 0, 2: 3, 3: 6}
    RL = [(a, b, z.real, z.imag / w) for a, b, z in br]
    pre = net.phasors("pre")

    def esrc(t):
        u = (net.U * np.exp(1j * w * t)).real
        return {0: u[:3], 4: u[3:]}

    # initial state: pre-fault steady state at t0, from the phasors
    t = times[0]
    rot = np.exp(1j * w * t)
    vs = pre["v"]
    vf = vs - br[1][2] @ pre["i_line"]
    i2 = pre["i_line"] - sim.LEAK * vf
    vr = vf - br[2][2] @ i2
    I = [pre["i_line"] + pre["i_feeder"], pre["i_line"], i2, i2, pre["i_feeder"]]
    Vn = {1: (vs * rot).real, 2: (vf * rot).real, 3: (vr * rot).real}
    cur = [(x * rot).real for x in I]
    e = esrc(t)

    def vb(a, b, V, e):
        va = e[a] if a in e else (V[a] if a in V else np.zeros(3))
        vbb = e[b] if b in e else (V[b] if b in V else np.zeros(3))
        return va - vbb

    vprev = [vb(a, b, Vn, e) for a, b, _, _ in RL]
    out_t, out_v, out_i = [], [], []
    cache = {}
    k = 0
    tt = t
    switched = False
    targets = list(times)
    ti = 0
    while ti < len(targets):
        if tt > targets[ti] + dt / 2:
            raise RuntimeError(f"stepped past the sample at t={targets[ti]}")
        if abs(targets[ti] - tt) < dt / 2:
            out_t.append(tt)
            out_v.append(Vn[1].copy())
            out_i.append(cur[1].copy())
            ti += 1
            continue
        steps = []
        if not switched and tt + dt > t_fault - 1e-12:
            # step exactly to the fault instant, then two backward-Euler half steps
            if t_fault - tt > 1e-12:
                steps.append(("trap", t_fault - tt, yf_pre))
            steps += [("be", dt / 2, yf_post), ("be", dt / 2, yf_post)]
            switched = True
        else:
            steps.append(("trap", dt, yf_post if switched else yf_pre))
        for method, h, yf in steps:
            tn = tt + h
            e = esrc(tn)
            Y = np.zeros((9, 9))
            J = np.zeros(9)
            hist = []
            for bi, ((a, b, R, Lm), i_old, v_old) in enumerate(zip(RL, cur, vprev)):
                key = (bi, method, round(h, 12))
                if key not in cache:
                    if method == "trap":
                        G = np.linalg.inv(R + 2 * Lm / h)
                        cache[key] = (G, G @ (2 * Lm / h - R))
                    else:
                        G = np.linalg.inv(R + Lm / h)
                        cache[key] = (G, G @ (Lm / h))
                G, P = cache[key]
                hh = G @ v_old + P @ i_old if method == "trap" else P @ i_old
                hist.append((G, hh))
                # i_ab = G (va - vb) + hh
                for n1, n2, sgn in ((a, b, 1), (b, a, -1)):
                    if n1 in idx:
                        i = idx[n1]
                        Y[i:i + 3, i:i + 3] += G
                        J[i:i + 3] -= sgn * hh
                        if n2 in idx:
                            j = idx[n2]
                            Y[i:i + 3, j:j + 3] -= G
                        elif n2 in e:
                            J[i:i + 3] += G @ e[n2]
            Y[3:6, 3:6] += yf
            V = np.linalg.solve(Y, J)
            Vn = {1: V[0:3], 2: V[3:6], 3: V[6:9]}
            new_cur, new_v = [], []
            for (a, b, R, Lm), (G, hh) in zip(RL, hist):
                v = vb(a, b, Vn, e)
                new_cur.append(G @ v + hh)
                new_v.append(v)
            cur, vprev, tt = new_cur, new_v, tn
            k += 1
    return np.array(out_t), np.array(out_v).T, np.array(out_i).T


def main():
    rng = np.random.default_rng(7)
    worst = 0.0
    for n in range(4):
        case = sample_case(rng, f"check{n}")
        print(case["fault"]["type"], "m=%.3f rf=%.2f" % (case["fault"]["m"], case["fault"]["rf_ohm"]),
              "phasor mismatch", {k: f"{v:.1e}" for k, v in phasor_check(case).items()})
        f = case["frequency_hz"]
        dt = 5e-6
        # the fault lands between output samples, 7 steps after one, so no sample sits on the
        # discontinuity or inside the switching steps
        t_fault = (20 * round(2.3 / f / dt / 20) + 7) * dt
        times = np.arange(0, round(6 / f / dt)) * dt
        times = times[::20]
        net = sim.Network(case)
        exact = net.solve(times, t_fault)
        tt, v, i = emtp(case, times, t_fault, dt)
        ev = np.abs(v - exact["v"]).max() / np.abs(exact["v"]).max()
        ei = np.abs(i - exact["i_line"]).max() / np.abs(exact["i_line"]).max()
        print(f"   time domain: voltage {ev:.2e}, current {ei:.2e} (relative to peak)")
        worst = max(worst, ev, ei)
    print("worst", worst)
    return 0 if worst < 2e-3 else 1


if __name__ == "__main__":
    sys.exit(main())
