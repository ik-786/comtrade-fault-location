"""Exact time-domain solution of the faulted two-source network.

The network (all quantities in primary ohms, volts and amperes):

    E_S --[Z_S]-- bus S --[m * line]-- F --[(1-m) * line]-- bus R --[Z_R]-- E_R
                    |                  |
               [feeder load]      [fault branch]
                    |                  |
                  ground             ground

E_S and E_R are ideal positive-sequence sources. Every series element is a
balanced three-phase RL impedance with its own positive- and zero-sequence
values, so in the phase domain it is a 3x3 matrix with self (Z0 + 2 Z1)/3 and
mutual (Z0 - Z1)/3. The feeder load is a grounded-star RL load. The fault is a
resistive network between the phases at F and ground (fault_conductance).

The state is x = [i1, i3, i2]: the line current leaving bus S, the feeder
current and the current from F to bus R. Before and after the fault the
network is linear and time invariant, x' = A x + B u(t) with sinusoidal u, so
the solution is the steady-state sinusoid plus exp(A t) applied to the initial
mismatch, evaluated in closed form at every sample instant. There is no time
stepping and no discretisation error.

A 1 Mohm leakage from every phase at F to ground keeps the fault conductance
matrix invertible when the fault does not involve all phases. Its current is
below 1 A at 400 kV and is part of the model.
"""

from __future__ import annotations

import numpy as np
from scipy.linalg import expm

LEAK = 1e-6  # siemens, every phase at F to ground

PHASES = "ABC"
A_OP = np.exp(2j * np.pi / 3)


def seq_to_phase(z1: complex, z0: complex) -> np.ndarray:
    """3x3 phase impedance of a balanced element from its sequence values."""
    zs, zm = (z0 + 2 * z1) / 3, (z0 - z1) / 3
    return np.full((3, 3), zm, dtype=complex) + np.eye(3) * (zs - zm)


def rl(z: np.ndarray, omega: float) -> tuple[np.ndarray, np.ndarray]:
    return z.real.copy(), z.imag / omega


def fault_conductance(kind: str, rf: float, rg: float) -> np.ndarray:
    """Conductance matrix of the fault branch seen from the phases at F.

    AG, BG, CG   the phase to ground through rf
    AB, BC, CA   rf between the two phases
    ABG, BCG, CAG  each faulted phase through rf to a common point, the
                 common point to ground through rg
    ABC          each phase through rf to a common point that is not grounded
    """
    rf = max(rf, 1e-3)
    phases = [PHASES.index(p) for p in kind.rstrip("G")] if kind != "ABC" else [0, 1, 2]
    grounded = kind.endswith("G")
    g = 1.0 / rf
    if len(phases) == 1:
        y = np.zeros((3, 3))
        y[phases[0], phases[0]] = g
        return y
    if len(phases) == 2 and not grounded:
        y = np.zeros((3, 3))
        p, q = phases
        y[p, p] = y[q, q] = g / 2
        y[p, q] = y[q, p] = -g / 2
        return y
    # star of rf branches to a common node N, N to ground through rg (or open)
    gn = 1.0 / max(rg, 1e-3) if grounded else 0.0
    k = len(phases)
    y = np.zeros((3, 3))
    for p in phases:
        y[p, p] += g
    denom = k * g + gn
    for p in phases:
        for q in phases:
            y[p, q] -= g * g / denom
    return y


class Network:
    def __init__(self, case: dict):
        f = case["frequency_hz"]
        self.omega = w = 2 * np.pi * f
        line = case["line"]
        length = line["length_km"]
        zl = seq_to_phase(complex(*line["z1_ohm_per_km"]) * length, complex(*line["z0_ohm_per_km"]) * length)
        zs = seq_to_phase(complex(*case["local_source"]["z1_ohm"]), complex(*case["local_source"]["z0_ohm"]))
        zr = seq_to_phase(complex(*case["remote_source"]["z1_ohm"]), complex(*case["remote_source"]["z0_ohm"]))
        zload = np.eye(3) * complex(*case["feeder_load_ohm"])
        m = case["fault"]["m"]
        self.Rs, self.Ls = rl(zs, w)
        self.R1, self.L1 = rl(m * zl, w)
        self.R2, self.L2 = rl((1 - m) * zl + zr, w)
        self.Rld, self.Lld = rl(zload, w)
        vph = case["nominal_kv"] * 1e3 / np.sqrt(3) * np.sqrt(2)
        rot = np.array([1, A_OP ** 2, A_OP])  # A, B, C with B lagging
        es = case["local_source"]["e_pu"] * vph * np.exp(1j * np.radians(case["local_source"]["angle_deg"])) * rot
        er = case["remote_source"]["e_pu"] * vph * np.exp(1j * np.radians(case["remote_source"]["angle_deg"])) * rot
        self.U = np.concatenate([es, er])
        f_ = case["fault"]
        self.pre = self._system(np.eye(3) * LEAK)
        self.post = self._system(fault_conductance(f_["type"], f_["rf_ohm"], f_.get("rg_ohm", 0.0)) + np.eye(3) * LEAK)

    def _system(self, yf: np.ndarray):
        K = np.linalg.inv(yf)
        Z, I = np.zeros((3, 3)), np.eye(3)
        M = np.block([[self.Ls, self.Ls + self.Lld, Z], [self.L1, -self.Lld, Z], [Z, Z, self.L2]])
        N = np.block([[-self.Rs, -(self.Rs + self.Rld), Z],
                      [-(self.R1 + K), self.Rld, K],
                      [K, Z, -(K + self.R2)]])
        Bu = np.block([[I, Z], [Z, Z], [Z, -I]])
        Minv = np.linalg.inv(M)
        A = Minv @ N
        B = Minv @ Bu
        X = np.linalg.solve(1j * self.omega * np.eye(9) - A, B @ self.U)  # steady-state phasor of x
        return A, B, X

    def _u(self, t):
        return (self.U[:, None] * np.exp(1j * self.omega * t)[None, :]).real

    def solve(self, times: np.ndarray, t_fault: float) -> dict:
        """Bus voltage, line current and feeder current at the given instants."""
        times = np.asarray(times, dtype=float)
        x = np.empty((9, times.size))
        for (A, B, X), sel, t0, x0 in self._segments(times, t_fault):
            ts = times[sel]
            xp = (X[:, None] * np.exp(1j * self.omega * ts)[None, :]).real
            xp0 = (X * np.exp(1j * self.omega * t0)).real
            d0 = x0 - xp0
            x[:, sel] = xp + np.stack([expm(A * (t - t0)) @ d0 for t in ts], axis=1)
        dx = np.empty_like(x)
        for (A, B, X), sel, _, _ in self._segments(times, t_fault, states=x):
            dx[:, sel] = A @ x[:, sel] + B @ self._u(times[sel])
        i1, i3 = x[0:3], x[3:6]
        v = self.Rld @ i3 + self.Lld @ dx[3:6]
        return {"v": v, "i_line": i1, "i_feeder": i3}

    def _segments(self, times, t_fault, states=None):
        pre = times < t_fault
        A, B, X = self.pre
        start = min(times[0], t_fault)
        x_start = (X * np.exp(1j * self.omega * start)).real  # steady state before the fault
        segs = [(self.pre, pre, start, x_start)]
        # state at the fault instant, propagated from the pre-fault steady state (it is steady)
        x_f = (X * np.exp(1j * self.omega * t_fault)).real
        segs.append((self.post, ~pre, t_fault, x_f))
        return segs

    def phasors(self, which: str) -> dict:
        """Steady-state phasors (peak) of the measured quantities, pre or post fault."""
        A, B, X = self.pre if which == "pre" else self.post
        dX = 1j * self.omega * X
        i1, i3 = X[0:3], X[3:6]
        return {"v": self.Rld @ i3 + self.Lld @ dX[3:6], "i_line": i1, "i_feeder": i3}
