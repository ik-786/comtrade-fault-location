# comtrade-fault-location

[![CI](https://github.com/ik-786/comtrade-fault-location/actions/workflows/ci.yml/badge.svg)](https://github.com/ik-786/comtrade-fault-location/actions/workflows/ci.yml)
![python](https://img.shields.io/badge/python-3.11-blue) ![format](https://img.shields.io/badge/format-Terminal--Bench%20%2F%20Harbor-lightgrey) ![license](https://img.shields.io/badge/license-MIT-lightgrey)

An agent benchmark task in the [Terminal-Bench](https://www.tbench.ai/) / Harbor format, from power system
protection: read a digital fault recorder's COMTRADE record and work out the fault type, the distance
to the fault along the transmission line and the moment it started, with the standard library only.

![The power system of every record](docs/network.svg)

The agent gets a specification (`environment/app/docs/SPEC.md`), two example records and no COMTRADE
library. Its locator is run on 26 hidden records from 26 different networks. The expected answers are
not produced by any locator: they are the faults the records were simulated with. One wrong fault
type, one distance more than 1% of the line length off, or one inception time more than 2 ms off
scores 0.

## Why it is hard

Fault location is a textbook subject, and the textbook methods are the trap.

- **One-ended methods are not exact here.** The simple reactance method assumes the fault resistance
  adds no reactance; Takagi's method assumes the fault current is in phase with the change in current
  seen at the bus. With a strong remote source, a different source angle and load flowing either way,
  neither holds. On the hidden records Takagi's method misses by more than 1% of the line on 10 of the
  26, the reactance method on 18, even when both are given the right fault type and exact phasors.
  The case file gives what an exact method needs (the line and the remote source); using it is the task.
- **The decaying DC offset.** Transmission networks have X/R ratios of 10 to 35, so the fault currents
  carry DC offsets that last for many cycles. A one-cycle DFT taken too early reads them as
  fundamental.
- **Classification.** A double-phase-to-ground fault with a high ground resistance carries little
  zero-sequence current. A phase selector with fixed thresholds calls two hidden records phase-to-phase
  faults.
- **COMTRADE is three standards.** The 1991, 1999 and 2013 revisions differ in the header, the channel
  lines, the date format and what follows the file type. Data comes as ASCII, 16-bit, 32-bit or float
  samples, in a CFG/DAT pair or one CFF file whose binary section has to be cut by its byte count.
  Sample times come from one or several rates (and the rate of a new segment applies to the step into
  its first sample) or, when `nrates` is 0, only from the timestamps and the time multiplier. Values
  can be secondary (`PS = S`), in kA, offset by `b`, or missing. The status channels decide the size of
  a binary sample. The channels come in any order, beside other feeders' currents.

## How it is graded

![How the task is graded](docs/grading.svg)

[`tests/test_outputs.py`](tests/test_outputs.py) runs `/app/faultloc.py` on each hidden record through
[`tests/sandbox.py`](tests/sandbox.py): Python starts without site-packages, every imported module must
come from the standard library and no process may be started, so a COMTRADE package copied into `/app`
cannot do the work. [`tests/check.py`](tests/check.py) compares the answer with the simulated fault.

### Where the records come from

[`dev/simulate.py`](dev/simulate.py) solves the network in the picture above in closed form. Before and
after the fault the network is linear and time invariant, so the line, feeder and source currents are a
sinusoid plus matrix exponentials of the initial mismatch, evaluated exactly at every sample instant:
no time step, no integration error. Every element is a coupled three-phase RL impedance built from its
positive- and zero-sequence values, and the fault is one of ten resistive networks.

[`dev/check_simulator.py`](dev/check_simulator.py) checks that solution against an independent one: the
same network built branch by branch as a nodal circuit, integrated EMTP style with the trapezoidal rule
and a 5 microsecond step. The two agree to about 1e-7 of the peak values, and the steady states agree
with a nodal phasor solution to 1e-11.

[`dev/make_data.py`](dev/make_data.py) draws each network and fault from a fixed seed, adds a recorder
(CT and VT ratios, noise, quantisation, other feeders, a DC channel, status channels) and writes the
record with [`dev/comtrade_writer.py`](dev/comtrade_writer.py). Every record is then read back with the
independent [`comtrade`](https://pypi.org/project/comtrade/) package, and its values and sample times
must match what was written. CI rebuilds everything and fails if an answer or case file changes by one
byte or a record by more than 1e-6 of a channel's range (32-bit and float samples keep the last bits of
the simulation, which differ between CPUs).

## Hidden records

| record | fault | what it exercises |
|---|---|---|
| `r01_1999_ascii` | AG | 1999 ASCII, 35 to 60 ohm fault resistance |
| `r02_1999_binary_secondary` | BC | voltages and currents in secondary units, shuffled channels, offsets |
| `r03_1991_ascii` | CAG | the 1991 revision, 12 samples per cycle |
| `r04_1991_binary` | ABC | 1991 binary, just over one cycle of pre-fault data |
| `r05_2013_binary32` | AB | 2013 revision, 32-bit samples |
| `r06_2013_float32` | CG | float samples, a 33 km line |
| `r07_2013_cff_ascii` | BCG | single-file CFF with ASCII data |
| `r08_2013_cff_binary` | CA | CFF with binary data, shuffled channels |
| `r09_two_rates` | AG | 16 samples per cycle before the fault, 64 after |
| `r10_timestamps_only` | BG | `nrates = 0`, 1000 Hz on a 60 Hz system |
| `r11_timestamps_timemult` | ABG | timestamps with a time multiplier of 2 |
| `r12_missing_samples` | CG | missing-data markers, 24 status channels (two status words) |
| `r13_kiloamperes` | BC | currents in kA, 32-bit samples, offsets |
| `r14_float32_secondary` | ABC | float samples in secondary units with offsets |
| `r15_three_rates` | CAG | three sampling rates |
| `r16_ascii_shuffled` | AB | shuffled channels, a DC channel, high phase-to-phase resistance |
| `r17_high_resistance` | AG | 45 to 60 ohm, shuffled channels |
| `r18_high_resistance_2013` | CG | 45 to 60 ohm, secondary currents |
| `r19_phase_resistance` | CA | high phase-to-phase resistance |
| `r20_short_record` | BCG | short record, little time for the DC offset to decay |
| `r21_secondary_volts_only` | BG | only the voltages in secondary units |
| `r22_cff_float32` | ABG | CFF with float samples |
| `r23_three_phase_resistive` | ABC | resistive three-phase fault, two rates |
| `r24_timestamps_50hz` | AG | ASCII timestamps only, 50 Hz |
| `r25_weak_ground` | ABG | zero-sequence current 5 to 9% of the fault current |
| `r26_weak_ground_cff` | CAG | the same in a CFF with 32-bit samples, shuffled |

## Validation

`python scripts/run_local.py --all` runs the verifier on the reference locator, on no locator and on 12
wrong locators, each the reference with one edit
([`validation/wrong_solutions.py`](validation/wrong_solutions.py)). The reference finds every fault: its
largest distance error is 0.16% of the line length, its largest inception error 0.5 ms. No locator and
every wrong locator score 0.

| mistake | records it fails |
|---|---|
| `takagi_method`: Takagi's one-ended method, given the right fault type | 10 of 26 |
| `reactance_method`: simple reactance method, given the right fault type | 18 of 26 |
| `ignores_secondary_ratio`: `PS = S` values read as primary | 4 of 26 |
| `ignores_unit_prefix`: kV and kA read as V and A | 22 of 26 |
| `first_rate_only`: the first sampling rate used for the whole record | 3 of 26 |
| `rate_change_uses_old_rate`: the step into a new rate segment taken at the old rate | 3 of 26 |
| `ignores_timemult` | 1 of 26 |
| `missing_as_zero`: missing-data markers kept as zeros | 1 of 26 |
| `status_bytes_not_words`: status channels sized in bytes instead of 16-bit words | 1 of 26 |
| `channels_by_phase_only`: first A, B, C channels taken whatever their circuit | 5 of 26 |
| `no_cff`: no single-file CFF support | 4 of 26 |
| `textbook_phase_selector`: fixed-threshold phase selector instead of testing every fault type | 2 of 26 |

`python scripts/run_local.py --matrix` prints which records catch which mistake.

## The reference locator

[`solution/faultloc.py`](solution/faultloc.py), standard library only:

1. Reads the record, in every revision and file type.
2. Finds the inception where the bus voltages or line currents leave a sinusoid fitted to the first
   cycle.
3. Estimates pre- and post-fault phasors by least squares on the actual sample times, with a few
   decaying exponentials in the post-fault model to absorb the DC offset.
4. Gets the remote source EMF from the pre-fault phasors. Then, for each of the ten fault types, it
   searches for the distance and fault resistances whose network turns the measured bus voltages into
   the measured line currents. The type with the smallest residual wins.

It runs in about a second per record.

## Layout

```text
instruction.md                 the task statement the agent sees
task.toml                      metadata and time limits
environment/Dockerfile         python:3.11-slim with pytest
environment/app/docs/SPEC.md   the specification
environment/app/examples/      two records, their case files and answers
solution/faultloc.py           reference locator (oracle), standard library only
solution/solve.sh              installs it as /app/faultloc.py
tests/test.sh                  runs the verifier, writes /logs/verifier/reward.txt (1 = pass)
tests/test_outputs.py          runs the locator on each hidden record
tests/check.py                 compares an answer with the simulated fault
tests/sandbox.py               standard library only, no site-packages, no processes
tests/data/                    hidden records, case files and answers
validation/wrong_solutions.py  the wrong locators, as exact edits of the reference
dev/simulate.py                closed-form solution of the faulted network
dev/check_simulator.py         checks it against an EMTP-style nodal solver
dev/comtrade_writer.py         COMTRADE writer for the three revisions
dev/make_data.py               builds every record and reads it back with the comtrade package
scripts/run_local.py           runs the task without Docker
```

## Running it

With Docker:

```bash
docker build -t task-env environment
# reference locator, expect 1
docker run --rm -v "$PWD/tests:/tests" -v "$PWD/solution:/solution" task-env \
  bash -c "bash /solution/solve.sh && bash /tests/test.sh; cat /logs/verifier/reward.txt"
# no locator, expect 0
docker run --rm -v "$PWD/tests:/tests" task-env bash -c "bash /tests/test.sh; cat /logs/verifier/reward.txt"
```

Without Docker (Python 3.11 and pytest), from the repository root:

```bash
python scripts/run_local.py --oracle
python scripts/run_local.py --solution my_locator.py
python scripts/run_local.py --all
python scripts/run_local.py --matrix
```

Rebuilding the data needs numpy, scipy and comtrade:

```bash
pip install numpy==2.5.3 scipy==1.18.1 comtrade==0.3.2   # Python 3.13
python dev/make_data.py --check
python dev/check_simulator.py
```

## Notes

- The hidden records and the reference locator are public in this repository, so the task suits
  demonstration and agent development, not contamination-free evaluation. For a private benchmark,
  keep `tests/data/`, `solution/` and `validation/` out of any public copy.
- All networks are synthetic. The model leaves out line shunt capacitance, CT saturation and breaker
  operation on purpose: with them the true distance would depend on modelling choices the agent cannot
  know, and the task is about using what the record and the case file do contain.
- The 1 Mohm leakage from each phase at the fault point to ground in the simulator keeps the fault
  conductance matrix invertible for faults that do not involve every phase. Its current is under 1 A.

## Related

- [semi-batch-reactor-safety-control](https://github.com/ik-786/semi-batch-reactor-safety-control): keep
  an exothermic semi-batch reactor inside its safety limits.
- [can-dbc-decoder-task](https://github.com/ik-786/can-dbc-decoder-task): decode CAN and J1939 traces
  with a DBC file.
- [water-network-sim-repair](https://github.com/ik-786/water-network-sim-repair): repair a water network
  simulator with 11 regime-specific defects.

## License

MIT
