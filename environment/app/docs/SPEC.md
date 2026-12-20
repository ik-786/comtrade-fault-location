# Fault location from a COMTRADE disturbance record

## Interface

```
python /app/faultloc.py RECORD CASE_JSON
```

`RECORD` is the path of a COMTRADE record: a `.cfg` file whose `.dat` file is beside it, or a single
`.cff` file. `CASE_JSON` describes the faulted line. The program prints one line of JSON to standard
output and exits with status 0:

```json
{"fault_type": "BCG", "distance_km": 41.27, "inception_s": 0.04172}
```

## The power system

```
   (unknown network)                      protected line                     remote source
  sources, feeders  ===  bus S  ----[ m * line ]---- F ----[ (1-m) * line ]----  bus R ---[Z_R]--- E_R
                           |                         |
                     recorder here             fault branch
```

The disturbance recorder is at bus S. It records the three phase-to-ground voltages of bus S and the
three currents of the protected line, measured at bus S and positive when flowing from the bus into
the line. It also records other channels (other feeders, the neutral current, station DC) that the
locator may ignore.

- The **protected line** runs from bus S to bus R. It is transposed and uniform, with series
  impedance `z1_ohm_per_km` (positive sequence) and `z0_ohm_per_km` (zero sequence). Shunt
  capacitance is neglected. In the phase domain a length `x` of line is a 3x3 matrix with self
  impedance `x (z0 + 2 z1) / 3` and mutual impedance `x (z0 - z1) / 3`.
- **Bus R** is fed only by the remote source: an ideal balanced positive-sequence EMF behind the
  impedance `Z_R` (`z1_ohm`, `z0_ohm`, same phase-domain form). Nothing else is connected at bus R.
- **Behind bus S** there are sources and other feeders that are not described. Nothing about them
  is needed beyond what the recorder measures.
- All sources run at the nominal frequency of the record (the CFG line frequency) for the whole
  record. The network is linear: no saturation, no breaker opens during the record, and the only
  change is the fault.
- The **fault** is a single resistive connection at a point F on the line, at distance `m * length`
  from bus S:

| type | connection |
|---|---|
| `AG`, `BG`, `CG` | the phase to ground through `Rf` |
| `AB`, `BC`, `CA` | `Rf` between the two phases |
| `ABG`, `BCG`, `CAG` | each of the two phases through `Rf` to a common point, the common point to ground through `Rg` |
| `ABC` | each phase through `Rf` to a common point that is not grounded |

  `Rf` and `Rg` are unknown and can be anywhere from 0 to 60 ohm. Three-phase faults are always
  reported as `ABC` (a balanced fault carries no ground current, so grounding cannot be seen).

The fault starts once, after at least one full cycle of pre-fault recording, and lasts until the
end of the record. Before the fault the system is in steady state. All impedances are in primary
ohms.

## The case file

```json
{
  "bus": "HILLCREST 138",
  "line": {"name": "L662", "length_km": 209.6, "z1_ohm_per_km": [0.03255, 0.3065],
           "z0_ohm_per_km": [0.21998, 0.85344]},
  "remote_source": {"z1_ohm": [0.185825, 1.690761], "z0_ohm": [0.112082, 1.59786]},
  "nominal_kv": 138.0
}
```

Complex values are `[real, imaginary]`. `nominal_kv` is the phase-to-phase nominal voltage.

## Finding the channels

The bus voltages are the analog channels whose circuit component (`ccbm`) is `bus` and whose phase
(`ph`) is `A`, `B` or `C`. The line currents are the channels whose `ccbm` is the line `name` and whose
phase is `A`, `B` or `C`. Voltage channel units end in `V` and current channel units end in `A`,
possibly with a `k` prefix (`kV`, `kA`). Channel order in the record is arbitrary. Compare `ccbm`
values without regard to case or surrounding spaces.

## The records

Records follow IEEE C37.111 in its 1991, 1999 or 2013 revision. Across the records you will meet:
ASCII, BINARY, BINARY32 and FLOAT32 data files; CFG/DAT pairs and 2013 single-file CFF records; one or
several sampling rates, and records with `nrates = 0` whose sample times are only in the data file
timestamps; time multipliers; missing-data markers; non-zero channel offsets `b`; values stored in
secondary units (`PS = S`); and status channels. Sampling rates range from 12 to 128 samples per
cycle, and some are not a whole number of samples per cycle.

## Output

| key | value |
|---|---|
| `fault_type` | one of `AG BG CG AB BC CA ABG BCG CAG ABC` |
| `distance_km` | distance from bus S to the fault, along the line |
| `inception_s` | time the fault started, in seconds after the first sample of the record |

## Grading

Your locator is run on 26 records you have not seen, from different networks (50 and 60 Hz, 115 to
400 kV, lines of 25 to 220 km, power flowing either way, faults anywhere along the line). For each
record the answer is right when:

- `fault_type` is exactly the fault type,
- `distance_km` is within **1% of the line length** of the true distance, and
- `inception_s` is within **2 ms** of the true inception time.

Every record must be right. The program must use only the Python 3.11 standard library: during
grading it runs without site-packages, every module it imports must come from the standard library,
and it may not start processes. It has 120 seconds per record.
