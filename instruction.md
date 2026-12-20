# Locate a transmission line fault from a COMTRADE record

A digital fault recorder at a substation has captured a line fault. Write `/app/faultloc.py`, which
reads the record and works out what kind of fault it was, where on the line it happened and when
it started:

```
python /app/faultloc.py RECORD CASE_JSON
```

`RECORD` is a COMTRADE record (a `.cfg` with its `.dat`, or a single `.cff`), `CASE_JSON` describes the
protected line and the source at its far end. The program prints one line of JSON with the fault
type, the distance to the fault in km and the inception time.

`/app/docs/SPEC.md` describes the power system, how to find the channels in the record, the output
and how answers are graded. `/app/examples` has two records with their case files and the expected
answers.

Your locator will be run on 26 other records: different networks, fault types, fault resistances
and distances, written in different COMTRADE revisions and data formats. The fault type must be
exact, the distance within 1% of the line length and the inception time within 2 ms, on every
record.

Use a single file and only the Python 3.11 standard library. During grading the locator runs without
site-packages, and every module it imports must come from the standard library.
