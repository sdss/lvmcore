# Temperatures of the science telescope

## bench_temperatures.csv.gz

The temperatures inside and outside the optical bench of the science telescope, one value every
5 minutes, from 10 July 2023 to 28 December 2026.

**Why it is here.** The flat field changes with the temperature of the instrument, but
the headers of the spectrograph frames do not have the bench temperatures. The guide camera of the
science telescope records them (`BENTEMPI` inside, `BENTEMPO` outside), but only from MJD 60720 and only
while it guides: not during twilights. This table has them for every time.

**Who reads it.** The data reduction pipeline, `lvmdrp` (`python/lvmdrp/utils/bench_temperature.py`),
when it opens a raw frame. It writes the temperatures into the header of the reduced frames. A value that
is recorded in the data is never replaced: the table is used only if neither the frame nor the guide
camera has one.

| Column | Meaning |
|---|---|
| `time` | middle of the 5 minutes, seconds since 1970-01-01 (UTC) |
| `inside` | sensor 1, inside the bench, deg C (= `BENTEMPI`) |
| `outside` | sensor 2, outside the bench, deg C (= `BENTEMPO`) |

There is no line where the original record has a gap.

### What we started with

The telemetry record of the two sensors, sent by José Gallego on 29 December 2026: `sci_telemetry.parquet`
(359 MB, sha256 `2369802a97deb0eb7c971bc77311ece7f1eb21bbf5d927219d764ae68baa691b`). It has 42,902,670
lines, one for each sensor every 5 s, with the columns `time` (text, UTC), `value` (deg C) and `field`
(`sensor1.temperature` or `sensor2.temperature`). It is too large to keep here.

### What was changed

Only the number of values: the table has the median of each 5 minutes. Nothing was corrected, left out or
filled in. The program is `make_bench_temperatures.py`.

### How it was checked

- Against the values recorded by the guide camera, 13,834 science exposures from MJD 60720 on: median
  difference 0.00 C; all within 0.5 C inside and 1.2 C outside.
- Shifting the times by 3 or 4 hours destroys the agreement: the times are UTC.
- Interpolated to the time of an exposure, the table gives the values of the full record to 0.1 C inside
  and 0.2 C outside for 99 % of the exposures.

### How to extend it

1. Get the record of the two sensors for the time after the end of the table, best with a few days of
   overlap, from the people who run the telemetry at Las Campanas. It can be a Parquet or a CSV file, with
   the columns above.
2. `python make_bench_temperatures.py <record>` adds what is newer. It first compares the two where they
   overlap, and writes nothing if they disagree by more than 0.5 C.
3. Change the dates in this file, and commit both.

If it is not extended, nothing breaks. New science exposures have the values of the guide camera. New
twilights have no temperature inside the bench; the one outside is in their headers as `TEMPSCI`. If the
bench temperatures are one day written into the headers of the spectrograph frames, the table is needed
only for the time before.
