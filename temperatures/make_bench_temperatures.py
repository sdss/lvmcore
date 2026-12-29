#!/usr/bin/env python
"""Make or extend bench_temperatures.csv.gz from a telemetry record of the two bench sensors.

    python make_bench_temperatures.py <record>           add what is newer than the table
    python make_bench_temperatures.py <record> --new     make the table again from this record only

The record is a Parquet file (needs the package pyarrow) or a CSV file with the columns

    time    UTC, for example 2026-12-28T23:02:46.70681344Z
    value   temperature in deg C
    field   sensor1.temperature (inside the bench) or sensor2.temperature (outside);
            the column may also be called "sensor"

Needs numpy and pandas. See README.md.
"""
import argparse
import gzip
import io
import pathlib

import numpy as np
import pandas as pd

TABLE = pathlib.Path(__file__).resolve().parent / 'bench_temperatures.csv.gz'
STEP = 300   # s
SENSORS = {'sensor1.temperature': 'inside', 'sensor2.temperature': 'outside'}
HEADER = """# Temperatures of the optical bench of the LVM science telescope: medians of 5 minutes. See README.md
# time: middle of the 5 minutes, seconds since 1970-01-01 (UTC); no line where the record has a gap
# inside: sensor 1, inside the bench (BENTEMPI), deg C; outside: sensor 2, outside the bench (BENTEMPO), deg C
"""


def read_record(filename):
    """The record in medians of 5 minutes, with the columns time, inside, outside."""
    data = pd.read_parquet(filename) if str(filename).endswith('.parquet') else pd.read_csv(filename)
    data = data.rename(columns={'sensor': 'field'})
    columns = {}
    for field, name in SENSORS.items():
        one = data.loc[data.field == field]
        # to the second is enough: 2026-12-28T23:02:46
        seconds = pd.to_datetime(one.time.str.slice(0, 19), format='%Y-%m-%dT%H:%M:%S').to_numpy()
        seconds = seconds.astype('datetime64[s]').astype('int64')
        columns[name] = pd.Series(one.value.to_numpy()).groupby(seconds // STEP).median()
    table = pd.DataFrame(columns).dropna()
    table.insert(0, 'time', table.index.to_numpy() * STEP + STEP // 2)
    return table.round(2).reset_index(drop=True)


def write_table(table):
    text = io.StringIO()
    text.write(HEADER)
    table.to_csv(text, index=False)
    # no name and time in the file: the same table gives the same file
    with open(TABLE, 'wb') as f, gzip.GzipFile(filename='', mode='wb', fileobj=f, mtime=0) as g:
        g.write(text.getvalue().encode())


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('record')
    parser.add_argument('--new', action='store_true', help='make the table from this record only')
    args = parser.parse_args()

    def day(seconds):
        return pd.to_datetime(seconds, unit='s').strftime('%Y-%m-%d %H:%M')

    table = read_record(args.record)
    print(f'record: {len(table)} values of 5 minutes, {day(table.time.min())} to {day(table.time.max())}')
    if not args.new:
        old = pd.read_csv(TABLE, comment='#')
        both = old.merge(table, on='time', suffixes=('', '_new'))
        # the first and last 5 minutes of a record can be incomplete
        both = both[(both.time > both.time.min()) & (both.time < both.time.max())]
        if both.empty:
            print('WARNING: the record does not overlap with the table, so they cannot be compared')
        for name in SENSORS.values():
            if len(both):
                diff = (both[name + '_new'] - both[name]).abs()
                print(f'{name}: {len(both)} values in both, largest difference {diff.max():.2f} C')
                if diff.max() > 0.5:
                    raise SystemExit('the record does not agree with the table: nothing written')
        # the last value of the table may be from incomplete 5 minutes: taken from the record if it has it
        last = old.time.max()
        keep = old[old.time < last] if (table.time == last).any() else old
        table = pd.concat([keep, table[table.time > keep.time.max()]], ignore_index=True)
        print(f'{len(table) - len(old)} values added')
    write_table(table)

    steps = np.diff(table.time)
    print(f'{TABLE.name}: {len(table)} values, {day(table.time.min())} to {day(table.time.max())}')
    print('gaps longer than a day:')
    for i in np.flatnonzero(steps > 86400):
        print(f'  {day(table.time[i])} to {day(table.time[i+1])}')


if __name__ == '__main__':
    main()
