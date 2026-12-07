"""Checks routed concentration from a tracer run against the source concentration.

In a tracer run every hillslope delivers water at one sediment concentration and the bed
pathway is off, so once the initial (clean) channel water has flushed, the concentration at
every link should equal the source value. Reads the variable `conc` from the model's sediment
files (one per chunk, joined in filename order), drops a spin-up window, and reports statistics
for all link-hours and for the network outlet(s). Exits with status 1 if a pass condition fails.

Example (sediment_2* matches the chunk files, whose names start with the year):
  python tools/check_tracer.py "data/test_network/outputs/sediment_2*.nc" \
      --params data/params.csv --spinup-hours 240
"""
import argparse
import glob
import sys

import numpy as np
import pandas as pd
import xarray as xr

parser = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("pattern", help="glob for the model's sediment files, one per chunk")
parser.add_argument("--source-conc", type=float, default=1.0, help="tracer concentration, kg/m^3")
parser.add_argument("--spinup-hours", type=float, default=240.0,
                    help="hours dropped from the start of the run")
parser.add_argument("--params", help="routing table (params.csv); used to find the outlet(s)")
parser.add_argument("--tol", type=float, default=0.05,
                    help="relative band around the source value counted as a match")
parser.add_argument("--min-frac", type=float, default=0.98,
                    help="pass: fraction of link-hours within --tol at least this")
parser.add_argument("--lo", type=float, default=0.75, help="pass: every value at least lo * source")
parser.add_argument("--hi", type=float, default=1.5, help="pass: every value at most hi * source")
args = parser.parse_args()

files = sorted(glob.glob(args.pattern))
if not files:
    sys.exit(f"No files match {args.pattern}")

# time is in minutes since each file's own start, so records are joined by position
parts, link_ids, step_min = [], None, None
for f in files:
    with xr.open_dataset(f, decode_times=False) as ds:
        parts.append(ds["conc"].values)  # (time, LinkID)
        ids = ds["LinkID"].values
        if link_ids is None:
            link_ids = ids
        elif not np.array_equal(ids, link_ids):
            sys.exit(f"{f} lists different links from {files[0]}")
        if step_min is None and ds["time"].size > 1:
            step_min = float(ds["time"].values[1] - ds["time"].values[0])
conc = np.concatenate(parts, axis=0)
n_drop = int(round(args.spinup_hours * 60.0 / step_min))
if n_drop >= conc.shape[0]:
    sys.exit(f"Spin-up of {args.spinup_hours} h removes all {conc.shape[0]} records")
conc = conc[n_drop:]
rel = conc / args.source_conc


def summary(values):
    within = np.abs(values - 1.0) <= args.tol
    return (f"max {values.max():.4f}, min {values.min():.4f}, "
            f"1st/99th percentile {np.percentile(values, 1):.4f}/{np.percentile(values, 99):.4f}, "
            f"within {100 * args.tol:g}%: {100 * within.mean():.2f}% of link-hours")


print(f"{len(files)} file(s), {link_ids.size} links, {conc.shape[0]} records after dropping "
      f"{n_drop} ({args.spinup_hours:g} h) of spin-up; values relative to "
      f"{args.source_conc} kg/m^3")
print("All links: " + summary(rel))

if args.params:
    table = pd.read_csv(args.params)
    parents = set()
    for cell in table["parents"].dropna().astype(str):
        parents.update(int(p) for p in cell.split(";") if p)
    outlets = table.loc[~table["index"].isin(parents), "node"].to_numpy()
    for outlet in outlets:
        col = np.flatnonzero(link_ids == outlet)
        if col.size:
            print(f"Outlet {outlet}: " + summary(rel[:, col[0]]))

frac = (np.abs(rel - 1.0) <= args.tol).mean()
checks = [
    (frac >= args.min_frac,
     f"fraction within {100 * args.tol:g}% = {frac:.4f} >= {args.min_frac}"),
    (rel.min() >= args.lo, f"min {rel.min():.4f} >= {args.lo}"),
    (rel.max() <= args.hi, f"max {rel.max():.4f} <= {args.hi}"),
]
for ok, text in checks:
    print(("PASS  " if ok else "FAIL  ") + text)
sys.exit(0 if all(ok for ok, _ in checks) else 1)
