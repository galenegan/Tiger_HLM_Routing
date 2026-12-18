"""Checks that boundary-condition inflow enters the routed discharge in the hour it is given.

Compares the discharge series of a run with a step boundary inflow (zero before hour
--step-hour, --inflow from then on) against the same run without boundary inflow. Passes when
the difference is at most --zero-tol before the step, and within --rel-tol of --inflow from
--lag-hours after the step to the end of the run. Exits with status 1 if a check fails.

The step should fall where runoff is steady: velocity in the routing ODE grows with discharge,
so while runoff changes, the added inflow also changes the response to it, and the difference
departs from the inflow (by 1.2 percent on the one-link test for a step at hour 12, where
runoff starts at hour 13).

Example (one-link test; generate the boundary file once with
data/test_one_link/generate_test_boundary.py):
  bin/routing data/test_config.yaml
  bin/routing data/test_one_link/test_config_boundary.yaml
  python tools/check_boundary_inflow.py \
      data/test_one_link/outputs/mytimeseries_2026-01-01_00_00_00.nc \
      data/test_one_link/outputs/boundary_mytimeseries_2026-01-01_00_00_00.nc
"""
import argparse
import sys

import numpy as np
import xarray as xr

parser = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("base", help="discharge series file of the run without boundary inflow")
parser.add_argument("bc", help="discharge series file of the run with boundary inflow")
parser.add_argument("--step-hour", type=float, default=40.0, help="hour the inflow starts")
parser.add_argument("--inflow", type=float, default=1.0, help="boundary inflow, m^3/s")
parser.add_argument("--lag-hours", type=float, default=1.0,
                    help="hours after the step before the difference must match --inflow")
parser.add_argument("--zero-tol", type=float, default=1e-6,
                    help="largest difference allowed before the step, m^3/s")
parser.add_argument("--rel-tol", type=float, default=1e-3,
                    help="relative band around --inflow allowed after the lag")
args = parser.parse_args()

with xr.open_dataset(args.base, decode_times=False) as ds:
    q_base = ds["outputs"].values.astype(np.float64)
    t_base = ds["time"].values / 60.0  # minutes to hours
with xr.open_dataset(args.bc, decode_times=False) as ds:
    q_bc = ds["outputs"].values.astype(np.float64)
    t_bc = ds["time"].values / 60.0
if not np.array_equal(t_base, t_bc) or q_base.shape != q_bc.shape:
    sys.exit("The two files have different time axes or links")

diff = q_bc - q_base  # (time, LinkID)
before = t_base < args.step_hour
after = t_base >= args.step_hour + args.lag_hours
if not before.any() or not after.any():
    sys.exit("No samples before the step or after the lag")

for h in [args.step_hour - 0.25, args.step_hour, args.step_hour + 0.25,
          args.step_hour + args.lag_hours, t_base[-1]]:
    i = np.flatnonzero(np.isclose(t_base, h))
    if i.size:
        print(f"hour {h:6.2f}: difference {diff[i[0]].max():+.6f} m^3/s")

err_before = np.abs(diff[before]).max()
err_after = np.abs(diff[after] / args.inflow - 1.0).max()
checks = [
    (err_before <= args.zero_tol,
     f"before hour {args.step_hour:g}: max |difference| {err_before:.3g} <= {args.zero_tol:g} m^3/s"),
    (err_after <= args.rel_tol,
     f"from hour {args.step_hour + args.lag_hours:g}: max |difference / inflow - 1| "
     f"{err_after:.3g} <= {args.rel_tol:g}"),
]
for ok, text in checks:
    print(("PASS  " if ok else "FAIL  ") + text)
sys.exit(0 if all(ok for ok, _ in checks) else 1)
