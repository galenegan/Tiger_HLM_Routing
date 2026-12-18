"""Boundary-condition inflow for the one-link boundary test (test_config_boundary.yaml).

LinkID and the time coordinate are copied from runoff/test_runoff.nc. Writes
q_bc(LinkID, valid_time) in m^3/s: 0 before record --step-record and --inflow from that
record on. Record k covers hour k of the run, so the routed discharge should exceed the run
without boundary inflow by --inflow from about hour --step-record on, and equal it before.
"""
import argparse
from pathlib import Path

import numpy as np
import xarray as xr

HERE = Path(__file__).resolve().parent

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--step-record", type=int, default=40,
                    help="first record with inflow; the test runoff is constant from record 38")
parser.add_argument("--inflow", type=float, default=1.0, help="boundary inflow, m^3/s")
parser.add_argument("--out", type=Path, default=HERE / "boundary" / "test_boundary.nc")
args = parser.parse_args()

with xr.open_dataset(HERE / "runoff" / "test_runoff.nc", decode_times=False) as runoff:
    # The reader takes the IDs with nc_get_var_int
    link_id = runoff["LinkID"].values.astype(np.int32)
    time = runoff["valid_time"].load()

q_bc = np.zeros((link_id.size, time.size), dtype=np.float32)
q_bc[:, args.step_record:] = args.inflow

ds_out = xr.Dataset(
    data_vars={
        "q_bc": (["LinkID", "valid_time"], q_bc,
                 {"units": "m^3/s", "long_name": "boundary-condition inflow"}),
    },
    coords={
        "LinkID": link_id,
        "valid_time": time,
    },
)
args.out.parent.mkdir(parents=True, exist_ok=True)
ds_out.to_netcdf(args.out)
print(f"Wrote {args.out}: {link_id.size} link(s), {time.size} records, "
      f"{args.inflow} m^3/s from record {args.step_record}")
