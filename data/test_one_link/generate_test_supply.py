"""Synthetic hillslope sediment supply for the one-link test domain.

LinkID and the time coordinate (values and encoding) are copied from runoff/test_runoff.nc,
so supply and runoff share one time axis. Writes sed_yield(LinkID, valid_time) in
kg m-2 hr-1, proportional to runoff: the hillslope delivers runoff water carrying a fixed
sediment concentration, so there is no supply when there is no runoff. The optional flags
produce corrupted files for the reader's validation checks.
"""
import argparse
from pathlib import Path

import numpy as np
import xarray as xr

HERE = Path(__file__).resolve().parent
MM_TO_M = 1e-3

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--conc", type=float, default=1.0,
                    help="sediment concentration of hillslope runoff, kg/m^3")
parser.add_argument("--link-offset", type=int, default=0,
                    help="added to every LinkID; nonzero gives a link the routing network lacks")
parser.add_argument("--n-steps", type=int, default=None,
                    help="keep only the first n time steps")
parser.add_argument("--out", type=Path, default=HERE / "sed_supply" / "test_supply.nc")
args = parser.parse_args()

# decode_times=False keeps the raw time values and their units/calendar attributes
with xr.open_dataset(HERE / "runoff" / "test_runoff.nc", decode_times=False) as runoff:
    link_id = runoff["LinkID"].values + args.link_offset
    time = runoff["valid_time"].load()
    ro = runoff["ro"].values  # mm/h, (LinkID, valid_time)

if args.n_steps is not None:
    time = time.isel(valid_time=slice(0, args.n_steps))
    ro = ro[:, :args.n_steps]

# kg/m^3 * mm/h * (m/mm) = kg m-2 hr-1
sed_yield = (args.conc * ro * MM_TO_M).astype(np.float32)

ds_out = xr.Dataset(
    data_vars={
        "sed_yield": (["LinkID", "valid_time"], sed_yield,
                      {"units": "kg m-2 hr-1", "long_name": "hillslope sediment yield"}),
    },
    coords={
        "LinkID": link_id,
        "valid_time": time,
    },
)
args.out.parent.mkdir(parents=True, exist_ok=True)
ds_out.to_netcdf(args.out)
print(f"Wrote {args.out}: {link_id.size} link(s), {time.size} steps, "
      f"runoff concentration {args.conc} kg/m^3, peak yield {sed_yield.max():.3g} kg m-2 hr-1")
