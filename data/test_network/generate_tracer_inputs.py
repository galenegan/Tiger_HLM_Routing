"""Tracer inputs for the 786-link network (data/params.csv, runoff in data/runoff/).

Writes, next to this script:
  sediment_params.csv   one row per link. Drainage area is from
                        data/hydrography/params_table.csv; slope, Manning n, width and D50 are
                        placeholders, valid but not calibrated. The tracer test runs with
                        bed_source 0, so they do not enter the result.
  sed_supply/           one file per runoff file: sed_yield = conc * runoff, in kg m-2 hr-1, so
                        every hillslope delivers water carrying the same concentration. Routed
                        concentration at every link should then equal conc once the initial
                        channel water has flushed.
  outputs/              empty folder for the model outputs.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

HERE = Path(__file__).resolve().parent
DATA = HERE.parent
MM_TO_M = 1e-3

parser = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--conc", type=float, default=1.0,
                    help="sediment concentration of hillslope runoff, kg/m^3")
args = parser.parse_args()

# ---- sediment parameters ----
links = pd.read_csv(DATA / "params.csv")
table = pd.read_csv(DATA / "hydrography" / "params_table.csv").set_index("stream")
missing = ~links["node"].isin(table.index)
if missing.any():
    raise SystemExit(f"{missing.sum()} links of params.csv are absent from params_table.csv, "
                     f"first {links.loc[missing, 'node'].iloc[0]}")
sed_params = pd.DataFrame({
    "stream_id": links["node"],
    "channel_slope": 0.005,
    "channel_manning_n": 0.035,
    "width_a": 2.70,
    "width_b": 0.352,
    "drain_area_km2": table.loc[links["node"], "drainage_area_km2"].to_numpy(),
    "d50_mm": 0.5,
})
sed_params.to_csv(HERE / "sediment_params.csv", index=False)
print(f"Wrote sediment_params.csv: {len(sed_params)} links")

# ---- supply, one file per runoff file ----
supply_dir = HERE / "sed_supply"
supply_dir.mkdir(exist_ok=True)
for runoff_path in sorted((DATA / "runoff").glob("*.nc")):
    # decode_times=False keeps the raw time values and their units/calendar attributes
    with xr.open_dataset(runoff_path, decode_times=False) as runoff:
        link_id = runoff["LinkID"].values
        time = runoff["valid_time"].load()
        ro = runoff["ro"].values  # mm/h, (LinkID, valid_time)
    if not np.isfinite(ro).all() or (ro < 0).any():
        raise SystemExit(f"{runoff_path} has non-finite or negative runoff")

    # kg/m^3 * mm/h * (m/mm) = kg m-2 hr-1
    sed_yield = (args.conc * ro * MM_TO_M).astype(np.float32)
    ds_out = xr.Dataset(
        data_vars={
            "sed_yield": (["LinkID", "valid_time"], sed_yield,
                          {"units": "kg m-2 hr-1", "long_name": "hillslope sediment yield"}),
        },
        coords={"LinkID": link_id, "valid_time": time},
    )
    out = supply_dir / f"tracer_{runoff_path.name}"
    ds_out.to_netcdf(out)
    print(f"Wrote {out.relative_to(HERE)}: {link_id.size} links, {time.size} steps, "
          f"concentration {args.conc} kg/m^3")

(HERE / "outputs").mkdir(exist_ok=True)
