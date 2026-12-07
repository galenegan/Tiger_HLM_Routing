from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import xarray as xr

params = {
    "axes.labelsize": 20,
    "font.size": 20,
    "legend.fontsize": 16,
    "xtick.labelsize": 20,
    "ytick.labelsize": 20,
    "font.family": "sans-serif",
    "axes.grid": False,
}
plt.rcParams.update(params)

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
PLOTS = HERE / "plots"
PLOTS.mkdir(exist_ok=True)
TIME_TAG = "2026-01-01_00_00_00"


def load(path, var=None):
    """Return (hours since first time, values) for the single link in a (LinkID, time) file.

    var names the variable in a file that holds several; None reads a file's only variable."""
    if var is None:
        da = xr.open_dataarray(path)
    else:
        da = xr.open_dataset(path)[var]
    time_dim = [d for d in da.dims if d != "LinkID"][0]
    hours = (da[time_dim] - da[time_dim][0]) / np.timedelta64(1, "h")
    return hours.values, da.isel(LinkID=0).values


def stacked_plot(series, filename):
    """series: list of (path, variable or None, y label, drawstyle)."""
    fig, axes = plt.subplots(len(series), 1, figsize=(8, 3 * len(series)), sharex=True)
    for ax, (path, var, ylabel, drawstyle) in zip(np.atleast_1d(axes), series):
        t, y = load(path, var)
        ax.plot(t, y, linewidth=2, drawstyle=drawstyle)
        ax.set_ylabel(ylabel)
    axes[-1].set_xlabel("Hours since start")
    fig.tight_layout(pad=0.5)
    plt.savefig(PLOTS / filename, dpi=300)
    plt.show()


#%% Runoff input and discharge
# Runoff is held constant over each input step, so it is drawn as steps
stacked_plot(
    [
        (HERE / "runoff" / "test_runoff.nc", None, "Runoff (mm/h)", "steps-post"),
        (OUT / f"mytimeseries_{TIME_TAG}.nc", None, r"Q (m$^3$/s)", "default"),
    ],
    "runoff_discharge.png",
)

#%% Hydraulics (output grid)
HYDRAULICS = OUT / f"hydraulics_{TIME_TAG}.nc"
stacked_plot(
    [
        (HYDRAULICS, "depth", "Depth (m)", "default"),
        (HYDRAULICS, "velocity", "Velocity (m/s)", "default"),
        (HYDRAULICS, "ustar", r"$u_*$ (m/s)", "default"),
        (HYDRAULICS, "shields", "Shields number", "default"),
        (HYDRAULICS, "froude", "Froude number", "default"),
    ],
    "hydraulics.png",
)

#%% Sediment (supply grid)
SEDIMENT = OUT / f"sediment_{TIME_TAG}.nc"
stacked_plot(
    [
        (SEDIMENT, "total_flux", "Total flux (kg/s)", "default"),
        (SEDIMENT, "hillslope_flux", "Hillslope flux (kg/s)", "default"),
        (SEDIMENT, "conc", r"Conc. (kg/m$^3$)", "default"),
        (SEDIMENT, "rouse", "Rouse number", "default"),
    ],
    "sediment.png",
)
