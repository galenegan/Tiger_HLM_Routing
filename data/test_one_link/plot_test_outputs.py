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


def load(path):
    """Return (hours since first time, values) for the single link in a (LinkID, time) file."""
    da = xr.open_dataarray(path)
    time_dim = [d for d in da.dims if d != "LinkID"][0]
    hours = (da[time_dim] - da[time_dim][0]) / np.timedelta64(1, "h")
    return hours.values, da.isel(LinkID=0).values


def stacked_plot(series, filename):
    """series: list of (path, y label, drawstyle)."""
    fig, axes = plt.subplots(len(series), 1, figsize=(8, 3 * len(series)), sharex=True)
    for ax, (path, ylabel, drawstyle) in zip(np.atleast_1d(axes), series):
        t, y = load(path)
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
        (HERE / "runoff" / "test_runoff.nc", "Runoff (mm/h)", "steps-post"),
        (OUT / f"mytimeseries_{TIME_TAG}.nc", r"Q (m$^3$/s)", "default"),
    ],
    "runoff_discharge.png",
)

#%% Hydraulics (output grid)
stacked_plot(
    [
        (OUT / f"hydraulics_depth_{TIME_TAG}.nc", "Depth (m)", "default"),
        (OUT / f"hydraulics_velocity_{TIME_TAG}.nc", "Velocity (m/s)", "default"),
        (OUT / f"hydraulics_ustar_{TIME_TAG}.nc", r"$u_*$ (m/s)", "default"),
        (OUT / f"hydraulics_shields_{TIME_TAG}.nc", "Shields number", "default"),
        (OUT / f"hydraulics_froude_{TIME_TAG}.nc", "Froude number", "default"),
    ],
    "hydraulics.png",
)

#%% Sediment (supply grid)
stacked_plot(
    [
        (OUT / f"sediment_total_flux_{TIME_TAG}.nc", "Total flux (kg/s)", "default"),
        (OUT / f"sediment_hillslope_flux_{TIME_TAG}.nc", "Hillslope flux (kg/s)", "default"),
        (OUT / f"sediment_conc_{TIME_TAG}.nc", r"Conc. (kg/m$^3$)", "default"),
        (OUT / f"sediment_rouse_{TIME_TAG}.nc", "Rouse number", "default"),
    ],
    "sediment.png",
)
