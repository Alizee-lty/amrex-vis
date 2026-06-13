from __future__ import annotations

import glob
import os
import re
import sys
from pathlib import Path

import imageio.v2 as imageio
import matplotlib.pyplot as plt
import numpy as np
import yt

yt.set_log_level("error")

plt.rcParams.update({
    "font.family": "Times New Roman",
    "font.size": 10.5,
    "axes.labelsize": 10.5,
    "axes.titlesize": 12,
    "xtick.labelsize": 10.5,
    "ytick.labelsize": 10.5,
    "mathtext.fontset": "stix",
})

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
sys.path.insert(0, str(SRC))

from io_euler import load_euler_from_h5


def find_common_times(time_arrays, tol=1e-8):
    """Return the subset of times that appear in every array within ``tol``.

    Use this when you need a common time base across Lagrange and one or more
    Euler cases before plotting or comparing profiles.
    """
    ref = np.asarray(time_arrays[0], dtype=float)
    common = []
    for t in ref:
        if all(np.any(np.abs(np.asarray(arr, dtype=float) - t) < tol) for arr in time_arrays[1:]):
            common.append(float(t))
    return np.array(common, dtype=float)


def find_nearest_index(arr, value):
    """Return the index of the entry in ``arr`` closest to ``value``.

    Use this to align an Euler frame to a target Lagrange time when exact
    matches are not guaranteed.
    """
    arr = np.asarray(arr, dtype=float)
    return int(np.argmin(np.abs(arr - value)))


def sorted_profile(x, y):
    """Sort a 1D profile by ``x`` and return the reordered ``(x, y)`` pair.

    Use this before plotting or interpolating any profile data that may not be
    stored in monotone x-order.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    order = np.argsort(x)
    return x[order], y[order]


def parse_plotfile_time(plotdir: Path):
    """Extract the floating-point time stamp from a ``Prim_plt*`` directory name.

    This is a lightweight pre-filter so we can skip plotfiles that are clearly
    beyond the requested ``t_max`` before opening them with yt.
    """
    match = re.fullmatch(r"Prim_plt([0-9]+(?:\.[0-9]+)?)", plotdir.name)
    if not match:
        return None
    return float(match.group(1))


def load_lagrange_profiles(lag_path):
    """Load all ``rr*.plt`` Lagrange profiles from ``lag_path``.

    Returns ``(lag_times, lag_profiles)`` where each profile contains ``x``,
    ``rho``, ``p``, and ``u`` arrays. Use this as the reference solution for
    time-aligned comparisons against the Euler cases.
    """
    lag_profiles = []
    for fname in sorted(glob.glob(os.path.join(lag_path, "rr*.plt"))):
        with open(fname, "r", encoding="utf-8", errors="ignore") as f:
            header = f.readline().strip()
        match = re.search(r"=\s*([0-9.Ee+-]+)", header)
        if not match:
            continue
        t = round(float(match.group(1)), 10)
        data = np.loadtxt(fname, skiprows=1)
        if data.ndim == 1:
            data = data.reshape(1, -1)
        lag_profiles.append({
            "t": t,
            "x": data[:, 0],
            "rho": data[:, 1],
            "p": data[:, 2],
            "u": data[:, 3],
        })
    if not lag_profiles:
        raise FileNotFoundError(f"No rr*.plt found under {lag_path}")
    lag_times = np.array([item["t"] for item in lag_profiles], dtype=float)
    return lag_times, lag_profiles


def load_plotfile_case(case_dir, var_name, t_max=None, tol=1e-12):
    """Load one Euler plotfile case by reading each ``Prim_plt*`` frame.

    Parameters
    ----------
    case_dir:
        Directory that contains AMReX plotfile subdirectories.
    var_name:
        One of ``"rho"``, ``"p"``, or ``"u"``.
    t_max:
        Optional upper time bound. Frames after this time are skipped.
    tol:
        Time tolerance used when filtering by ``t_max``.

    Returns
    -------
    times, xs, values:
        NumPy time array plus per-frame x-coordinates and field values.
    """
    times = []
    xs = []
    values = []
    for plotdir in sorted(Path(case_dir).glob("Prim_plt*")):
        if not plotdir.is_dir():
            continue
        plot_time = parse_plotfile_time(plotdir)
        if t_max is not None and plot_time is not None and plot_time > t_max + tol:
            continue
        try:
            ds = yt.load(str(plotdir))
            ds_time = float(ds.current_time.to("s").d)
            if t_max is not None and ds_time > t_max + tol:
                continue
            ray = ds.ortho_ray(0, (ds.domain_center[1], ds.domain_center[2]))
            x = ray[("index", "x")].v
            order = np.argsort(x)
            field_values = ray[("boxlib", var_name)].v[order]
            times.append(ds_time)
            xs.append(x[order])
            values.append(field_values)
        except Exception as exc:
            print(f"Warning: skipped unreadable frame for {var_name}: {plotdir} ({exc})")
            continue
    if not times:
        raise RuntimeError(f"No readable plotfiles found under {case_dir} for {var_name}.")
    return np.array(times, dtype=float), xs, values


def load_case(case_cfg, var_name, t_max=None):
    """Load one comparison case defined in ``case_cfg``.

    Use ``kind='h5'`` for pre-exported Euler HDF5 data, or ``kind='plotfile'``
    for direct ``Prim_plt*`` directory reading. The return value is the common
    case dictionary used by all plotting helpers.
    """
    if case_cfg["kind"] == "h5":
        times, xs, values = load_euler_from_h5(case_cfg["path"], var_name=var_name)
        if t_max is not None:
            keep = np.asarray(times, dtype=float) <= t_max + 1e-12
            times = np.asarray(times, dtype=float)[keep]
            xs = [x for x, flag in zip(xs, keep) if flag]
            values = [v for v, flag in zip(values, keep) if flag]
    else:
        times, xs, values = load_plotfile_case(case_cfg["path"], var_name=var_name, t_max=t_max)
    return {
        "label": case_cfg["label"],
        "style": case_cfg["style"],
        "times": np.asarray(times, dtype=float),
        "x": xs,
        "values": values,
    }


def lag_profile_at_time(lag_times, lag_profiles, t, tol):
    """Return the Lagrange frame closest to time ``t`` if it is within ``tol``.

    This is the time-alignment helper used by the summary plot, zoom plots, and
    error-time-series plots.
    """
    idx = find_nearest_index(lag_times, t)
    if abs(lag_times[idx] - t) > tol:
        return None
    return lag_profiles[idx]


def compute_limits(common_times, all_cases_by_var, lag_times, lag_profiles, tol):
    """Compute global x/y limits for each variable across all common times.

    Use this once before plotting so all frames and summary figures share the
    same axis ranges.
    """
    limits = {}
    for var_name, cases in all_cases_by_var.items():
        x_min, x_max = np.inf, -np.inf
        y_min, y_max = np.inf, -np.inf
        for t in common_times:
            lag = lag_profile_at_time(lag_times, lag_profiles, t, tol)
            if lag is None:
                continue
            x_l, y_l = sorted_profile(lag["x"], lag[var_name])
            x_min = min(x_min, np.nanmin(x_l))
            x_max = max(x_max, np.nanmax(x_l))
            y_min = min(y_min, np.nanmin(y_l))
            y_max = max(y_max, np.nanmax(y_l))
            for case in cases:
                idx = find_nearest_index(case["times"], t)
                x_e, y_e = sorted_profile(case["x"][idx], case["values"][idx])
                x_min = min(x_min, np.nanmin(x_e))
                x_max = max(x_max, np.nanmax(x_e))
                y_min = min(y_min, np.nanmin(y_e))
                y_max = max(y_max, np.nanmax(y_e))
        limits[var_name] = ((x_min, x_max), (y_min, y_max))
    return limits


def plot_summary(common_time, all_cases_by_var, lag_times, lag_profiles, limits, out_path, tol):
    """Plot the full-domain H/G/J/Lagrange comparison at one common time.

    This is the top-level summary figure: one row with ``rho``, ``p``, and
    ``u`` at the selected time.
    """
    fig, axes = plt.subplots(1, 3, figsize=(16, 4.6), constrained_layout=True)
    for ax, var_name in zip(axes, ("rho", "p", "u")):
        cases = all_cases_by_var[var_name]
        for case in cases:
            idx = find_nearest_index(case["times"], common_time)
            x_e, y_e = sorted_profile(case["x"][idx], case["values"][idx])
            ax.plot(x_e, y_e, label=case["label"], **case["style"])
        lag = lag_profile_at_time(lag_times, lag_profiles, common_time, tol)
        x_l, y_l = sorted_profile(lag["x"], lag[var_name])
        ax.plot(x_l, y_l, color="black", linestyle="-.", linewidth=1.6, label="Lagrangian")
        (x_min, x_max), (y_min, y_max) = limits[var_name]
        ax.set_xlim(x_min * 0.99, x_max * 1.01)
        ax.set_ylim(y_min * 0.95, y_max * 1.05)
        ax.set_xlabel("x")
        ax.set_ylabel(var_name)
        ax.set_title(f"{var_name} at t = {common_time:.2f}")
        ax.grid(True)

    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=4, frameon=False, bbox_to_anchor=(0.5, -0.02))
    fig.savefig(out_path, dpi=180, bbox_inches="tight")
    plt.close(fig)


def plot_gif_frames(var_name, common_times, all_cases_by_var, lag_times, lag_profiles, limits, out_dir, tol):
    """Generate per-time comparison frames for one variable.

    The returned list of PNG paths is usually fed into ``imageio.mimsave`` to
    build the animated GIF for ``rho``, ``p``, or ``u``.
    """
    cases = all_cases_by_var[var_name]
    frames = []
    (x_min, x_max), (y_min, y_max) = limits[var_name]
    for idx, t in enumerate(common_times):
        lag = lag_profile_at_time(lag_times, lag_profiles, t, tol)
        if lag is None:
            continue
        fig, ax = plt.subplots(figsize=(6.4, 4.4))
        for case in cases:
            i_case = find_nearest_index(case["times"], t)
            x_e, y_e = sorted_profile(case["x"][i_case], case["values"][i_case])
            ax.plot(x_e, y_e, label=case["label"], **case["style"])
        x_l, y_l = sorted_profile(lag["x"], lag[var_name])
        ax.plot(x_l, y_l, color="black", linestyle="-.", linewidth=1.6, label="Lagrangian")
        ax.set_xlim(x_min * 0.99, x_max * 1.01)
        ax.set_ylim(y_min * 0.95, y_max * 1.05)
        ax.set_xlabel("x")
        ax.set_ylabel(var_name)
        ax.set_title(f"{var_name} comparison at t = {t:.2f}")
        ax.grid(True)
        ax.legend(loc="best", fontsize=8)
        frame_path = os.path.join(out_dir, f"{var_name}_{idx:04d}.png")
        fig.savefig(frame_path, dpi=150, bbox_inches="tight")
        plt.close(fig)
        frames.append(frame_path)
    return frames


def relative_error(reference, target, floor):
    """Compute a pointwise relative error with a small denominator floor.

    Use this in local-window diagnostics so the error does not blow up where the
    reference field is near zero.
    """
    reference = np.asarray(reference, dtype=float)
    target = np.asarray(target, dtype=float)
    return np.abs(target - reference) / np.maximum(np.abs(reference), floor)


def plot_zoom_windows(
    common_time,
    all_cases_by_var,
    lag_times,
    lag_profiles,
    windows,
    out_dir,
    tol,
    rel_floors=None,
):
    """Plot local-window profiles and relative-error snapshots at one time.

    Use this for focused inspection of a spatial region, for example the left
    side of the domain where the cases start to diverge.
    """
    if rel_floors is None:
        rel_floors = {"rho": 1e-12, "p": 1e-12, "u": 1e-6}

    lag = lag_profile_at_time(lag_times, lag_profiles, common_time, tol)
    if lag is None:
        raise RuntimeError(f"No Lagrangian frame found near t={common_time}.")

    x_lag = np.asarray(lag["x"], dtype=float)

    for window_name, (x_lo, x_hi) in windows.items():
        mask = (x_lag >= x_lo) & (x_lag <= x_hi)
        if not np.any(mask):
            continue

        fig, axes = plt.subplots(2, 3, figsize=(15.5, 6.8), constrained_layout=True)
        for col, var_name in enumerate(("rho", "p", "u")):
            ax_profile = axes[0, col]
            ax_error = axes[1, col]

            for case in all_cases_by_var[var_name]:
                idx = find_nearest_index(case["times"], common_time)
                x_case, y_case = sorted_profile(case["x"][idx], case["values"][idx])
                y_interp = np.interp(x_lag, x_case, y_case)

                ax_profile.plot(
                    x_lag[mask],
                    y_interp[mask],
                    label=case["label"],
                    **case["style"],
                )
                ax_error.plot(
                    x_lag[mask],
                    relative_error(lag[var_name][mask], y_interp[mask], rel_floors[var_name]),
                    label=case["label"],
                    **case["style"],
                )

            ax_profile.plot(
                x_lag[mask],
                lag[var_name][mask],
                color="black",
                linestyle="-.",
                linewidth=1.6,
                label="Lagrangian",
            )
            ax_profile.set_title(f"{var_name} profile, {window_name}, t = {common_time:.2f}")
            ax_profile.set_xlabel("x")
            ax_profile.set_ylabel(var_name)
            ax_profile.grid(True)
            ax_profile.ticklabel_format(axis="x", style="sci", scilimits=(0, 0))

            ax_error.set_title(f"{var_name} relative error, {window_name}")
            ax_error.set_xlabel("x")
            ax_error.set_ylabel("rel err")
            ax_error.grid(True)
            ax_error.ticklabel_format(axis="x", style="sci", scilimits=(0, 0))

        handles, labels = axes[0, 0].get_legend_handles_labels()
        fig.legend(handles, labels, loc="lower center", ncol=4, frameon=False, bbox_to_anchor=(0.5, -0.01))
        fig.savefig(
            os.path.join(out_dir, f"zoom_{window_name}_t{common_time:.2f}.png"),
            dpi=180,
            bbox_inches="tight",
        )
        plt.close(fig)


def plot_window_error_timeseries(
    common_times,
    all_cases_by_var,
    lag_times,
    lag_profiles,
    windows,
    out_dir,
    tol,
    rel_floors=None,
):
    """Plot the mean relative error versus time for each local window.

    This is the companion diagnostic to ``plot_zoom_windows``: instead of a
    single-time snapshot, it shows when a local region starts to separate.
    """
    if rel_floors is None:
        rel_floors = {"rho": 1e-12, "p": 1e-12, "u": 1e-6}

    for window_name, (x_lo, x_hi) in windows.items():
        fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.4), constrained_layout=True)

        for col, var_name in enumerate(("rho", "p", "u")):
            ax = axes[col]
            lagged = []

            for case in all_cases_by_var[var_name]:
                mean_rel_series = []
                time_series = []

                for t in common_times:
                    lag = lag_profile_at_time(lag_times, lag_profiles, t, tol)
                    if lag is None:
                        continue

                    x_lag = np.asarray(lag["x"], dtype=float)
                    mask = (x_lag >= x_lo) & (x_lag <= x_hi)
                    if not np.any(mask):
                        continue

                    idx = find_nearest_index(case["times"], t)
                    x_case, y_case = sorted_profile(case["x"][idx], case["values"][idx])
                    y_interp = np.interp(x_lag, x_case, y_case)
                    rel = relative_error(lag[var_name][mask], y_interp[mask], rel_floors[var_name])

                    time_series.append(float(t))
                    mean_rel_series.append(float(np.mean(rel)))

                ax.plot(
                    time_series,
                    mean_rel_series,
                    label=case["label"],
                    **case["style"],
                )

            ax.set_title(f"{var_name} mean relative error, {window_name}")
            ax.set_xlabel("t")
            ax.set_ylabel("mean rel err")
            ax.grid(True)

        handles, labels = axes[0].get_legend_handles_labels()
        fig.legend(handles, labels, loc="lower center", ncol=4, frameon=False, bbox_to_anchor=(0.5, -0.02))
        fig.savefig(
            os.path.join(out_dir, f"window_error_timeseries_{window_name}.png"),
            dpi=180,
            bbox_inches="tight",
        )
        plt.close(fig)


def main():
    """Run the H/G/J/Lagrange comparison workflow end to end.

    This loads the configured cases, finds common times, writes the summary
    figure, local zoom figures, error-time-series figures, and GIFs.
    """
    lag_path = "/Users/alizeeli/Research/mini-MovingBD/LagEuler/Lagrangian/2-P+rho+u"
    out_root = "/Users/alizeeli/Research/mini-MovingBD/LagEuler/compare_outputs/H-J-G-Lag"
    tol = 1e-8
    t_max = 2.5
    zoom_windows = {
        "left_far": (0.0, 0.006),
        "left_mid": (0.0108, 0.0114),
    }

    case_cfgs = [
        {
            "label": "H",
            "kind": "h5",
            "path": "/Users/alizeeli/Research/mini-MovingBD/LagEuler/Euler/H-GbasedRefine/amrex_rays.h5",
            "style": dict(color="tab:blue", linestyle="-", linewidth=1.3),
        },
        {
            "label": "G",
            "kind": "h5",
            "path": "/Users/alizeeli/Research/mini-MovingBD/LagEuler/Euler/G-Fbased-changedBD/amrex_rays.h5",
            "style": dict(color="tab:red", linestyle="--", linewidth=1.3),
        },
        # {
        #     "label": "I1 adv1",
        #     "kind": "plotfile",
        #     "path": "/Users/alizeeli/Research/mini-MovingBD/LagEuler/Euler/I-advance1-likeLag",
        #     "style": dict(color="tab:green", linestyle="-", linewidth=1.1),
        # },
        # {
        #     "label": "I2 adv1+cfl0.2",
        #     "kind": "plotfile",
        #     "path": "/Users/alizeeli/Research/mini-MovingBD/LagEuler/Euler/I-advance1-cfl02",
        #     "style": dict(color="tab:orange", linestyle="--", linewidth=1.1),
        # },
        # {
        #     "label": "I3 adv1+band3",
        #     "kind": "plotfile",
        #     "path": "/Users/alizeeli/Research/mini-MovingBD/LagEuler/Euler/I-advance1-band3",
        #     "style": dict(color="tab:purple", linestyle="-", linewidth=1.1),
        # },
        # {
        #     "label": "I4 adv1+band1",
        #     "kind": "plotfile",
        #     "path": "/Users/alizeeli/Research/mini-MovingBD/LagEuler/Euler/I-advance1-band1",
        #     "style": dict(color="tab:brown", linestyle="--", linewidth=1.1),
        # },
        # {
        #     "label": "I5 adv1+band2",
        #     "kind": "plotfile",
        #     "path": "/Users/alizeeli/Research/mini-MovingBD/LagEuler/Euler/I-advance1-band2",
        #     "style": dict(color="tab:cyan", linestyle="-.", linewidth=1.1),
        # },
        {
            "label": "J-Hbased-advance1",
            "kind": "plotfile",
            "path": "/Users/alizeeli/Research/mini-MovingBD/LagEuler/Euler/J-Hbased-advance1",
            "style": dict(color="tab:cyan", linestyle="-.", linewidth=1.1),
        },
    ]

    os.makedirs(out_root, exist_ok=True)
    lag_times, lag_profiles = load_lagrange_profiles(lag_path)

    all_cases_by_var = {}
    common_time_inputs = [lag_times[lag_times <= t_max + 1e-12]]
    for var_name in ("rho", "p", "u"):
        cases = [load_case(cfg, var_name, t_max=t_max) for cfg in case_cfgs]
        all_cases_by_var[var_name] = cases
        if var_name == "rho":
            common_time_inputs.extend([case["times"] for case in cases])

    common_times = np.sort(find_common_times(common_time_inputs, tol=tol))
    common_times = common_times[common_times <= t_max + 1e-12]
    if len(common_times) == 0:
        raise RuntimeError(f"No common times found up to t={t_max}.")

    limits = compute_limits(common_times, all_cases_by_var, lag_times, lag_profiles, tol)

    summary_t = float(common_times[-1])
    plot_summary(
        summary_t,
        all_cases_by_var,
        lag_times,
        lag_profiles,
        limits,
        os.path.join(out_root, f"summary_t{summary_t:.2f}.png"),
        tol,
    )
    plot_zoom_windows(
        summary_t,
        all_cases_by_var,
        lag_times,
        lag_profiles,
        zoom_windows,
        out_root,
        tol,
    )
    plot_window_error_timeseries(
        common_times,
        all_cases_by_var,
        lag_times,
        lag_profiles,
        zoom_windows,
        out_root,
        tol,
    )

    for var_name in ("rho", "p", "u"):
        frame_dir = os.path.join(out_root, var_name)
        os.makedirs(frame_dir, exist_ok=True)
        frames = plot_gif_frames(
            var_name,
            common_times,
            all_cases_by_var,
            lag_times,
            lag_profiles,
            limits,
            frame_dir,
            tol,
        )
        imageio.mimsave(
            os.path.join(out_root, f"{var_name}.gif"),
            [imageio.imread(frame) for frame in frames],
            duration=0.20,
        )

    print("common_times", [round(t, 6) for t in common_times.tolist()])
    print("summary_time", round(summary_t, 6))
    print("output_dir", out_root)


def main_current_after_0p5_summary():
    """Plot one summary figure for all Euler cases that have data past 0.5 s.

    This reuses the existing loading/alignment helpers but avoids generating
    GIFs and extra diagnostics. The summary time is the latest common time
    shared by all configured Euler cases and the Lagrange reference, restricted
    to times at or above 0.5 s.
    """
    lag_path = "/Users/alizeeli/Research/mini-MovingBD/LagEuler/Lagrangian/2-P+rho+u"
    out_root = "/Users/alizeeli/Research/mini-MovingBD/LagEuler/compare_outputs/current_after_0p5_all_cases"
    tol = 1e-8
    t_max = 0.8
    summary_t = 0.8

    case_cfgs = [
        {
            "label": "H",
            "kind": "h5",
            "path": "/Users/alizeeli/Research/mini-MovingBD/LagEuler/Euler/H-GbasedRefine/amrex_rays.h5",
            "style": dict(color="tab:blue", linestyle="-", linewidth=1.2),
        },
        {
            "label": "G",
            "kind": "h5",
            "path": "/Users/alizeeli/Research/mini-MovingBD/LagEuler/Euler/G-Fbased-changedBD/amrex_rays.h5",
            "style": dict(color="tab:red", linestyle="--", linewidth=1.2),
        },
        {
            "label": "J",
            "kind": "plotfile",
            "path": "/Users/alizeeli/Research/mini-MovingBD/LagEuler/Euler/J-Hbased-advance1",
            "style": dict(color="tab:cyan", linestyle="-.", linewidth=1.1),
        },
        {
            "label": "I1 adv1",
            "kind": "plotfile",
            "path": "/Users/alizeeli/Research/mini-MovingBD/LagEuler/Euler/I-advance1-likeLag",
            "style": dict(color="tab:green", linestyle="-", linewidth=1.0),
        },
        {
            "label": "I4 band1",
            "kind": "plotfile",
            "path": "/Users/alizeeli/Research/mini-MovingBD/LagEuler/Euler/I-advance1-band1-3p0",
            "style": dict(color="tab:brown", linestyle="--", linewidth=1.0),
        },
        {
            "label": "I5 band2",
            "kind": "plotfile",
            "path": "/Users/alizeeli/Research/mini-MovingBD/LagEuler/Euler/I-advance1-band2-3p0",
            "style": dict(color="tab:olive", linestyle="-.", linewidth=1.0),
        },
        {
            "label": "I6 posthold",
            "kind": "plotfile",
            "path": "/Users/alizeeli/Research/mini-MovingBD/LagEuler/Euler/I-advance1-band1-postholdPonly-3p0",
            "style": dict(color="tab:purple", linestyle="-", linewidth=1.0),
        },
        {
            "label": "I7 rhooff",
            "kind": "plotfile",
            "path": "/Users/alizeeli/Research/mini-MovingBD/LagEuler/Euler/I-advance1-band1-posthold-rhooff-0p8",
            "style": dict(color="tab:pink", linestyle="--", linewidth=1.0),
        },
        {
            "label": "I8 uoff",
            "kind": "plotfile",
            "path": "/Users/alizeeli/Research/mini-MovingBD/LagEuler/Euler/I-advance1-band1-posthold-uoff-fast-0p8",
            "style": dict(color="tab:gray", linestyle="-.", linewidth=1.0),
        },
        {
            "label": "I9 relax0p1",
            "kind": "plotfile",
            "path": "/Users/alizeeli/Research/mini-MovingBD/LagEuler/Euler/I-advance1-band1-posthold-relax0p1-0p8",
            "style": dict(color="goldenrod", linestyle="-", linewidth=1.0),
        },
        {
            "label": "I10 relax0p05",
            "kind": "plotfile",
            "path": "/Users/alizeeli/Research/mini-MovingBD/LagEuler/Euler/I-advance1-band1-posthold-relax0p05-3p0",
            "style": dict(color="navy", linestyle="--", linewidth=1.0),
        },
        {
            "label": "I11 relax0p03",
            "kind": "plotfile",
            "path": "/Users/alizeeli/Research/mini-MovingBD/LagEuler/Euler/I-advance1-band1-posthold-relax0p03-3p0",
            "style": dict(color="teal", linestyle="-.", linewidth=1.0),
        },
        {
            "label": "I12 Ponly",
            "kind": "plotfile",
            "path": "/Users/alizeeli/Research/mini-MovingBD/LagEuler/Euler/I-advance1-band1-postholdPonly-3p0",
            "style": dict(color="tab:orange", linestyle="-", linewidth=1.0),
        },
        {
            "label": "I13 Ponly+yoff",
            "kind": "plotfile",
            "path": "/Users/alizeeli/Research/mini-MovingBD/LagEuler/Euler/I-advance1-band1-postholdPonly-yoff-3p0",
            "style": dict(color="tab:green", linestyle="--", linewidth=1.0),
        },
        {
            "label": "I14 allOff",
            "kind": "plotfile",
            "path": "/Users/alizeeli/Research/mini-MovingBD/LagEuler/Euler/I-advance1-band1-postholdAllOff-3p0",
            "style": dict(color="black", linestyle=":", linewidth=1.1),
        },
    ]

    os.makedirs(out_root, exist_ok=True)
    lag_times, lag_profiles = load_lagrange_profiles(lag_path)

    all_cases_by_var = {}
    for var_name in ("rho", "p", "u"):
        cases = [load_case(cfg, var_name, t_max=t_max) for cfg in case_cfgs]
        all_cases_by_var[var_name] = cases
    if lag_profile_at_time(lag_times, lag_profiles, summary_t, tol) is None:
        raise RuntimeError(f"No Lagrange frame found near t={summary_t}.")

    limits = compute_limits(np.array([summary_t], dtype=float), all_cases_by_var, lag_times, lag_profiles, tol)
    out_path = os.path.join(out_root, f"summary_all_cases_t{summary_t:.2f}.png")
    plot_summary(summary_t, all_cases_by_var, lag_times, lag_profiles, limits, out_path, tol)

    print("summary_time", round(summary_t, 6))
    print("output_path", out_path)


if __name__ == "__main__":
    main_current_after_0p5_summary()
