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
    ref = np.asarray(time_arrays[0], dtype=float)
    common = []
    for t in ref:
        if all(np.any(np.abs(np.asarray(arr, dtype=float) - t) < tol) for arr in time_arrays[1:]):
            common.append(float(t))
    return np.array(common, dtype=float)


def find_nearest_index(arr, value):
    arr = np.asarray(arr, dtype=float)
    return int(np.argmin(np.abs(arr - value)))


def sorted_profile(x, y):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    order = np.argsort(x)
    return x[order], y[order]


def load_lagrange_profiles(lag_path, t_max):
    lag_profiles = []
    for fname in sorted(glob.glob(os.path.join(lag_path, "rr*.plt"))):
        with open(fname, "r", encoding="utf-8", errors="ignore") as f:
            header = f.readline().strip()
        match = re.search(r"=\s*([0-9.Ee+-]+)", header)
        if not match:
            continue
        t = round(float(match.group(1)), 10)
        if t > t_max + 1e-12:
            break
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


def load_plotfile_case(case_dir, var_name, t_max):
    times = []
    xs = []
    values = []
    for plotdir in sorted(Path(case_dir).glob("Prim_plt*")):
        if not plotdir.is_dir():
            continue
        ds = yt.load(str(plotdir))
        t = float(ds.current_time.to("s").d)
        if t > t_max + 1e-12:
            continue
        ray = ds.ortho_ray(0, (ds.domain_center[1], ds.domain_center[2]))
        x = ray[("index", "x")].v
        order = np.argsort(x)
        times.append(t)
        xs.append(x[order])
        values.append(ray[("boxlib", var_name)].v[order])
    return np.array(times, dtype=float), xs, values


def lag_profile_at_time(lag_times, lag_profiles, t, tol):
    idx = find_nearest_index(lag_times, t)
    if abs(lag_times[idx] - t) > tol:
        return None
    return lag_profiles[idx]


def compute_limits(common_times, cases, lag_times, lag_profiles, var_name, tol):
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
    return (x_min, x_max), (y_min, y_max)


def plot_summary(common_time, all_cases_by_var, lag_times, lag_profiles, limits, out_path, tol):
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.4), constrained_layout=True)
    for ax, var_name in zip(axes, ("rho", "p", "u")):
        cases = all_cases_by_var[var_name]
        for case in cases:
            idx = find_nearest_index(case["times"], common_time)
            x_e, y_e = sorted_profile(case["x"][idx], case["values"][idx])
            ax.plot(x_e, y_e, label=case["label"], **case["style"])
        lag = lag_profile_at_time(lag_times, lag_profiles, common_time, tol)
        x_l, y_l = sorted_profile(lag["x"], lag[var_name])
        ax.plot(x_l, y_l, color="black", linestyle="-.", linewidth=1.6, label="Lag")
        (x_min, x_max), (y_min, y_max) = limits[var_name]
        ax.set_xlim(x_min * 0.99, x_max * 1.01)
        ax.set_ylim(y_min * 0.95, y_max * 1.05)
        ax.set_xlabel("x")
        ax.set_ylabel(var_name)
        ax.set_title(f"{var_name} at t = {common_time:.2f}")
        ax.grid(True)

    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.5, -0.02))
    fig.savefig(out_path, dpi=180, bbox_inches="tight")
    plt.close(fig)


def plot_frames(var_name, common_times, cases, lag_times, lag_profiles, limits, out_dir, tol):
    frame_paths = []
    (x_min, x_max), (y_min, y_max) = limits
    for idx, t in enumerate(common_times):
        lag = lag_profile_at_time(lag_times, lag_profiles, t, tol)
        if lag is None:
            continue
        fig, ax = plt.subplots(figsize=(6.2, 4.3))
        for case in cases:
            i_case = find_nearest_index(case["times"], t)
            x_e, y_e = sorted_profile(case["x"][i_case], case["values"][i_case])
            ax.plot(x_e, y_e, label=case["label"], **case["style"])
        x_l, y_l = sorted_profile(lag["x"], lag[var_name])
        ax.plot(x_l, y_l, color="black", linestyle="-.", linewidth=1.6, label="Lag")
        ax.set_xlim(x_min * 0.99, x_max * 1.01)
        ax.set_ylim(y_min * 0.95, y_max * 1.05)
        ax.set_xlabel("x")
        ax.set_ylabel(var_name)
        ax.set_title(f"{var_name} comparison at t = {t:.2f}")
        ax.grid(True)
        ax.legend(loc="best")
        frame_path = os.path.join(out_dir, f"{var_name}_{idx:04d}.png")
        fig.savefig(frame_path, dpi=150, bbox_inches="tight")
        plt.close(fig)
        frame_paths.append(frame_path)
    return frame_paths


def main():
    t_max = 3.0
    tol = 1e-8
    lag_path = "/Users/alizeeli/Research/mini-MovingBD/LagEuler/Lagrangian/2-P+rho+u"
    out_root = "/Users/alizeeli/Research/mini-MovingBD/LagEuler/compare_outputs/H-I4-L-3p0"

    case_cfgs = [
        {
            "label": "H",
            "kind": "h5",
            "path": "/Users/alizeeli/Research/mini-MovingBD/LagEuler/Euler/H-GbasedRefine/amrex_rays.h5",
            "style": dict(color="tab:blue", linestyle="-", linewidth=1.4),
        },
        {
            "label": "I4 adv1+band1",
            "kind": "plotfile",
            "path": "/Users/alizeeli/Research/mini-MovingBD/LagEuler/Euler/I-advance1-band1-3p0",
            "style": dict(color="tab:brown", linestyle="--", linewidth=1.4),
        },
    ]

    os.makedirs(out_root, exist_ok=True)
    lag_times, lag_profiles = load_lagrange_profiles(lag_path, t_max=t_max)

    common_time_inputs = [lag_times]
    all_cases_by_var = {}
    for var_name in ("rho", "p", "u"):
        cases = []
        for cfg in case_cfgs:
            if cfg["kind"] == "h5":
                times, xs, values = load_euler_from_h5(cfg["path"], var_name=var_name)
                mask = times <= t_max + 1e-12
                times = times[mask]
                xs = [xs[i] for i in np.where(mask)[0]]
                values = [values[i] for i in np.where(mask)[0]]
            else:
                times, xs, values = load_plotfile_case(cfg["path"], var_name=var_name, t_max=t_max)
            cases.append({
                "label": cfg["label"],
                "style": cfg["style"],
                "times": np.asarray(times, dtype=float),
                "x": xs,
                "values": values,
            })
            if var_name == "rho":
                common_time_inputs.append(times)
        all_cases_by_var[var_name] = cases

    common_times = np.sort(find_common_times(common_time_inputs, tol=tol))
    if len(common_times) == 0:
        raise RuntimeError("No common times found.")

    limits = {}
    for var_name in ("rho", "p", "u"):
        limits[var_name] = compute_limits(
            common_times,
            all_cases_by_var[var_name],
            lag_times,
            lag_profiles,
            var_name,
            tol,
        )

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

    for var_name in ("rho", "p", "u"):
        frame_dir = os.path.join(out_root, var_name)
        os.makedirs(frame_dir, exist_ok=True)
        frame_paths = plot_frames(
            var_name,
            common_times,
            all_cases_by_var[var_name],
            lag_times,
            lag_profiles,
            limits[var_name],
            frame_dir,
            tol,
        )
        imageio.mimsave(
            os.path.join(out_root, f"{var_name}.gif"),
            [imageio.imread(frame) for frame in frame_paths],
            duration=0.16,
        )

    print("summary_time", round(summary_t, 6))
    print("n_frames", len(common_times))
    print("output_dir", out_root)


if __name__ == "__main__":
    main()
