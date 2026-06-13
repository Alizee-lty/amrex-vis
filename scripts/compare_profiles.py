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
    "axes.titlesize": 14,
    "xtick.labelsize": 10.5,
    "ytick.labelsize": 10.5,
})

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
sys.path.insert(0, str(SRC))

from io_euler import load_euler_from_h5


def find_common_times(time_arrays, tol=1e-6):
    ref = np.asarray(time_arrays[0], dtype=float)
    common = []
    for t in ref:
        if all(np.any(np.abs(np.asarray(arr, dtype=float) - t) < tol) for arr in time_arrays[1:]):
            common.append(t)
    return np.array(common, dtype=float)


def find_nearest_index(arr, value):
    arr = np.asarray(arr, dtype=float)
    return int(np.argmin(np.abs(arr - value)))


def sorted_profile(x, y, scale=1.0):
    x = np.asarray(x, dtype=float) / scale
    y = np.asarray(y, dtype=float)
    order = np.argsort(x)
    return x[order], y[order]


def find_lagrange_profile(t, lag_times, lag_profiles, tol):
    i = find_nearest_index(lag_times, t)
    if abs(lag_times[i] - t) < tol:
        return lag_profiles[i]
    return None


def compute_global_limits(common_times, cases, lag_times, lag_profiles, scale, tol, var_name):
    x_min, x_max = np.inf, -np.inf
    v_min, v_max = np.inf, -np.inf

    for t in common_times:
        lag_profile = find_lagrange_profile(t, lag_times, lag_profiles, tol)
        if lag_profile is None:
            continue

        x_l, v_l = sorted_profile(lag_profile["x"], lag_profile[var_name], scale=1.0)
        x_min = min(x_min, np.nanmin(x_l))
        x_max = max(x_max, np.nanmax(x_l))
        v_min = min(v_min, np.nanmin(v_l))
        v_max = max(v_max, np.nanmax(v_l))

        for case in cases:
            i_e = find_nearest_index(case["times"], t)
            x_e, v_e = sorted_profile(case["x"][i_e], case["values"][i_e], scale=scale)
            x_min = min(x_min, np.nanmin(x_e))
            x_max = max(x_max, np.nanmax(x_e))
            v_min = min(v_min, np.nanmin(v_e))
            v_max = max(v_max, np.nanmax(v_e))

    return x_min, x_max, v_min, v_max


def plot_var_frame(var_name, t, idx, cases, lag_times, lag_profiles, x_limits, var_limits, out_dir, scale, tol):
    lag_profile = find_lagrange_profile(t, lag_times, lag_profiles, tol)
    if lag_profile is None:
        return None

    plt.figure(figsize=(6, 4))

    for case in cases:
        i_e = find_nearest_index(case["times"], t)
        x_e, var_e = sorted_profile(case["x"][i_e], case["values"][i_e], scale=scale)
        plt.plot(x_e, var_e, **case["style"], label=case["label"])

    x_l, var_l = sorted_profile(lag_profile["x"], lag_profile[var_name], scale=1.0)
    plt.plot(x_l, var_l, color="black", linestyle="-.", linewidth=1.5, label="Lagrangian")

    plt.xlim(x_limits[0] * 0.99, x_limits[1] * 1.01)
    plt.ylim(var_limits[0] * 0.95, var_limits[1] * 1.05)
    plt.xlabel("x")
    plt.ylabel(var_name)
    plt.title(f"{var_name} comparison at t = {t:.3e}")
    plt.grid(True)
    plt.legend()

    frame_path = os.path.join(out_dir, f"frame_{idx:05d}.png")
    plt.savefig(frame_path, dpi=150, bbox_inches="tight")
    plt.close()
    return frame_path


def load_lagrange_profiles(lag_path):
    lag_profiles = []
    lag_files = sorted(glob.glob(os.path.join(lag_path, "rr*.plt")))
    if not lag_files:
        raise FileNotFoundError(f"No rr*.plt found under: {lag_path}")

    for fname in lag_files:
        with open(fname, "r") as f:
            header = f.readline().strip()
        match = re.search(r"=\s*([0-9.Ee+-]+)", header)
        if not match:
            raise ValueError(f"Cannot parse time from file: {fname}")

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

    lag_times = np.array([profile["t"] for profile in lag_profiles], dtype=float)
    return lag_times, lag_profiles


def main():
    lag_path = "/Users/alizeeli/Research/mini-MovingBD/LagEuler/Lagrangian/2-P+rho+u"
    out_root = "/Users/alizeeli/Research/mini-MovingBD/LagEuler/compare_outputs/H-G-L"
    var_list = ["rho", "p", "u"]
    scale = 1.0
    tol = 1e-10
    frame_duration = 0.12
    delta_idx = 5

    euler_cases = [
        {
            "label": "Euler H-GbasedRefine",
            "path": "/Users/alizeeli/Research/mini-MovingBD/LagEuler/Euler/H-GbasedRefine/amrex_rays.h5",
            "style": dict(color="tab:blue", linestyle="-", linewidth=1.2),
        },
        {
            "label": "Euler G-Fbased-changedBD",
            "path": "/Users/alizeeli/Research/mini-MovingBD/LagEuler/Euler/G-Fbased-changedBD/amrex_rays.h5",
            "style": dict(color="tab:red", linestyle="--", linewidth=1.4),
        },
    ]

    lag_times, lag_profiles = load_lagrange_profiles(lag_path)

    for var_name in var_list:
        out_dir = os.path.join(out_root, var_name)
        gif_path = os.path.join(out_root, f"{var_name}.gif")
        os.makedirs(out_dir, exist_ok=True)

        cases = []
        for case in euler_cases:
            times_eul, x_eul, var_eul = load_euler_from_h5(case["path"], var_name=var_name)
            cases.append({
                "label": case["label"],
                "times": times_eul,
                "x": x_eul,
                "values": var_eul,
                "style": case["style"],
            })

        common_times = np.sort(find_common_times([cases[0]["times"], cases[1]["times"], lag_times], tol=tol))
        print(
            f"{var_name}: H={len(cases[0]['times'])} | G={len(cases[1]['times'])} | "
            f"Lag={len(lag_times)} | Common={len(common_times)}"
        )
        if len(common_times) == 0:
            raise RuntimeError("No common times found. Try increasing tol.")

        x_min, x_max, v_min, v_max = compute_global_limits(
            common_times, cases, lag_times, lag_profiles, scale, tol, var_name
        )

        frames = []
        for idx, t in enumerate(common_times):
            if idx % delta_idx == 0:
                frame_path = plot_var_frame(
                    var_name,
                    t,
                    idx,
                    cases,
                    lag_times,
                    lag_profiles,
                    (x_min, x_max),
                    (v_min, v_max),
                    out_dir,
                    scale,
                    tol,
                )
                if frame_path is not None:
                    frames.append(frame_path)

        if not frames:
            raise RuntimeError("No frames were generated.")

        images = [imageio.imread(f) for f in frames]
        imageio.mimsave(gif_path, images, duration=frame_duration)
        print(f"saved {gif_path}")


if __name__ == "__main__":
    main()
