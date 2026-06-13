"""Notebook cells 16-17 should migrate here: probe time-series comparison."""

from __future__ import annotations

import glob
import os
import re
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
sys.path.insert(0, str(SRC))

from io_euler import load_euler_from_h5


def extract_probe_time_series(x_probe, times, x_profiles, var_profiles):
    vals = []
    for x, var in zip(x_profiles, var_profiles):
        idx = np.argmin(np.abs(np.asarray(x) - x_probe))
        vals.append(var[idx])
    return np.array(times), np.array(vals)


def extract_lag_probe(x_probe, lag_times, lag_profiles, var_name):
    vals = []
    for prof in lag_profiles:
        x = np.array(prof["x"])
        var = np.array(prof[var_name])
        idx = np.argmin(np.abs(x - x_probe))
        vals.append(var[idx])
    return np.array(lag_times), np.array(vals)


def main():
    euler_path = "/Users/alizeeli/Research/mini-MovingBD/LagEuler/Euler/H-GbasedRefine"
    lag_path = "/Users/alizeeli/Research/mini-MovingBD/LagEuler/Lagrangian/2-P+rho+u"
    out_dir = "/Users/alizeeli/Research/mini-MovingBD/LagEuler/compare_outputs/probe_series"
    x_probe = 0.012
    var_list = ["rho", "u", "p"]
    os.makedirs(out_dir, exist_ok=True)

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
        lag_profiles.append({"t": t, "x": data[:, 0], "rho": data[:, 1], "p": data[:, 2], "u": data[:, 3]})
    lag_times = np.array([profile["t"] for profile in lag_profiles], dtype=float)

    for var_name in var_list:
        times_eul, x_eul, var_eul = load_euler_from_h5(os.path.join(euler_path, "amrex_rays.h5"), var_name=var_name)
        t_e, val_e = extract_probe_time_series(x_probe, times_eul, x_eul, var_eul)
        t_l, val_l = extract_lag_probe(x_probe, lag_times, lag_profiles, var_name)

        plt.figure(figsize=(6, 4))
        plt.plot(t_e, val_e, "b-", lw=2, label="Euler")
        plt.plot(t_l, val_l, "r--", lw=2, label="Lagrange")
        plt.xlabel("time")
        plt.ylabel(var_name)
        plt.title(f"{var_name} at x={x_probe}")
        plt.grid(True)
        plt.legend()
        plt.savefig(os.path.join(out_dir, f"{var_name}_probe.png"), dpi=200)
        plt.close()


if __name__ == "__main__":
    main()
