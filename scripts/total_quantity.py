"""Notebook cells 27-30 should migrate here: total quantity over time."""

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


def plot_total_quantity(times_eul, x_all, var_all, var_name, out_dir, scale=1.0, scatter=True, x_range=None, dpi=200):
    t_list = []
    var_list = []
    for i, t in enumerate(times_eul):
        x_e = np.asarray(x_all[i], dtype=float) / scale
        v_e = np.asarray(var_all[i], dtype=float)
        order = np.argsort(x_e)
        x_e = x_e[order]
        v_e = v_e[order]
        if x_range is not None:
            mask = (x_e >= x_range[0]) & (x_e <= x_range[1])
            x_e = x_e[mask]
            v_e = v_e[mask]
        total = np.trapezoid(v_e, x_e)
        t_list.append(t)
        var_list.append(total)

    plt.figure(figsize=(8, 2))
    if scatter:
        plt.scatter(t_list, var_list, c="blue", s=1)
        filename = f"{var_name}_total_scatter.png"
    else:
        plt.plot(t_list, var_list, "b-", lw=1, label="Euler")
        filename = f"{var_name}_total.png"
    plt.xlabel("t")
    plt.ylabel(var_name)
    plt.title(f"Euler total {var_name}")
    plt.grid(True)
    plt.savefig(os.path.join(out_dir, filename), dpi=dpi, bbox_inches="tight")
    plt.close()


def main():
    euler_path = "/data2/lty/202512-MovingBD/Jorg_Apex-Lag/euler/isotparp_rp-re-rp/C-gamma167-Cv100-Refine"
    out_dir = "/data2/lty/202512-MovingBD/Jorg_Apex-Lag/analysis/C/p"
    os.makedirs(out_dir, exist_ok=True)
    var_name = "p"
    scale = 3.0

    times_eul, x_all, p_all = load_euler_from_h5(os.path.join(euler_path, "amrex_rays.h5"), var_name=var_name)
    plot_total_quantity(times_eul, x_all, p_all, var_name, out_dir, scale=scale, scatter=True)


if __name__ == "__main__":
    main()
