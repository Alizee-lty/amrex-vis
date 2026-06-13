from __future__ import annotations

import glob
import os
import sys
from pathlib import Path

import imageio.v2 as imageio
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
sys.path.insert(0, str(SRC))

from io_euler import load_euler_from_h5


def plot_frame(t, idx, times_eul, x_all, var_all, var_name, var_limits, out_dir, scale=1, dpi=200, x_range=None, scatter=True):
    i_e = int(np.argmin(np.abs(times_eul - t)))
    x_e = np.asarray(x_all[i_e], dtype=float) / scale
    v_e = np.asarray(var_all[i_e], dtype=float)
    order = np.argsort(x_e)
    x_e = x_e[order]
    v_e = v_e[order]
    if x_range is not None:
        mask = (x_e >= x_range[0]) & (x_e <= x_range[1])
        x_e = x_e[mask]
        v_e = v_e[mask]
    plt.figure(figsize=(6, 4))
    if scatter:
        plt.scatter(x_e, v_e, c="blue", s=2)
    else:
        plt.plot(x_e, v_e, "b-", lw=1, label="Euler")
    plt.ylim(var_limits[0] * 0.95, var_limits[1] * 1.05)
    plt.xlabel("x")
    plt.ylabel(var_name)
    plt.title(f"Euler Apex at t = {t:.3e}")
    plt.grid(True)
    frame_path = os.path.join(out_dir, f"{var_name}_{idx:05d}.png")
    plt.savefig(frame_path, dpi=dpi, bbox_inches="tight")
    plt.close()
    return frame_path


def main():
    euler_path = "/data2/lty/202512-MovingBD/Jorg_Apex-Lag/euler/isotparp_rp-re-rp/B-gamma167-Cv100"
    out_dir = os.path.join(euler_path, "grad_u")
    os.makedirs(out_dir, exist_ok=True)
    times_eul, x_all, u_all = load_euler_from_h5(os.path.join(euler_path, "amrex_rays.h5"), var_name="u")

    grad_u_all = []
    for x, u in zip(x_all, u_all):
        grad_u_all.append(np.gradient(np.asarray(u, dtype=float), np.asarray(x, dtype=float)))
    grad_u_all = np.array(grad_u_all)

    vmin = np.min(grad_u_all)
    vmax = np.max(grad_u_all)
    delta_idx = 5
    for idx, t in enumerate(times_eul):
        if idx % delta_idx == 0 and idx < 500:
            plot_frame(
                t=t,
                idx=idx,
                times_eul=times_eul,
                x_all=x_all,
                var_all=grad_u_all,
                var_name="du_dx",
                var_limits=(vmin, vmax),
                out_dir=out_dir,
                scale=1.0,
                dpi=200,
                scatter=False,
            )
    image_files = sorted(glob.glob(os.path.join(out_dir, "*.png")))
    gif_path = os.path.join(out_dir, "grad_u.gif")
    with imageio.get_writer(gif_path, mode="I", duration=0.1) as writer:
        for filename in image_files:
            writer.append_data(imageio.imread(filename))


if __name__ == "__main__":
    main()
