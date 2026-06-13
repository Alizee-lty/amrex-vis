from __future__ import annotations

import os
import re
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
sys.path.insert(0, str(SRC))

from analysis import compute_vorticity_source_terms_2d
from io_euler import load_euler_fields_from_h5
from plotting import plot_four_panel_fields


def parse_rm2d_config(config_path):
    config = {}

    with open(config_path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            if line.strip().startswith("geometry.prob_lo"):
                vals = re.findall(r"[-+]?\d*\.?\d+(?:[Ee][-+]?\d+)?", line)
                config["prob_lo"] = (float(vals[0]), float(vals[1]))
            elif line.strip().startswith("geometry.prob_hi"):
                vals = re.findall(r"[-+]?\d*\.?\d+(?:[Ee][-+]?\d+)?", line)
                config["prob_hi"] = (float(vals[0]), float(vals[1]))
            elif line.strip().startswith("amr.n_cell"):
                vals = re.findall(r"[-+]?\d*\.?\d+(?:[Ee][-+]?\d+)?", line)
                config["n_cell"] = (int(float(vals[0])), int(float(vals[1])))
            elif line.strip().startswith("Defect.x0_far"):
                config["x0_far"] = float(line.split("=")[1].strip())
            elif line.strip().startswith("Defect.y0_far"):
                config["y0_far"] = float(line.split("=")[1].strip())
            elif line.strip().startswith("Defect.fwhm_far"):
                config["fwhm_far"] = float(line.split("=")[1].split("#")[0].strip())
            elif line.strip().startswith("SingleMod.x_sh"):
                config["x_sh"] = float(line.split("=")[1].strip())
            elif line.strip().startswith("SingleMod.infline"):
                config["infline"] = float(line.split("=")[1].strip())

    if "prob_lo" not in config or "prob_hi" not in config:
        raise ValueError(f"Failed to parse geometry.prob_lo/prob_hi from: {config_path}")

    return config


def domain_figsize(prob_lo, prob_hi, base_height=6.0):
    lx = prob_hi[0] - prob_lo[0]
    ly = prob_hi[1] - prob_lo[1]
    if ly <= 0:
        return (10.0, base_height)
    aspect = lx / ly
    width = max(10.0, 2.0 * base_height * aspect)
    return (width, base_height)


def normalize_frame_indices(frame_count, frame_indices):
    normalized = []
    for idx in frame_indices:
        if idx < 0:
            idx = frame_count + idx
        if 0 <= idx < frame_count:
            normalized.append(idx)
    return normalized


def build_crop_window(config, mode="focus"):
    prob_lo = config["prob_lo"]
    prob_hi = config["prob_hi"]

    if mode == "full":
        return (prob_lo[0], prob_hi[0]), (prob_lo[1], prob_hi[1])

    x0_far = config.get("x0_far", prob_lo[0])
    fwhm_far = config.get("fwhm_far", 0.0)
    x_sh = config.get("x_sh", prob_hi[0])
    infline = config.get("infline", x_sh)
    x_left = max(prob_lo[0], x0_far - 12.0 * fwhm_far)
    x_right = min(prob_hi[0], max(x_sh, infline) + 6.0 * fwhm_far)
    y_limits = (prob_lo[1], prob_hi[1])
    return (x_left, x_right), y_limits


def reconstruct_coordinates(config, field_shape):
    nx_cfg, ny_cfg = config["n_cell"]
    nx_field, ny_field = field_shape
    if (nx_field, ny_field) != (nx_cfg, ny_cfg):
        raise ValueError(
            f"Field shape {field_shape} does not match RM2D n_cell {(nx_cfg, ny_cfg)}"
        )

    prob_lo = config["prob_lo"]
    prob_hi = config["prob_hi"]
    dx = (prob_hi[0] - prob_lo[0]) / nx_cfg
    dy = (prob_hi[1] - prob_lo[1]) / ny_cfg
    x = prob_lo[0] + (np.arange(nx_cfg) + 0.5) * dx
    y = prob_lo[1] + (np.arange(ny_cfg) + 0.5) * dy
    return x, y


def infer_plot_coordinates(frame, config):
    rho_shape = frame["rho"].shape
    x = np.asarray(frame["x"]).reshape(-1)
    y = np.asarray(frame["y"]).reshape(-1)

    if x.size != rho_shape[0] or y.size != rho_shape[1] or np.unique(x).size <= 1 or np.unique(y).size <= 1:
        return reconstruct_coordinates(config, rho_shape)
    return x, y


def detect_shock_x(frame, config):
    x, y = infer_plot_coordinates(frame, config)
    j = int(np.argmin(np.abs(y - config.get("y0_far", 0.0))))
    rho_line = frame["rho"][:, j]
    grad = np.abs(np.gradient(rho_line, x))
    return float(x[int(np.nanargmax(grad))])


def select_frames_near_bubble(times, frames, config):
    target_x = config["x0_far"]
    fwhm = config.get("fwhm_far", 0.0)
    candidates = []
    for idx, frame in enumerate(frames):
        shock_x = detect_shock_x(frame, config)
        if target_x - 2.0 * fwhm <= shock_x <= target_x + 8.0 * fwhm:
            candidates.append((idx, abs(shock_x - target_x), shock_x, times[idx]))

    if not candidates:
        # Fall back to the frames whose detected shock is closest to the bubble center.
        ranking = []
        for idx, frame in enumerate(frames):
            shock_x = detect_shock_x(frame, config)
            ranking.append((idx, abs(shock_x - target_x), shock_x, times[idx]))
        candidates = sorted(ranking, key=lambda item: item[1])[:4]

    candidates = sorted(candidates, key=lambda item: item[0])
    pick = [candidates[0]]
    for item in candidates[1:]:
        if len(pick) == 4:
            break
        if item[0] - pick[-1][0] > 3:
            pick.append(item)

    while len(pick) < min(4, len(candidates)):
        next_item = candidates[len(pick)]
        if next_item not in pick:
            pick.append(next_item)

    return [item[0] for item in pick]


def main():
    h5_path = "/Users/alizeeli/Research/mini-MovingBD/defect/0-gaussian_far/amrex_fields.h5"
    rm2d_path = "/Users/alizeeli/Research/mini-MovingBD/defect/RM2D.txt"
    out_dir = "/Users/alizeeli/Research/mini-MovingBD/defect/0-gaussian_far/analysis_fig3_like_recent"
    crop_mode = "focus"  # "focus" or "full"

    times, frames = load_euler_fields_from_h5(h5_path, variables=("rho", "p", "u", "v"))
    config = parse_rm2d_config(rm2d_path)
    xlim, ylim = build_crop_window(config, mode=crop_mode)
    figsize = domain_figsize((xlim[0], ylim[0]), (xlim[1], ylim[1]), base_height=7.0)
    selected_indices = select_frames_near_bubble(times, frames, config)
    os.makedirs(out_dir, exist_ok=True)

    for idx in selected_indices:
        matched_time = times[idx]
        frame = frames[idx]
        x, y = infer_plot_coordinates(frame, config)
        derived = compute_vorticity_source_terms_2d(
            x,
            y,
            frame["rho"],
            frame["p"],
            frame["u"],
            frame["v"],
        )

        fields = [
            {
                "data": frame["rho"],
                "title": f"Density at t = {matched_time:.3e} s",
                "cmap": "viridis",
                "colorbar_label": "rho",
            },
            {
                "data": derived["omega"],
                "title": f"Vorticity at t = {matched_time:.3e} s",
                "cmap": "RdBu_r",
                "symmetric": True,
                "colorbar_label": "omega",
            },
            {
                "data": derived["compressibility"],
                "title": f"Compressibility term at t = {matched_time:.3e} s",
                "cmap": "RdBu_r",
                "symmetric": True,
                "colorbar_label": "Com",
            },
            {
                "data": derived["baroclinic"],
                "title": f"Baroclinic torque at t = {matched_time:.3e} s",
                "cmap": "RdBu_r",
                "symmetric": True,
                "colorbar_label": "Bar",
            },
        ]

        output_path = os.path.join(out_dir, f"fig3_like_{idx:05d}.png")
        plot_four_panel_fields(
            x,
            y,
            fields,
            output_path,
            xlim=xlim,
            ylim=ylim,
            aspect="equal",
            figsize=figsize,
        )


if __name__ == "__main__":
    main()
