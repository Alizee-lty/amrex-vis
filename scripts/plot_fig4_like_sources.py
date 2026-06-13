from __future__ import annotations

import os
import re
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
sys.path.insert(0, str(SRC))

from analysis import average_over_y, compute_vorticity_source_terms_2d
from io_euler import load_euler_fields_from_h5
from plotting import plot_source_term_lines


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
    return config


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
            candidates.append((idx, abs(shock_x - target_x)))
    if not candidates:
        ranking = []
        for idx, frame in enumerate(frames):
            shock_x = detect_shock_x(frame, config)
            ranking.append((idx, abs(shock_x - target_x)))
        candidates = sorted(ranking, key=lambda item: item[1])[:2]
    candidates = sorted(candidates, key=lambda item: item[0])
    chosen = [candidates[0][0]]
    if len(candidates) > 1:
        chosen.append(candidates[-1][0])
    return chosen


def main():
    h5_path = "/Users/alizeeli/Research/mini-MovingBD/defect/0-gaussian_far/amrex_fields.h5"
    rm2d_path = "/Users/alizeeli/Research/mini-MovingBD/defect/RM2D.txt"
    out_dir = "/Users/alizeeli/Research/mini-MovingBD/defect/0-gaussian_far/analysis_fig4_like_recent"

    times, frames = load_euler_fields_from_h5(h5_path, variables=("rho", "p", "u", "v"))
    config = parse_rm2d_config(rm2d_path)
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

        series_specs = [
            {
                "label": "Com",
                "y": average_over_y(derived["compressibility"]),
                "style": "--",
                "color": "red",
            },
            {
                "label": "Bar",
                "y": average_over_y(derived["baroclinic"]),
                "style": "-",
                "color": "black",
            },
            {
                "label": "Vis",
                "y": average_over_y(derived["viscous"]),
                "style": ":",
                "color": "green",
            },
        ]

        output_path = os.path.join(out_dir, f"fig4_like_{idx:05d}.png")
        plot_source_term_lines(
            x,
            series_specs,
            title=f"Y-averaged source terms at t = {matched_time:.3e} s",
            output_path=output_path,
        )


if __name__ == "__main__":
    main()
