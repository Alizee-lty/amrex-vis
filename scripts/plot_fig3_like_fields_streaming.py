from __future__ import annotations

import os
import re
import sys
from pathlib import Path

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
sys.path.insert(0, str(SRC))

from analysis import compute_vorticity_source_terms_2d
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

    if "prob_lo" not in config or "prob_hi" not in config or "n_cell" not in config:
        raise ValueError(f"Failed to parse geometry from: {config_path}")
    return config


def _normalize_coord_1d(array):
    data = np.asarray(array).squeeze()
    if data.ndim == 0:
        return np.array([float(data)])
    if data.ndim == 1:
        return data
    if 1 in data.shape:
        return data.reshape(-1)
    raise ValueError(f"Unsupported coordinate shape: {data.shape}")


def _normalize_field_2d(array):
    data = np.asarray(array).squeeze()
    if data.ndim != 2:
        raise ValueError(f"Unsupported field shape after squeeze: {data.shape}")
    return data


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
    return (x_left, x_right), (prob_lo[1], prob_hi[1])


def clip_limits_to_domain(xlim, ylim, config):
    prob_lo = config["prob_lo"]
    prob_hi = config["prob_hi"]
    xlim = (max(prob_lo[0], xlim[0]), min(prob_hi[0], xlim[1]))
    ylim = (max(prob_lo[1], ylim[0]), min(prob_hi[1], ylim[1]))
    return xlim, ylim


def limits_from_center_size(center_x, center_y, width, height, config):
    half_w = 0.5 * width
    half_h = 0.5 * height
    xlim = (center_x - half_w, center_x + half_w)
    ylim = (center_y - half_h, center_y + half_h)
    return clip_limits_to_domain(xlim, ylim, config)


def resolve_window_limits(
    config,
    time_s,
    window_mode="preset",
    crop_mode="focus",
    fixed_xlim=None,
    fixed_ylim=None,
    window_size=None,
    window_center=None,
    t_ref=None,
    velocity=None,
):
    if window_mode == "preset":
        return build_crop_window(config, mode=crop_mode)

    if window_mode == "fixed_limits":
        if fixed_xlim is None or fixed_ylim is None:
            raise ValueError("fixed_xlim and fixed_ylim are required when window_mode='fixed_limits'")
        return clip_limits_to_domain(tuple(fixed_xlim), tuple(fixed_ylim), config)

    if window_mode == "fixed_size":
        if window_size is None or window_center is None:
            raise ValueError("window_size and window_center are required when window_mode='fixed_size'")
        return limits_from_center_size(
            center_x=float(window_center[0]),
            center_y=float(window_center[1]),
            width=float(window_size[0]),
            height=float(window_size[1]),
            config=config,
        )

    if window_mode == "moving_size":
        if window_size is None or window_center is None or velocity is None:
            raise ValueError(
                "window_size, window_center, and velocity are required when window_mode='moving_size'"
            )
        t_ref = float(time_s if t_ref is None else t_ref)
        dt = float(time_s) - t_ref
        center_x = float(window_center[0]) + float(velocity[0]) * dt
        center_y = float(window_center[1]) + float(velocity[1]) * dt
        return limits_from_center_size(
            center_x=center_x,
            center_y=center_y,
            width=float(window_size[0]),
            height=float(window_size[1]),
            config=config,
        )

    raise ValueError(f"Unsupported window_mode: {window_mode}")


def domain_figsize(prob_lo, prob_hi, base_height=6.0):
    lx = prob_hi[0] - prob_lo[0]
    ly = prob_hi[1] - prob_lo[1]
    if ly <= 0:
        return (10.0, base_height)
    width = max(10.0, 2.0 * base_height * (lx / ly))
    return (width, base_height)


def window_figsize(xlim, ylim, mode="auto", manual_figsize=None):
    if mode == "manual":
        if manual_figsize is None:
            raise ValueError("manual_figsize is required when figsize_mode='manual'")
        return tuple(manual_figsize)

    lx = abs(float(xlim[1]) - float(xlim[0]))
    ly = abs(float(ylim[1]) - float(ylim[0]))
    if ly <= 0:
        return (11.0, 7.0)

    aspect = lx / ly
    width = 10.5 + 1.2 * np.log10(max(aspect, 1.0))
    width = float(min(max(width, 11.0), 16.0))
    return (width, 7.0)


def detect_shock_x(frame, config):
    x, y = infer_plot_coordinates(frame, config)
    j = int(np.argmin(np.abs(y - config.get("y0_far", 0.0))))
    rho_line = frame["rho"][:, j]
    grad = np.abs(np.gradient(rho_line, x))
    return float(x[int(np.nanargmax(grad))])


def _plotfile_time_hint(plotdir):
    match = re.search(r"Prim_plt([0-9.Ee+-]+)", Path(plotdir).name)
    return None if not match else float(match.group(1))


def iter_plotfile_paths(euler_dir):
    plotfiles = sorted(path for path in Path(euler_dir).glob("Prim_plt*") if path.is_dir())
    if not plotfiles:
        raise FileNotFoundError(f"No Prim_plt* directories found under: {euler_dir}")
    return plotfiles


def load_plotfile_frame(plotfile_path, variables=("rho",), level=0):
    import yt

    yt.set_log_level("ERROR")
    ds = yt.load(str(plotfile_path))
    dims = np.array(ds.domain_dimensions, dtype=int) * (2 ** int(level))
    cg = ds.covering_grid(level=int(level), left_edge=ds.domain_left_edge, dims=dims)

    x3 = np.asarray(cg[("index", "x")].to("code_length").v).squeeze()
    y3 = np.asarray(cg[("index", "y")].to("code_length").v).squeeze()
    x = _normalize_coord_1d(x3[:, 0] if x3.ndim == 2 else x3[0, :, 0] if x3.ndim == 3 else x3)
    y = _normalize_coord_1d(y3[0, :] if y3.ndim == 2 else y3[:, 0, 0] if y3.ndim == 3 else y3)

    frame = {
        "frame": Path(plotfile_path).name,
        "time_s": float(ds.current_time.to("s").d),
        "source_plotfile": str(plotfile_path),
        "x": x,
        "y": y,
    }
    for name in variables:
        data = np.asarray(cg[("boxlib", name)].v).squeeze()
        frame[name] = _normalize_field_2d(data)
    return frame


def iter_h5_frame_keys(h5_path):
    with h5py.File(h5_path, "r") as f:
        keys = sorted(f.keys())
    if not keys:
        raise RuntimeError(f"No frames found in: {h5_path}")
    return keys


def iter_h5_frame_times(h5_path):
    records = []
    with h5py.File(h5_path, "r") as f:
        for idx, key in enumerate(sorted(f.keys())):
            records.append({
                "index": idx,
                "entry": key,
                "time_s": float(f[key].attrs["time_s"]),
            })
    if not records:
        raise RuntimeError(f"No frames found in: {h5_path}")
    return records


def load_h5_frame(h5_path, frame_key, variables=("rho",)):
    with h5py.File(h5_path, "r") as f:
        group = f[frame_key]
        frame = {
            "frame": frame_key,
            "time_s": float(group.attrs["time_s"]),
            "source_plotfile": group.attrs.get("source_plotfile", ""),
            "x": _normalize_coord_1d(group["x"][:]),
            "y": _normalize_coord_1d(group["y"][:]),
        }
        for name in variables:
            if name not in group:
                raise KeyError(f"Frame {frame_key} does not contain dataset '{name}'")
            frame[name] = _normalize_field_2d(group[name][:])
    return frame


def _time_in_window(time_s, t_min=None, t_max=None):
    if t_min is not None and time_s < t_min:
        return False
    if t_max is not None and time_s > t_max:
        return False
    return True


def iter_plotfile_time_records(source_path, level=0, t_min=None, t_max=None):
    records = []
    for idx, entry in enumerate(iter_plotfile_paths(source_path)):
        hinted_time = _plotfile_time_hint(entry)
        if hinted_time is not None and not _time_in_window(hinted_time, t_min=t_min, t_max=t_max):
            continue
        frame = load_plotfile_frame(entry, variables=(), level=level)
        time_s = float(frame["time_s"])
        if not _time_in_window(time_s, t_min=t_min, t_max=t_max):
            continue
        records.append({
            "index": idx,
            "entry": entry,
            "time_s": time_s,
        })
    return records


def select_entries_by_window(records, t_min=None, t_max=None):
    selected = [record for record in records if _time_in_window(record["time_s"], t_min=t_min, t_max=t_max)]
    if not selected:
        raise RuntimeError(f"No frames found in the requested time window: t_min={t_min}, t_max={t_max}")
    return selected


def select_entries_by_targets(records, target_times):
    if not target_times:
        raise ValueError("target_times must not be empty when time_mode='targets'")
    available = np.array([record["time_s"] for record in records], dtype=float)
    if available.size == 0:
        raise RuntimeError("No available frames to match target_times")

    selected = []
    used_entries = set()
    for target in target_times:
        idx = int(np.argmin(np.abs(available - float(target))))
        record = records[idx]
        if record["entry"] in used_entries:
            continue
        selected.append(record)
        used_entries.add(record["entry"])
    if not selected:
        raise RuntimeError("No frames selected from target_times")
    return selected


def plot_selected_frames(
    backend,
    source_path,
    rm2d_path,
    out_dir,
    crop_mode="focus",
    window_mode="preset",
    fixed_xlim=None,
    fixed_ylim=None,
    window_size=None,
    window_center=None,
    t_ref=None,
    velocity=None,
    figsize_mode="auto",
    manual_figsize=None,
    level=0,
    time_mode="window",
    t_min=None,
    t_max=None,
    target_times=None,
):
    config = parse_rm2d_config(rm2d_path)

    if backend == "plotfile":
        records = iter_plotfile_time_records(
            source_path,
            level=level,
            t_min=t_min if time_mode == "window" else None,
            t_max=t_max if time_mode == "window" else None,
        )
    elif backend == "h5":
        records = iter_h5_frame_times(source_path)
    else:
        raise ValueError(f"Unsupported backend: {backend}")

    if time_mode == "window":
        selected = select_entries_by_window(records, t_min=t_min, t_max=t_max)
    elif time_mode == "targets":
        selected = select_entries_by_targets(records, target_times or [])
    else:
        raise ValueError(f"Unsupported time_mode: {time_mode}")

    os.makedirs(out_dir, exist_ok=True)

    for item in selected:
        if backend == "plotfile":
            frame = load_plotfile_frame(item["entry"], variables=("rho", "p", "u", "v"), level=level)
            tag = Path(item["entry"]).name
        else:
            try:
                frame = load_h5_frame(source_path, item["entry"], variables=("rho", "p", "u", "v"))
            except KeyError as exc:
                print(f"Warning: skipped incomplete frame {item['entry']}: {exc}")
                continue
            tag = item["entry"]

        x, y = infer_plot_coordinates(frame, config)
        derived = compute_vorticity_source_terms_2d(
            x,
            y,
            frame["rho"],
            frame["p"],
            frame["u"],
            frame["v"],
        )
        t_s = float(frame["time_s"])
        xlim, ylim = resolve_window_limits(
            config=config,
            time_s=t_s,
            window_mode=window_mode,
            crop_mode=crop_mode,
            fixed_xlim=fixed_xlim,
            fixed_ylim=fixed_ylim,
            window_size=window_size,
            window_center=window_center,
            t_ref=t_ref,
            velocity=velocity,
        )
        figsize = window_figsize(
            xlim,
            ylim,
            mode=figsize_mode,
            manual_figsize=manual_figsize,
        )
        fields = [
            {
                "data": frame["rho"],
                "title": f"Density at t = {t_s:.3e} s",
                "cmap": "viridis",
                "colorbar_label": r"Density [kg m$^{-3}$]",
            },
            {
                "data": derived["compressibility"],
                "title": f"Compressibility term at t = {t_s:.3e} s",
                "cmap": "RdBu_r",
                "symmetric": True,
                "colorbar_label": r"Compressibility term [s$^{-2}$]",
            },
            {
                "data": derived["omega"],
                "title": f"Vorticity at t = {t_s:.3e} s",
                "cmap": "RdBu_r",
                "symmetric": True,
                "colorbar_label": r"Vorticity [s$^{-1}$]",
                "invert_y": True,
            },
            {
                "data": derived["baroclinic"],
                "title": f"Baroclinic torque at t = {t_s:.3e} s",
                "cmap": "RdBu_r",
                "symmetric": True,
                "colorbar_label": r"Baroclinic torque [s$^{-2}$]",
                "invert_y": True,
            },
        ]
        output_path = os.path.join(out_dir, f"fig3_like_streaming_{tag}.png")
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
        print(
            f"Saved {output_path}  "
            f"(t={t_s:.6e} s, source={frame['source_plotfile']})"
        )


def main():
    """
        time_mode = "window"
        t_min = 2.46e-11
        t_max = 3.00e-11

        window_mode = "moving_size"
        window_size = (2.5e-5, 1.5e-5)
        window_center = (3.8e-5, 7.5e-6)
        t_ref = 2.46e-11
        velocity = (8.0e5, 0.0)
    """
    backend = "h5"  # "plotfile" or "h5"
    plotfile_dir = "/Users/alizeeli/Research/mini-MovingBD/defect/0-gaussian_far"
    h5_path = "/Users/alizeeli/Research/mini-MovingBD/defect/0-gaussian_far/amrex_fields.h5"
    rm2d_path = "/Users/alizeeli/Research/mini-MovingBD/defect/RM2D.txt"
    out_dir = "/Users/alizeeli/Research/mini-MovingBD/defect/0-gaussian_far/fig3_like_startUpTime"
    crop_mode = "focus"  # used only when window_mode="preset"
    window_mode = "fixed_limits"  # "preset", "fixed_limits", "fixed_size", "moving_size"
    fixed_xlim = (30e-6,42e-6)  # e.g. (2.8e-5, 6.5e-5) or None
    fixed_ylim = (0.0, 5e-6) # e.g. (0.0, 1.5e-5)
    window_size = (30e-6,42e-6)  # e.g. (3.0e-5, 1.5e-5)
    window_center = None  # e.g. (4.2e-5, 7.5e-6)
    t_ref = None  # e.g. 2.6e-11
    velocity = None  # e.g. (1.2e6, 0.0)
    figsize_mode = "auto"  # "auto" or "manual"
    manual_figsize = None  # e.g. (14.0, 7.0)
    level = 0
    time_mode = "window"  # "window" or "targets"
    t_min = 2.4621755417729414e-11
    t_max = 3.0041033986032134e-11
    target_times = []  # e.g. [8.2e-10, 9.0e-10, 1.3e-9, 2.0e-9]

    source_path = plotfile_dir if backend == "plotfile" else h5_path
    plot_selected_frames(
        backend=backend,
        source_path=source_path,
        rm2d_path=rm2d_path,
        out_dir=out_dir,
        crop_mode=crop_mode,
        window_mode=window_mode,
        fixed_xlim=fixed_xlim,
        fixed_ylim=fixed_ylim,
        window_size=window_size,
        window_center=window_center,
        t_ref=t_ref,
        velocity=velocity,
        figsize_mode=figsize_mode,
        manual_figsize=manual_figsize,
        level=level,
        time_mode=time_mode,
        t_min=t_min,
        t_max=t_max,
        target_times=target_times,
    )


if __name__ == "__main__":
    main()
