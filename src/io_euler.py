from __future__ import annotations

from pathlib import Path
from typing import Sequence

import h5py
import numpy as np


def _normalize_coord_1d(array):
    data = np.asarray(array).squeeze()
    if data.ndim == 0:
        return np.array([float(data)])
    if data.ndim == 1:
        return data
    # Handle stored coordinates such as (nx, 1) or (1, nx)
    if 1 in data.shape:
        return data.reshape(-1)
    raise ValueError(f"Unsupported coordinate shape: {data.shape}")


def _normalize_field(array):
    data = np.asarray(array).squeeze()
    if data.ndim not in (1, 2):
        raise ValueError(f"Unsupported field shape after squeeze: {data.shape}")
    return data


def load_euler_from_h5(h5_path: str, var_name: str = "p"):
    times_eul, x_profiles, value_profiles = [], [], []
    with h5py.File(h5_path, "r") as f:
        for key in sorted(f.keys()):
            group = f[key]
            times_eul.append(float(group.attrs["time_s"]))
            x_profiles.append(_normalize_coord_1d(group["x"][:]))
            value_profiles.append(_normalize_field(group[var_name][:]))
    return np.array(times_eul), x_profiles, value_profiles


def load_euler_fields_from_h5(
    h5_path: str,
    variables: Sequence[str] | None = None,
):
    times_eul = []
    frames = []

    with h5py.File(h5_path, "r") as f:
        for key in sorted(f.keys()):
            group = f[key]
            frame = {
                "frame": key,
                "time_s": float(group.attrs["time_s"]),
                "source_plotfile": group.attrs.get("source_plotfile", ""),
                "x": _normalize_coord_1d(group["x"][:]),
                "y": _normalize_coord_1d(group["y"][:]),
            }

            if variables is None:
                dataset_names = [name for name in group.keys() if name not in {"x", "y"}]
            else:
                dataset_names = list(variables)

            for name in dataset_names:
                frame[name] = _normalize_field(group[name][:])

            times_eul.append(frame["time_s"])
            frames.append(frame)

    return np.array(times_eul), frames


def find_frame_by_time(times: np.ndarray, target_time: float):
    idx = int(np.argmin(np.abs(times - target_time)))
    return idx, float(times[idx])


def _load_plotfile_series(euler_dir: Path, frame_stride: int):
    import yt

    plotfiles = sorted(
        path for path in euler_dir.glob("Prim_plt*")
        if path.is_dir()
    )
    if not plotfiles:
        raise FileNotFoundError(f"No Prim_plt* directories found under: {euler_dir}")

    datasets = []
    failed = []
    for plotfile in plotfiles:
        try:
            ds = yt.load(str(plotfile))
        except Exception as exc:
            failed.append((plotfile.name, exc))
            continue
        datasets.append(ds)

    if failed:
        failed_names = ", ".join(name for name, _ in failed)
        print(f"Warning: skipped unreadable plotfiles: {failed_names}")

    if not datasets:
        names = ", ".join(f"{name}: {exc}" for name, exc in failed)
        raise RuntimeError(f"Failed to load all plotfiles under {euler_dir}. Errors: {names}")

    datasets.sort(key=lambda ds: float(ds.current_time.to("s").d))
    if frame_stride > 1:
        datasets = datasets[::frame_stride]
    return datasets


def export_euler_fields(
    euler_path: str,
    output_path: str | None = None,
    variables: Sequence[str] = ("p", "rho", "u"),
    frame_stride: int = 1,
    overwrite: bool = False,
    level: int | None = None,
):
    """
    Export full 2D Euler fields from AMReX/yt plot directories into HDF5.

    Output layout:
      frame_00000/
        attr time_s
        x        1D x coordinates
        y        1D y coordinates
        <var>    2D array with shape (ny, nx)
    """
    try:
        import yt
        yt.set_log_level("ERROR")
    except ImportError as exc:  # pragma: no cover
        raise ImportError("yt is required to export Euler fields") from exc

    euler_dir = Path(euler_path)
    output_file = Path(output_path) if output_path else euler_dir / "amrex_fields.h5"

    if output_file.exists() and not overwrite:
        return str(output_file)

    datasets = _load_plotfile_series(euler_dir, frame_stride)
    datasets = sorted(datasets, key=lambda ds: float(ds.current_time.to("s").d))

    with h5py.File(output_file, "w") as f:
        for i, ds in enumerate(datasets):
            current_time_s = float(ds.current_time.to("s").d)

            grid_level = 0 if level is None else int(level)
            dims = np.array(ds.domain_dimensions, dtype=int) * (2 ** grid_level)

            cg = ds.covering_grid(
                level=grid_level,
                left_edge=ds.domain_left_edge,
                dims=dims,
            )

            x = cg[("index", "x")].to("code_length").v
            y = cg[("index", "y")].to("code_length").v

            g = f.create_group(f"frame_{i:05d}")
            g.attrs["time_s"] = current_time_s
            g.create_dataset("x", data=x[0, :], compression="gzip", compression_opts=4)
            g.create_dataset("y", data=y[:, 0], compression="gzip", compression_opts=4)

            for var_name in variables:
                field = ("boxlib", var_name)
                if field not in ds.field_list:
                    raise KeyError(f"Field not found in dataset: {field}")

                data = cg[field].v

                g.create_dataset(
                    var_name,
                    data=data,
                    compression="gzip",
                    compression_opts=4,
                )

    return str(output_file)


def export_euler_rays(
    euler_path: str,
    output_path: str | None = None,
    variables: Sequence[str] = ("p", "rho", "u"),
    ray_axis: int = 0,
    ray_coords: Sequence[float] | None = None,
    frame_stride: int = 1,
    overwrite: bool = False,
):
    """
    Export one 1D ray per frame from AMReX/yt plot directories into HDF5.

    Kept for backward compatibility with the original notebook workflow.
    """
    try:
        import yt
        yt.set_log_level("ERROR")
    except ImportError as exc:  # pragma: no cover
        raise ImportError("yt is required to export Euler rays") from exc

    euler_dir = Path(euler_path)
    output_file = Path(output_path) if output_path else euler_dir / "amrex_rays.h5"

    if output_file.exists() and not overwrite:
        return str(output_file)

    datasets = _load_plotfile_series(euler_dir, frame_stride)

    with h5py.File(output_file, "w") as f:
        for i, ds in enumerate(datasets):
            center = ds.domain_center
            coords = list(ray_coords) if ray_coords is not None else [center[1], center[2]]
            if ray_axis == 1:
                coords = list(ray_coords) if ray_coords is not None else [center[0], center[2]]
            elif ray_axis == 2:
                coords = list(ray_coords) if ray_coords is not None else [center[0], center[1]]

            t_s = ds.current_time.to("s").d
            ray = ds.ortho_ray(ray_axis, tuple(coords))

            x = ray[("index", "x")].v
            t_param = ray["t"].v if "t" in ray else np.arange(len(x))
            idx = np.argsort(t_param)

            g = f.create_group(f"frame_{i:05d}")
            g.attrs["time_s"] = float(t_s)
            g.create_dataset("x", data=x[idx], compression="gzip", compression_opts=4)

            for var_name in variables:
                field = ("boxlib", var_name)
                if field not in ds.field_list:
                    raise KeyError(f"Field not found in dataset: {field}")

                data = ray[field].v
                g.create_dataset(
                    var_name,
                    data=data[idx],
                    compression="gzip",
                    compression_opts=4,
                )

            del ray

    return str(output_file)

if __name__ == "__main__":
    # ❯ /data2/lty/miniconda/envs/yt/bin/python /data2/lty/202512-MovingBD/analysis/src/io_euler.py
    output = export_euler_fields(
        euler_path="./LagEuler/Euler/H-GbasedRefine",
        output_path="amrex_fields.h5",   # 输出文件名
        variables=("p", "rho", "u"),     # 要导出的变量
        frame_stride=1,                  # 每一帧都导出
        overwrite=True,                  # 如果已存在则覆盖
        level=None,
    )

    print(f"Exported Euler fields to: {output}")
