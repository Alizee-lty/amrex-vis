from __future__ import annotations

import argparse
import glob
import re
from pathlib import Path

import h5py
import numpy as np
import yt

yt.set_log_level("error")


def load_lag_profiles(lag_dir: str, t_min: float, t_max: float):
    out = []
    for fname in sorted(glob.glob(str(Path(lag_dir) / "rr*.plt"))):
        with open(fname, "r", encoding="utf-8", errors="ignore") as f:
            match = re.search(r"=\s*([0-9.Ee+-]+)", f.readline())
        if not match:
            continue
        t = float(match.group(1))
        if t > t_max + 1e-12:
            break
        if t < t_min - 1e-12:
            continue
        data = np.loadtxt(fname, skiprows=1)
        out.append({
            "t": t,
            "x": data[:, 0],
            "rho": data[:, 1],
            "p": data[:, 2],
            "u": data[:, 3],
        })
    return out


def load_h5_case(h5_path: str, t_min: float, t_max: float):
    case = []
    with h5py.File(h5_path, "r") as f:
        for key in sorted(f.keys()):
            t = float(f[key].attrs["time_s"])
            if t > t_max + 1e-12:
                break
            if t < t_min - 1e-12:
                continue
            case.append({
                "t": t,
                "x": f[key]["x"][:],
                "rho": f[key]["rho"][:],
                "p": f[key]["p"][:],
                "u": f[key]["u"][:],
            })
    return case


def load_plotfile_case(case_dir: str, t_min: float, t_max: float):
    case = []
    for plotdir in sorted(Path(case_dir).glob("Prim_plt*")):
        if not plotdir.is_dir():
            continue
        ds = yt.load(str(plotdir))
        t = float(ds.current_time.to("s").d)
        if t > t_max + 1e-12:
            continue
        if t < t_min - 1e-12:
            continue
        ray = ds.ortho_ray(0, (ds.domain_center[1], ds.domain_center[2]))
        x = ray[("index", "x")].v
        order = np.argsort(x)
        case.append({
            "t": t,
            "x": x[order],
            "rho": ray[("boxlib", "rho")].v[order],
            "p": ray[("boxlib", "p")].v[order],
            "u": ray[("boxlib", "u")].v[order],
        })
    return case


def nearest_frame(case, t):
    times = np.array([frame["t"] for frame in case], dtype=float)
    idx = int(np.argmin(np.abs(times - t)))
    return case[idx]


def summarize_case(case_name, case, lag_profiles):
    print(f"CASE {case_name}")
    for var in ("rho", "p", "u"):
        mean_errs = []
        max_errs = []
        for lag in lag_profiles:
            frame = nearest_frame(case, lag["t"])
            interp = np.interp(lag["x"], frame["x"], frame[var])
            diff = np.abs(interp - lag[var])
            mean_errs.append(diff.mean())
            max_errs.append(diff.max())
        print(
            var,
            "mean(meanabs)", float(np.mean(mean_errs)),
            "mean(maxabs)", float(np.mean(max_errs)),
            "final_meanabs", float(mean_errs[-1]),
            "final_maxabs", float(max_errs[-1]),
        )
    print()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--lag-dir", required=True)
    parser.add_argument("--t-min", type=float, default=0.0)
    parser.add_argument("--t-max", type=float, required=True)
    parser.add_argument("--h5-case", action="append", default=[])
    parser.add_argument("--plotfile-case", action="append", default=[])
    args = parser.parse_args()

    lag_profiles = load_lag_profiles(args.lag_dir, args.t_min, args.t_max)
    if not lag_profiles:
        raise RuntimeError("No lag profiles loaded.")

    for item in args.h5_case:
        name, path = item.split("=", 1)
        case = load_h5_case(path, args.t_min, args.t_max)
        summarize_case(name, case, lag_profiles)

    for item in args.plotfile_case:
        name, path = item.split("=", 1)
        case = load_plotfile_case(path, args.t_min, args.t_max)
        summarize_case(name, case, lag_profiles)


if __name__ == "__main__":
    main()
