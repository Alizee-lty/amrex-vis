import glob
import os
import re

import numpy as np


def load_lagrange_profiles(lag_path: str):
    profiles = []
    lag_files = sorted(glob.glob(os.path.join(lag_path, "rr*.plt")))
    if not lag_files:
        raise FileNotFoundError(f"No rr*.plt found under: {lag_path}")

    for file_name in lag_files:
        with open(file_name, "r") as f:
            header = f.readline().strip()

        match = re.search(r"=\s*([0-9.Ee+-]+)", header)
        if not match:
            raise ValueError(f"Cannot parse time from file: {file_name}")

        time_s = round(float(match.group(1)), 10)
        data = np.loadtxt(file_name, skiprows=1)
        if data.ndim == 1:
            data = data.reshape(1, -1)

        profiles.append({
            "time": time_s,
            "x": data[:, 0],
            "rho": data[:, 1],
            "u": data[:, 2],
            "p": data[:, 3],
        })

    lag_times = np.array([item["time"] for item in profiles])
    return lag_times, profiles
