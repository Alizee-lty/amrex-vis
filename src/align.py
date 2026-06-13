import numpy as np


def find_common_times(times1, times2, tol=1e-6):
    common = []
    for t1 in times1:
        if np.any(np.abs(times2 - t1) < tol):
            common.append(t1)
    return np.array(common)


def find_nearest_index(arr, value):
    return np.argmin(np.abs(arr - value))


def sort_profile(x, y, scale=1.0):
    x = np.asarray(x, dtype=float) / scale
    y = np.asarray(y, dtype=float)
    order = np.argsort(x)
    return x[order], y[order], np.arange(len(order))


def find_lagrange_profile(time_s, lag_times, lag_profiles, tol):
    idx = find_nearest_index(lag_times, time_s)
    if abs(lag_times[idx] - time_s) < tol:
        return lag_profiles[idx]
    return None
