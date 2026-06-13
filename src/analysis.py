import numpy as np


def extract_probe_time_series(x_probe, times, x_profiles, value_profiles):
    values = []
    for x, value in zip(x_profiles, value_profiles):
        idx = np.argmin(np.abs(x - x_probe))
        values.append(value[idx])
    return np.array(times), np.array(values)


def compute_total_over_time(x_profiles, value_profiles, use_trapezoid=False):
    totals = []
    for x, value in zip(x_profiles, value_profiles):
        if use_trapezoid:
            totals.append(np.trapezoid(value, x))
        else:
            totals.append(np.sum(value))
    return np.array(totals)


def compute_gradient_profiles(x_profiles, value_profiles):
    gradients = []
    for x, value in zip(x_profiles, value_profiles):
        gradients.append(np.gradient(value, x))
    return np.array(gradients)


def compute_vorticity_2d(x, y, u, v):
    du_dx, du_dy = np.gradient(u, x, y, edge_order=2)
    dv_dx, dv_dy = np.gradient(v, x, y, edge_order=2)
    return dv_dx - du_dy


def compute_divergence_2d(x, y, u, v):
    du_dx, _ = np.gradient(u, x, y, edge_order=2)
    _, dv_dy = np.gradient(v, x, y, edge_order=2)
    return du_dx + dv_dy


def compute_baroclinic_torque_2d(x, y, rho, p, rho_floor=1e-30):
    drho_dx, drho_dy = np.gradient(rho, x, y, edge_order=2)
    dp_dx, dp_dy = np.gradient(p, x, y, edge_order=2)
    rho_safe = np.maximum(rho, rho_floor)
    return (drho_dx * dp_dy - drho_dy * dp_dx) / (rho_safe ** 2)


def compute_compressibility_term_2d(x, y, u, v):
    omega = compute_vorticity_2d(x, y, u, v)
    div_u = compute_divergence_2d(x, y, u, v)
    return omega * div_u


def compute_vorticity_source_terms_2d(x, y, rho, p, u, v, nu=0.0):
    omega = compute_vorticity_2d(x, y, u, v)
    compressibility = compute_compressibility_term_2d(x, y, u, v)
    baroclinic = compute_baroclinic_torque_2d(x, y, rho, p)

    if nu == 0.0:
        viscous = np.zeros_like(omega)
    else:
        domega_dx, domega_dy = np.gradient(omega, x, y, edge_order=2)
        d2omega_dx2 = np.gradient(domega_dx, x, axis=0, edge_order=2)
        d2omega_dy2 = np.gradient(domega_dy, y, axis=1, edge_order=2)
        viscous = nu * (d2omega_dx2 + d2omega_dy2)

    return {
        "omega": omega,
        "compressibility": compressibility,
        "baroclinic": baroclinic,
        "viscous": viscous,
    }


def average_over_y(field_2d):
    return np.mean(field_2d, axis=1)
