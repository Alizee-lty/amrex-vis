# %% cell 2
import yt
yt.set_log_level("error")
import matplotlib.pyplot as plt
import numpy as np
from mpl_toolkits.axes_grid1 import make_axes_locatable
from matplotlib.ticker import FuncFormatter, MaxNLocator
from matplotlib.colors import ListedColormap, BoundaryNorm,Normalize
from matplotlib import font_manager
import imageio
import os, re
from mpl_toolkits.axes_grid1 import make_axes_locatable
import glob
import pandas as pd
from PIL import Image
import h5py

# 【最后没有用】赋值单位需要import的
# from yt.units import m, cm, mm, kg, g, s, us

# %% cell 3
import matplotlib.pyplot as plt
import matplotlib
plt.rcParams.update({
    "font.family": "Times New Roman",  # 或 "serif", "Arial", "DejaVu Sans"
    "font.size": 10.5,
    "axes.labelsize": 10.5,
    "axes.titlesize": 14,
    "xtick.labelsize": 10.5,
    "ytick.labelsize": 10.5,
})

# %% cell 6
def find_common_times(times1, times2, tol=1e-6):
    common = []
    for t1 in times1:
        if np.any(np.abs(times2 - t1) < tol):
            common.append(t1)
    return np.array(common)
def find_nearest_index(arr, value):
    return np.argmin(np.abs(arr - value))
# --------- 共用辅助函数 ---------
def load_euler_from_h5(h5_path, var_name="p"):
    times_eul, x_all, var_all = [], [], []
    with h5py.File(h5_path, "r") as f:
        keys = sorted(f.keys())  # frame_00000, frame_00001, ...
        for k in keys:
            g = f[k]
            times_eul.append(float(g.attrs["time_s"]))
            x_all.append(g["x"][:])
            var_all.append(g[var_name][:])  # "p" / "rho" / "u"
    return np.array(times_eul), x_all, var_all

def sorted_profile(x, y, scale=1.0):
    x = np.asarray(x, dtype=float) / scale
    y = np.asarray(y, dtype=float)
    order = np.argsort(x)
    x_sorted = x[order]
    y_sorted = y[order]
    new_idx = np.arange(len(x_sorted))   # 👈 新编号
    return x_sorted, y_sorted, new_idx

def find_lagrange_profile(t, lag_times, lag_profiles, tol):
    i = find_nearest_index(lag_times, t)
    if abs(lag_times[i] - t) < tol:
        return lag_profiles[i]
    return None

def compute_global_limits(common_times, times_eul, lag_times, lag_profiles, x_all, var_all, scale, tol):
    x_min, x_max = np.inf, -np.inf
    p_min, p_max = np.inf, -np.inf

    for t in common_times:
        i_e = find_nearest_index(times_eul, t)
        x_e, p_e, _e = sorted_profile(x_all[i_e], var_all[i_e], scale=scale)

        lag_profile = find_lagrange_profile(t, lag_times, lag_profiles, tol)
        if lag_profile is None:
            continue

        x_l, p_l, _l = sorted_profile(lag_profile["x"], lag_profile["p"], scale=1)
        x_min = min(x_min, np.nanmin(x_e), np.nanmin(x_l))
        x_max = max(x_max, np.nanmax(x_e), np.nanmax(x_l))
        p_min = min(p_min, np.nanmin(p_e), np.nanmin(p_l))
        p_max = max(p_max, np.nanmax(p_e), np.nanmax(p_l))

    if not np.isfinite([x_min, x_max, p_min, p_max]).all():
        raise RuntimeError("Failed to determine global axis limits. Check if p/x contain valid numbers.")

    return x_min, x_max, p_min, p_max

def plot_var_frame(var_name, t, idx, times_eul, lag_times, lag_profiles, x_all, var_all,
                   x_limits, var_limits, out_dir, scale, tol,x_range=None, scatter = False):
    # Euler
    i_e = find_nearest_index(times_eul, t)
    x_e, var_e, _e = sorted_profile(x_all[i_e], var_all[i_e], scale=scale)

    lag_profile = find_lagrange_profile(t, lag_times, lag_profiles, tol)
    if lag_profile is None:
        return None
    
    x_l, var_l, _l = sorted_profile(lag_profile["x"], lag_profile[var_name], scale=1)
    
    if x_range is not None:
        mask_e = (x_e >= x_range[0]) & (x_e <= x_range[1])
        mask_l = (x_l >= x_range[0]) & (x_l <= x_range[1])

        x_e, var_e = x_e[mask_e], var_e[mask_e]
        x_l, var_l = x_l[mask_l], var_l[mask_l]

        
    plt.figure(figsize=(6, 4))
    if scatter:
        plt.scatter(x_e, var_e, s=8, c="blue", label="Euler")
        plt.scatter(x_l, var_l, s=12, c="red", marker="x", label="Lagrange")
    else:
        plt.plot(x_e, var_e, "b-", lw=1, label="Euler")
        plt.plot(x_l, var_l, "r--", lw=1.5, label="Lagrange")
    if x_range is not None:
        plt.xlim(x_range)
    else:
        plt.xlim(x_limits[0] * 0.99, x_limits[1] * 1.01)

    plt.ylim(var_limits[0] * 0.95, var_limits[1] * 1.05)
    plt.xlabel("x (Euler scaled)")
    plt.ylabel(f"{var_name}")
    plt.title(f"{var_name} comparison at t = {t:.3e}")
    plt.grid(True)
    plt.legend()

    frame_path = os.path.join(out_dir, f"frame_{idx:05d}.png")
    plt.savefig(frame_path, dpi=150, bbox_inches="tight")
    plt.close()
    return frame_path

# %% cell 8
# --------- 配置区（按需改路径/列名/容差） ---------
euler_path = "/data2/lty/202512-MovingBD/Jorg_Apex-Lag/euler/isotparp_rp-re-rp/G-Fbased-changedBD" 
# euler_path = "/data2/lty/202512-MovingBD/Jorg_Apex-Lag/euler/isotparp_rp-re-rp/gamma387"
ts = yt.load(f"{euler_path}/Prim_plt*")
# lag_path = "/data2/lty/202512-MovingBD/Jorg_Apex-Lag/lag/rp/all/results"   # rr*.plt 所在目录
# lag_path = "/data2/lty/202512-MovingBD/Lag-AllinOne/PUTinOrder/6-P+rho+u"
lag_path = "/data2/lty/202512-MovingBD/Jorg_Apex-Lag/lag/scaled/2-P+rho+u"

# 全局等比例缩放
scale = 1   # x_plot = x / scale
# 时间对齐容差
tol = 1e-5

# %% cell 10
euler_path = "/data2/lty/202512-MovingBD/Jorg_Apex-Lag/euler/isotparp_rp-re-rp/G-Fbased-changedBD"
ts = yt.load(f"{euler_path}/Prim_plt*")

if not os.path.exists(f"{euler_path}/amrex_rays.h5"):
    with h5py.File(f"{euler_path}/amrex_rays.h5", "w") as f:
        for i, ds in enumerate(ts):
            center = ds.domain_center
            t = ds.current_time.to("s").d
            ray = ds.ortho_ray(0, (center[1], center[2]))

            x = ray[("index","x")].v
            # print(f"Processing time {t:.3e} s, number of points: {len(x)}")
            p = ray[("boxlib","p")].v
            rho = ray[("boxlib","rho")].v
            u = ray[("boxlib","u")].v
            # 用 t 排序（最稳）
            t_param = ray["t"].v
            idx = np.argsort(t_param)

            x, p, rho, u = x[idx], p[idx], rho[idx], u[idx]

            g = f.create_group(f"frame_{i:05d}")
            g.attrs["time_s"] = t
            g.create_dataset("x",   data=x,   compression="gzip", compression_opts=4)
            g.create_dataset("p",   data=p,   compression="gzip", compression_opts=4)
            g.create_dataset("rho", data=rho, compression="gzip", compression_opts=4)
            g.create_dataset("u",   data=u,   compression="gzip", compression_opts=4)

            # 👉 释放内存
            del ray, x, rho, p, u

# %% cell 12
# --------- 读 Lagrange rr*.plt ---------
lag_profiles = []
lag_files = sorted(glob.glob(os.path.join(lag_path, "rr*.plt")))
if len(lag_files) == 0:
    raise FileNotFoundError(f"No rr*.plt found under: {lag_path}")

for fname in lag_files:
    with open(fname, "r") as f:
        header = f.readline().strip()

    match = re.search(r'=\s*([0-9.Ee+-]+)', header)
    if not match:
        raise ValueError(f"Cannot parse time from file: {fname}")

    t = round(float(match.group(1)), 10)
    data = np.loadtxt(fname, skiprows=1)
    if data.ndim == 1:
        data = data.reshape(1, -1)

    lag_profiles.append({
        "t": t,
        "x": data[:, 0],
        "rho": data[:, 1],
        "p": data[:, 2],
        "u": data[:, 3],
    })

lag_times = np.array([profile["t"] for profile in lag_profiles], dtype=float)


# %% cell 14
# 输出
_var_list = ["p","rho","u"]
_delta_idx = 5
dir = f"/data2/lty/202512-MovingBD/Jorg_Apex-Lag/analysis/G-2-P+rho+u"
for _var in _var_list:
    out_dir = f"{dir}/{_var}"
    gif_path = f"{dir}/{_var}.gif"
    frame_duration = 0.12  # seconds per frame
    # --------- 3) 找共同时间并排序 ---------
    times_eul, x_eul, var_eul = load_euler_from_h5(f"{euler_path}/amrex_rays.h5", var_name=_var)
    common_times = np.sort(find_common_times(times_eul, lag_times, tol=tol))
    print(f"Euler times: {len(times_eul)}  |  Lagrange times: {len(lag_times)}  |  Common: {len(common_times)}")
    if len(common_times) == 0:
        print("Example Euler times:", times_eul[:10])
        print("Example Lag   times:", lag_times[:10])
        raise RuntimeError("No common times found. Try increasing tol or check time units/format.")

    # --------- 4) 预扫描：确定全局坐标轴范围（缩放后） ---------
    x_min, x_max, p_min, p_max = compute_global_limits(
        common_times, times_eul, lag_times, lag_profiles, x_eul, var_eul, scale, tol
    )
    # --------- 5) 逐时间画帧 ---------
    os.makedirs(out_dir, exist_ok=True)
    frames = []
    for idx, t in enumerate(common_times):
        if idx % _delta_idx  == 0:
            frame_path = plot_var_frame(
                _var, t, idx, times_eul, lag_times, lag_profiles,
                x_eul, var_eul,
                (x_min, x_max), (p_min, p_max),
                out_dir, scale, tol,
                # (0.85, 1),  #x_limits
                # scatter=True,
                scatter = False
            )
            if frame_path is not None:
                frames.append(frame_path)

    print("Frames generated:", len(frames))
    if len(frames) == 0:
        raise RuntimeError("No frames were generated. Check time matching, data columns, and NaNs.")

    # --------- 6) 合成 GIF ---------
    images = [imageio.imread(f) for f in frames]
    imageio.mimsave(gif_path, images, duration=frame_duration)

    print(f"✅ GIF generated: {gif_path}")
    print(f"   Frames in: {dir}")

# %% cell 16
def extract_probe_time_series(
    x_probe,
    times,
    x_profiles,
    var_profiles
):
    vals = []

    for x, var in zip(x_profiles, var_profiles):

        idx = np.argmin(np.abs(x - x_probe))

        vals.append(var[idx])

    return np.array(times), np.array(vals)

def extract_lag_probe(
    x_probe,
    lag_times,
    lag_profiles,
    var_name
):

    vals = []

    for prof in lag_profiles:

        x = np.array(prof["x"])
        var = np.array(prof[var_name])

        idx = np.argmin(np.abs(x - x_probe))

        vals.append(var[idx])

    return np.array(lag_times), np.array(vals)

# %% cell 17
x_probe = 0.012

_var_list = ["rho","u","p"]

for _var in _var_list:

    # Euler
    times_eul, x_eul, var_eul = load_euler_from_h5(
        f"{euler_path}/amrex_rays.h5",
        var_name=_var
    )

    t_e, val_e = extract_probe_time_series(
        x_probe,
        times_eul,
        x_eul,
        var_eul
    )

    # Lagrange
    t_l, val_l = extract_lag_probe(
        x_probe,
        lag_times,
        lag_profiles,
        _var
    )

    # plot
    plt.figure(figsize=(6,4))

    plt.plot(t_e, val_e, 'b-', lw=2, label='Euler')
    plt.plot(t_l, val_l, 'r--', lw=2, label='Lagrange')

    plt.xlabel("time")
    plt.ylabel(_var)

    plt.title(f"{_var} at x={x_probe}")

    plt.grid(True)
    plt.legend()

    plt.savefig(f"{dir}/{_var}_probe.png", dpi=200)

    plt.close()

# %% cell 20
def plot_apex_frame(t, idx, times_eul, x_all, var_all,var_name,
                     var_limits, out_dir, scale=1, _dpi=200,
                     x_range=None,scatter=True, show_index=False):

    # 找到最接近时间 t 的帧
    i_e = find_nearest_index(times_eul, t)
    x_e, var_e, idx_e = sorted_profile(x_all[i_e], var_all[i_e], scale=scale)
    # ===== 限制范围（可选）=====
    if x_range is not None:
        mask = (x_e >= x_range[0]) & (x_e <= x_range[1])
        x_e = x_e[mask]
        var_e = var_e[mask]
        idx_e = idx_e[mask]
    
    x_limits = (min(x_e), max(x_e))
    
    # ===== 画图 =====
    plt.figure(figsize=(6, 4))
    if scatter:
        plt.scatter(x_e, var_e, c="blue", s=2)
    else:
        plt.plot(x_e, var_e, "b-", lw=1, label="Euler")
    if x_range is not None:
        plt.xlim(x_range)
    else:
        plt.xlim(x_limits[0] * 0.99, x_limits[1] * 1.01)

    if show_index:
        for i in range(len(x_e)):
             plt.text(x_e[i], var_e[i], str(idx_e[i]), fontsize=6)
            
    plt.ylim(var_limits[0] * 0.95, var_limits[1] * 1.05)

    plt.xlabel("x")
    plt.ylabel(f"{var_name}")
    plt.title(f"Euler Apex at t = {t:.3e}")
    plt.grid(True)

    frame_path = os.path.join(out_dir, f"{var_name}_{idx:05d}.png")
    plt.savefig(frame_path, dpi=_dpi, bbox_inches="tight")
    plt.close()

    return frame_path

# %% cell 21
def plot_apex_time_frame(t, idx, times_eul, x, var_all,
                     var_limits, out_dir, scale=1, _dpi=200,
                     x_range=None,scatter=True, show_index=False):
    

    # ===== 画图 =====
    plt.figure(figsize=(6, 4))
    if scatter:
        plt.scatter(x_e, var, c="blue", s=2)
    else:
        plt.plot(x_e, var[x], "b-", lw=1, label="Euler")
    if x_range is not None:
        plt.xlim(x_range)
    else:
        plt.xlim(x_limits[0] * 0.99, x_limits[1] * 1.01)

    if show_index:
        for i in range(len(x_e)):
             plt.text(x_e[i], var_e[i], str(idx_e[i]), fontsize=6)
            
    plt.ylim(var_limits[0] * 0.95, var_limits[1] * 1.05)

    plt.xlabel("x")
    plt.ylabel("p")
    plt.title(f"Euler Apex at t = {t:.3e}")
    plt.grid(True)

    frame_path = os.path.join(out_dir, f"apex_{idx:05d}.png")
    plt.savefig(frame_path, dpi=_dpi, bbox_inches="tight")
    plt.close()

    return frame_path

# %% cell 23
# euler_path = "/data2/lty/202512-MovingBD/Jorg_Apex-Lag/euler/isotparp_rp-re-rp/D-gamma167-Cv100-ucnstChanged"
euler_path = "/data2/lty/202512-MovingBD/Jorg_Apex-Lag/euler/isotparp_rp-re-rp/B-gamma167-Cv100"
var_name = "p"
times_eul, x_all, var_all = load_euler_from_h5(f"{euler_path}/amrex_rays.h5", var_name=var_name)
# times_eul, x_all, u_all = load_euler_from_h5(f"{euler_path}/amrex_rays.h5", var_name="u")
# times_eul, x_all, rho_all = load_euler_from_h5(f"{euler_path}/amrex_rays2.h5", var_name="rho")

out_dir = "/data2/lty/202512-MovingBD/Jorg_Apex-Lag/analysis/B/p"
os.makedirs(out_dir, exist_ok=True)
delta_idx = 5

for idx, t in enumerate(times_eul):
    if idx % delta_idx == 0 and idx < 5000:
        # dx = 0.2*0.0001 * idx
        dx = 0
        plot_apex_frame(
            t=t,
            idx=idx,
            times_eul=times_eul,
            x_all=x_all,
            var_all=var_all,   
            x_range = (0.985-dx, 1.015-dx),  
            var_limits=(np.min(var_all), np.max(var_all)),
            out_dir=out_dir,
            scale=3.0,
            _dpi=200,
            show_index=False,
            scatter = True
        )
        
image_files = sorted(glob.glob(f"{out_dir}/*.png"))

gif_path = os.path.join(out_dir, f"{var_name}.gif")

with imageio.get_writer(gif_path, mode='I', duration=0.1) as writer:

    for filename in image_files:

        image = imageio.imread(filename)

        writer.append_data(image)

print(f"GIF saved to: {gif_path}")

# %% cell 24
euler_path = "/data2/lty/202512-MovingBD/Jorg_Apex-Lag/euler/isotparp_rp-re-rp/B-gamma167-Cv100"
var_name = "p"
times_eul, x_all, var_all = load_euler_from_h5(f"{euler_path}/amrex_rays.h5", var_name=var_name)
# times_eul, x_all, u_all = load_euler_from_h5(f"{euler_path}/amrex_rays.h5", var_name="u")
# times_eul, x_all, rho_all = load_euler_from_h5(f"{euler_path}/amrex_rays2.h5", var_name="rho")

out_dir = f"{euler_path}/{var_name}"
os.makedirs(out_dir, exist_ok=True)
delta_idx = 5

for idx, t in enumerate(times_eul):
    if idx % delta_idx == 0 and idx < 500:
        # dx = 0.2*0.0001 * idx
        dx = 0
        plot_apex_frame(
            t=t,
            idx=idx,
            times_eul=times_eul,
            x_all=x_all,
            var_all=var_all,   
            # x_range = (0.985-dx, 1.015-dx),  
            var_limits=(np.min(var_all), np.max(var_all)),
            out_dir=out_dir,
            scale=3.0,
            _dpi=200,
            show_index=False,
            scatter = False
        )
        
image_files = sorted(glob.glob(f"{out_dir}/*.png"))
gif_path = os.path.join(out_dir, f"{var_name}.gif")

with imageio.get_writer(gif_path, mode='I', duration=0.1) as writer:
    for filename in image_files:
        image = imageio.imread(filename)
        writer.append_data(image)

print(f"GIF saved to: {gif_path}")

# %% cell 27
def plot_apex_total(times_eul, idx, x_all, var_all,var_name,
                     var_limits, out_dir, figsize=(4, 6),scale=1, _dpi=200,
                     x_range=None,scatter=True):

    t_list = []
    var_list = []
    for i, t in enumerate(times_eul):
        x_e, _var_e, idx_e = sorted_profile(x_all[i], var_all[i], scale=scale)

        # ===== 限制范围（可选）=====
        if x_range is not None:
            mask = (x_e >= x_range[0]) & (x_e <= x_range[1])
            x_e = x_e[mask]
            _var_e = np.trapezoid(_var_e[mask], x_e[mask])
        var_e = np.sum(_var_e)
        
        t_list.append(t)
        var_list.append(var_e)
    
    # ===== 画图 =====
    plt.figure(figsize=figsize)
    if scatter:
        plt.scatter(t_list, var_list, c="blue", s=1)
    else:
        plt.plot(t_list, var_list, "b-", lw=1, label="Euler")

    plt.ylim(var_list[0] * 0.95, var_list[1] * 1.05)

    plt.xlabel("t")
    plt.ylabel("p")
    plt.title(f"Euler total {var_name}")
    plt.grid(True)
    if scatter:
        frame_path = os.path.join(out_dir, f"{var_name}_total_scatter.png")
    else:
        frame_path = os.path.join(out_dir, f"{var_name}_total.png")
    plt.savefig(frame_path, dpi=_dpi, bbox_inches="tight")
    plt.close()

    return frame_path

# %% cell 28
euler_path = "/data2/lty/202512-MovingBD/Jorg_Apex-Lag/euler/isotparp_rp-re-rp/C-gamma167-Cv100-Refine"
times_eul, x_all, p_all = load_euler_from_h5(f"{euler_path}/amrex_rays.h5", var_name="p")

delta_idx = 1

out_dir = "/data2/lty/202512-MovingBD/Jorg_Apex-Lag/analysis/C/p"
os.makedirs(out_dir, exist_ok=True)

plot_apex_total(
    times_eul=times_eul,
    idx=idx,
    x_all=x_all,
    var_all=p_all,
    var_name="p",
    var_limits=(np.min(p_all), np.max(p_all)),
    out_dir=out_dir,
    scale=3.0,
    _dpi=200,
    scatter=True,
    figsize=(8, 2)
)


# %% cell 30
pressure_total = []

for profile in lag_profiles:
    x = profile["x"]
    p = profile["p"]

    # 按 x 排序（很重要，避免积分错误）
    idx = np.argsort(x)
    x_sorted = x[idx]
    p_sorted = p[idx]

    # 数值积分
    P_tot = np.sum(p_sorted)

    pressure_total.append(P_tot)
pressure_total = np.array(pressure_total)

plt.plot(lag_times, pressure_total, marker='o')
plt.xlabel("Time")
plt.ylabel("total pressure")
plt.title("lag total pressure vs Time")
plt.grid()
plt.show()

# %% cell 31
euler_path = "/data2/lty/202512-MovingBD/Jorg_Apex-Lag/euler/isotparp_rp-re-rp/B-gamma167-Cv100"

# 读取速度
var_name = "u"
times_eul, x_all, u_all = load_euler_from_h5(
    f"{euler_path}/amrex_rays.h5",
    var_name=var_name
)

# ===== 计算 du/dx =====
grad_u_all = []

for x, u in zip(x_all, u_all):
    # 非均匀网格也适用
    grad_u = np.gradient(u, x)
    grad_u_all.append(grad_u)

grad_u_all = np.array(grad_u_all)

# ===== 输出目录 =====
out_dir = f"{euler_path}/grad_u"
os.makedirs(out_dir, exist_ok=True)

delta_idx = 5

# 统一 colorbar 范围
vmin = np.min(grad_u_all)
vmax = np.max(grad_u_all)

for idx, t in enumerate(times_eul):

    if idx % delta_idx == 0 and idx < 500:

        dx = 0
        plot_apex_frame(
            t=t,
            idx=idx,
            times_eul=times_eul,
            x_all=x_all,

            # 改成 gradient
            var_all=grad_u_all,

            # x_range=(0.985-dx, 1.015-dx),
            var_limits=(vmin, vmax),
            out_dir=out_dir,

            # scale=0.015,
            _dpi=200,

            show_index=False,
            scatter=False
        )

# ===== 生成 GIF =====
image_files = sorted(glob.glob(f"{out_dir}/*.png"))

gif_path = os.path.join(out_dir, "grad_u.gif")

with imageio.get_writer(gif_path, mode='I', duration=0.1) as writer:

    for filename in image_files:

        image = imageio.imread(filename)
        writer.append_data(image)

print(f"GIF saved to: {gif_path}")

# %% cell 32
euler_dir = "/data2/lty/202512-MovingBD/Jorg_Apex-Lag/euler/isotparp_rp-re-rp"
euler_case = "F-caseBbased-scaleChanged"
euler_path = f"{euler_dir}/{euler_case}"

# 读取速度
var_name = "u"
times_eul, x_all, u_all = load_euler_from_h5(
    f"{euler_path}/amrex_rays.h5",
    var_name=var_name
)

# ===== 输出目录 =====
out_dir = f"{euler_case}/{var_name}"
os.makedirs(out_dir, exist_ok=True)

delta_idx = 5

# 统一 colorbar 范围
vmin = np.min(u_all)
vmax = np.max(u_all)

for idx, t in enumerate(times_eul):

    if idx % delta_idx == 0 and idx < 500:

        dx = 0
        # print(idx, t, np.min(u_all[idx]), np.max(u_all[idx])) 打印最大值，为了确认u的变化
        plot_apex_frame(
            t=t,
            idx=idx,
            times_eul=times_eul,
            x_all=x_all,

            # 改成 gradient
            var_all=u_all,
            var_name = var_name,
            # x_range=(0.985-dx, 1.015-dx),

            var_limits=(vmin, vmax),

            out_dir=out_dir,

            # scale=3.0,
            _dpi=200,

            show_index=False,
            scatter=False
        )

# ===== 生成 GIF =====
image_files = sorted(glob.glob(f"{out_dir}/*.png"))

gif_path = os.path.join(out_dir, "{}.gif".format(var_name))

with imageio.get_writer(gif_path, mode='I', duration=0.1) as writer:

    for filename in image_files:

        image = imageio.imread(filename)
        writer.append_data(image)

print(f"GIF saved to: {gif_path}")

# %% cell 33


