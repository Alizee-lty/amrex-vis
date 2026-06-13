# movingbd_plot_refactor

这是从 `plot.ipynb` 拆出来的建议项目骨架，目标是：

- 路径和 case 配置集中管理
- Euler / Lagrange 读取逻辑分开
- 时间对齐逻辑单独封装
- 作图入口按任务拆成独立脚本
- 后续可以逐步把 notebook 里的代码迁移进来，而不是一次性重写

## 建议目录

src/movingbd_plot/
- `config.py`: 路径、变量名、缩放、时间容差、输出目录
- `io_euler.py`: 读取 yt / h5，导出 `amrex_rays.h5`
- `io_lagrange.py`: 读取 `rr*.plt`
- `align.py`: 时间对齐、最近时刻匹配、坐标排序、全局范围计算
- `plotting.py`: 单帧对比图、Apex 单独图、时间序列图
- `analysis.py`: probe 提取、总量积分、梯度计算

scripts/
- `export_euler_rays.py`: 从 `Prim_plt*` 导出 `amrex_rays.h5`
- `compare_profiles.py`: Euler vs Lagrange 同步对比并输出 png/gif
- `probe_series.py`: 固定探针点的时间序列比较
- `total_quantity.py`: 总量随时间变化
- `gradient_u.py`: 速度梯度分析

## notebook 现有块对应关系

- cell 6: 通用工具函数 -> `align.py`, `io_euler.py`, `plotting.py`
- cell 10: Apex 导出 h5 -> `scripts/export_euler_rays.py`
- cell 12: Lag 读取 -> `io_lagrange.py`
- cell 14: 逐帧比较作图 -> `scripts/compare_profiles.py`
- cell 16-17: probe 时间序列 -> `analysis.py` + `scripts/probe_series.py`
- cell 20-24: Apex 单独作图 -> `plotting.py`
- cell 27-30: 总量分析 -> `analysis.py` + `scripts/total_quantity.py`
- cell 31-32: `u` / `du_dx` 分析 -> `analysis.py` + `scripts/gradient_u.py`

## 命名建议

把原来模糊的变量名改成更稳定的语义名：

- `dir` -> `output_root`
- `_var` -> `var_name`
- `_var_list` -> `var_names`
- `_delta_idx` / `delta_idx` -> `frame_stride`
- `ts` -> `euler_ts`
- `x_all`, `var_all` 保留，但在脚本层改成 `x_profiles`, `value_profiles`
- `tol` -> `time_tolerance`
- `scale` -> `x_scale`

## 推荐调用方式

1. 先导出 Euler 射线数据
   `python3 scripts/export_euler_rays.py`
2. 再做 Euler / Lag 对比
   `python3 scripts/compare_profiles.py`
3. 单独做 probe / total / gradient 分析
   `python3 scripts/probe_series.py`
   `python3 scripts/total_quantity.py`
   `python3 scripts/gradient_u.py`

## 渐进式迁移建议

第一步只迁函数，不改算法。
第二步把路径和 case 从代码里拿出来，放到 `config.py`。
第三步再把重复画图逻辑合并。
