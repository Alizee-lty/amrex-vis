# I Cases Summary

## Relative to `H-GbasedRefine`

| Case | Changes Relative to `H-GbasedRefine` | `final_time` | `total_step` | Purpose / Outcome |
|---|---|---:|---:|---|
| `I-advance1-short` | `numeric.advance: 3 -> 1` | short test | short test | Earliest smoke test to verify first-order time advance runs |
| `I-advance1-likeLag` | `numeric.advance: 3 -> 1` | `0.5` | `60000` | Isolate whether first-order time advance alone moves Euler closer to Lag |
| `I-advance1-cfl02` | `numeric.advance: 3 -> 1`; `model.cfl: 0.4 -> 0.2` | `0.1` | `60000` | Test whether smaller CFL reduces boundary error; improvement was limited |
| `I-advance1-band3` | `numeric.advance: 3 -> 1`; add `ICFImplosion.drive_band_cells = 3` | `0.1` | `60000` | Narrow the right driving boundary to 3 cells |
| `I-advance1-band1` | `numeric.advance: 3 -> 1`; add `ICFImplosion.drive_band_cells = 1` | `0.1` | `60000` | Best short-time case in mean-error sense |
| `I-advance1-band2` | `numeric.advance: 3 -> 1`; add `ICFImplosion.drive_band_cells = 2` | `0.1` | `60000` | Compromise test between `band1` and `band3` |
| `I-advance1-band1-0p5` | Same as `I-advance1-band1`, longer run | `0.5` | `300000` | Verify whether the `band1` advantage persists to longer time; it does |
| `I-advance1-band1-3p0` | Same as `I-advance1-band1-0p5`, longer run | `3.0` | `1800000` | Formal long-time case for `0~3 s` comparison; currently running |

## Unchanged Settings

| Item | Value / Note |
|---|---|
| `numeric.reconst_x/y` | `101 / 101` |
| `numeric.grad_x/y` | `200 / 200` |
| Base mesh | `2496 x 8`, inherited from `H-GbasedRefine` |
| Main variables explored | `advance`, `cfl`, right-boundary `drive_band_cells` |

## Current Conclusions

| Question | Conclusion |
|---|---|
| Is unchanged `grad_x` the main reason? | No |
| Does changing only `advance` to 1 help? | Yes, but not enough at longer time |
| Does lowering `CFL` fix the main issue? | No, effect is limited |
| Does narrowing the right driving boundary help? | Yes; this points to the right moving-boundary treatment as the main source of discrepancy |
| Current best direction | `I-advance1-band1` |

## Key Error Metrics

### Up to `t <= 0.1`

| Case | `rho mean(meanabs)` | `p mean(meanabs)` | `u mean(meanabs)` | Note |
|---|---:|---:|---:|---|
| `H` | `4.83e-4` | `8.10e-6` | `3.73e-4` | Baseline |
| `I1 = advance1` | `2.89e-4` | `4.45e-6` | `2.83e-4` | Better average errors than `H` |
| `I4 = advance1 + band1` | `1.71e-4` | `2.54e-6` | `1.28e-4` | Best average-error case at short time |
| `I5 = advance1 + band2` | `1.91e-4` | `2.90e-6` | `1.29e-4` | Slightly worse than `band1`, but still better than `H` |

### Up to `t <= 0.5`

| Case | `rho mean(meanabs)` | `p mean(meanabs)` | `u mean(meanabs)` | Note |
|---|---:|---:|---:|---|
| `H` | `1.52e-3` | `2.55e-5` | `1.84e-3` | Baseline |
| `I1 = advance1` | `2.88e-3` | `4.17e-5` | `1.80e-3` | Not good enough at long time |
| `I4 = advance1 + band1` | `7.15e-4` | `1.05e-5` | `1.80e-4` | Best tested long-time case in mean-error sense |

### Final-Time Mean Errors at `t = 0.5`

| Case | `rho final_meanabs` | `p final_meanabs` | `u final_meanabs` |
|---|---:|---:|---:|
| `H` | `2.28e-3` | `3.85e-5` | `2.98e-3` |
| `I1 = advance1` | `7.63e-3` | `1.09e-4` | `4.57e-3` |
| `I4 = advance1 + band1` | `1.27e-3` | `1.81e-5` | `2.50e-4` |

### Stage Check for `I-advance1-band1-3p0` up to `t <= 0.25`

| Case | `rho mean(meanabs)` | `p mean(meanabs)` | `u mean(meanabs)` | Note |
|---|---:|---:|---:|---|
| `H` | `1.20e-3` | `2.02e-5` | `1.45e-3` | Baseline over the same time window |
| `I4_3p0 = advance1 + band1` | `4.14e-4` | `6.12e-6` | `1.45e-4` | Matches the earlier `0.5 s` validation trend |

### Stage Check Final-Frame Mean Errors at `t = 0.25`

| Case | `rho final_meanabs` | `p final_meanabs` | `u final_meanabs` |
|---|---:|---:|---:|
| `H` | `2.28e-3` | `3.84e-5` | `2.70e-3` |
| `I4_3p0 = advance1 + band1` | `7.70e-4` | `1.15e-5` | `1.50e-4` |

### Stage Check for `I-advance1-band1-3p0` up to `t <= 0.5`

| Case | `rho mean(meanabs)` | `p mean(meanabs)` | `u mean(meanabs)` | Note |
|---|---:|---:|---:|---|
| `H` | `1.52e-3` | `2.55e-5` | `1.84e-3` | Baseline over the same time window |
| `I4_3p0 = advance1 + band1` | `7.15e-4` | `1.05e-5` | `1.80e-4` | Matches the earlier `0.5 s` validation result |

### Stage Check Final-Frame Mean Errors at `t = 0.5`

| Case | `rho final_meanabs` | `p final_meanabs` | `u final_meanabs` |
|---|---:|---:|---:|
| `H` | `2.28e-3` | `3.85e-5` | `2.98e-3` |
| `I4_3p0 = advance1 + band1` | `1.27e-3` | `1.81e-5` | `2.50e-4` |

### Stage Check for `I-advance1-band1-3p0` up to `t <= 0.59`

| Case | `rho mean(meanabs)` | `p mean(meanabs)` | `u mean(meanabs)` | Note |
|---|---:|---:|---:|---|
| `H` | `1.41e-3` | `2.42e-5` | `1.71e-3` | Baseline over the same time window |
| `I4_3p0 = advance1 + band1` | `8.42e-4` | `1.21e-5` | `2.03e-4` | Still better in mean-error sense |

### Stage Check Final-Frame Mean Errors at `t = 0.59`

| Case | `rho final_meanabs` | `p final_meanabs` | `u final_meanabs` |
|---|---:|---:|---:|
| `H` | `2.82e-4` | `4.77e-6` | `5.90e-4` |
| `I4_3p0 = advance1 + band1` | `1.91e-3` | `2.49e-5` | `3.89e-4` |

### Stage Check for `I-advance1-band1-3p0` up to `t <= 0.71`

| Case | `rho mean(meanabs)` | `p mean(meanabs)` | `u mean(meanabs)` | Note |
|---|---:|---:|---:|---|
| `H` | `1.23e-3` | `2.11e-5` | `1.62e-3` | Baseline over the same time window |
| `I4_3p0 = advance1 + band1` | `1.16e-3` | `1.57e-5` | `2.67e-4` | `u` still much better; `rho/p` average advantage is now small |

### Stage Check Final-Frame Mean Errors at `t = 0.71`

| Case | `rho final_meanabs` | `p final_meanabs` | `u final_meanabs` |
|---|---:|---:|---:|
| `H` | `2.71e-4` | `4.54e-6` | `1.44e-3` |
| `I4_3p0 = advance1 + band1` | `3.67e-3` | `4.09e-5` | `7.54e-4` |

## `band1` vs `band2` at `t <= 0.5`

| Case | `rho mean(meanabs)` | `p mean(meanabs)` | `u mean(meanabs)` | Note |
|---|---:|---:|---:|---|
| `I4_3p0 = advance1 + band1` | `7.15e-4` | `1.05e-5` | `1.80e-4` | Better on `rho/p` |
| `I5_3p0 = advance1 + band2` | `7.51e-4` | `1.13e-5` | `1.77e-4` | Slightly better on `u` only |

## `band1` vs `band2` Peak Errors at `t <= 0.5`

| Case | `rho mean(maxabs)` | `p mean(maxabs)` | `u mean(maxabs)` | Note |
|---|---:|---:|---:|---|
| `I4_3p0 = advance1 + band1` | `4.43e-1` | `7.42e-3` | `8.47e-2` | Better on `rho/p` peaks |
| `I5_3p0 = advance1 + band2` | `4.82e-1` | `8.57e-3` | `7.10e-2` | Better on `u` peak only |

## `band1` vs `band2` Final-Frame Mean Errors at `t = 0.5`

| Case | `rho final_meanabs` | `p final_meanabs` | `u final_meanabs` |
|---|---:|---:|---:|
| `I4_3p0 = advance1 + band1` | `1.27e-3` | `1.81e-5` | `2.50e-4` |
| `I5_3p0 = advance1 + band2` | `1.31e-3` | `1.90e-5` | `2.59e-4` |

## `band1` vs `band2` at `t <= 0.58`

| Case | `rho mean(meanabs)` | `p mean(meanabs)` | `u mean(meanabs)` | Note |
|---|---:|---:|---:|---|
| `I4_3p0 = advance1 + band1` | `8.24e-4` | `1.19e-5` | `1.99e-4` | Better on `rho/p` |
| `I5_3p0 = advance1 + band2` | `8.61e-4` | `1.28e-5` | `1.97e-4` | Slightly better on `u` only |

## `band1` vs `band2` Peak Errors at `t <= 0.58`

| Case | `rho mean(maxabs)` | `p mean(maxabs)` | `u mean(maxabs)` | Note |
|---|---:|---:|---:|---|
| `I4_3p0 = advance1 + band1` | `5.38e-1` | `8.91e-3` | `8.86e-2` | Better on `rho/p` peaks |
| `I5_3p0 = advance1 + band2` | `5.73e-1` | `1.00e-2` | `7.50e-2` | Better on `u` peak only |

## `band1` vs `band2` Final-Frame Mean Errors at `t = 0.58`

| Case | `rho final_meanabs` | `p final_meanabs` | `u final_meanabs` |
|---|---:|---:|---:|
| `I4_3p0 = advance1 + band1` | `1.80e-3` | `2.33e-5` | `3.90e-4` |
| `I5_3p0 = advance1 + band2` | `1.86e-3` | `2.53e-5` | `3.79e-4` |

## `band1` vs `band2` at `t <= 0.66`

| Case | `rho mean(meanabs)` | `p mean(meanabs)` | `u mean(meanabs)` | Note |
|---|---:|---:|---:|---|
| `I4_3p0 = advance1 + band1` | `1.00e-3` | `1.40e-5` | `2.33e-4` | Better on `rho/p` |
| `I5_3p0 = advance1 + band2` | `1.05e-3` | `1.50e-5` | `2.32e-4` | Slightly better on `u` only |

## `band1` vs `band2` Peak Errors at `t <= 0.66`

| Case | `rho mean(maxabs)` | `p mean(maxabs)` | `u mean(maxabs)` | Note |
|---|---:|---:|---:|---|
| `I4_3p0 = advance1 + band1` | `7.15e-1` | `1.13e-2` | `9.15e-2` | Better on `rho/p` peaks |
| `I5_3p0 = advance1 + band2` | `7.60e-1` | `1.26e-2` | `7.80e-2` | Better on `u` peak only |

## `band1` vs `band2` Final-Frame Mean Errors at `t = 0.66`

| Case | `rho final_meanabs` | `p final_meanabs` | `u final_meanabs` |
|---|---:|---:|---:|
| `I4_3p0 = advance1 + band1` | `2.79e-3` | `3.45e-5` | `6.04e-4` |
| `I5_3p0 = advance1 + band2` | `2.91e-3` | `3.62e-5` | `6.15e-4` |

## Post-Hold Pressure-Only Candidate

| Case | Change Relative to `I4_3p0 = advance1 + band1` | Intended Effect |
|---|---|---|
| `I-advance1-band1-postholdPonly-0p8` | `ICFImplosion.force_rho_after_hold = 0`; `ICFImplosion.force_u_after_hold = 0` | After `t_hold = 0.5`, stop forcing `rho/u` and keep only the pressure-side driving active |

## Early Check for `postholdPonly` at `t <= 0.09`

| Case | `rho mean(meanabs)` | `p mean(meanabs)` | `u mean(meanabs)` | Note |
|---|---:|---:|---:|---|
| `I4_3p0 = advance1 + band1` | `1.55e-4` | `2.31e-6` | `1.16e-4` | Baseline |
| `I6_posthold = postholdPonly` | `1.55e-4` | `2.31e-6` | `1.16e-4` | Identical before `t_hold`; the new switches do not alter early-time behavior |

## Check for `postholdPonly` at `t <= 0.5`

| Case | `rho mean(meanabs)` | `p mean(meanabs)` | `u mean(meanabs)` | Note |
|---|---:|---:|---:|---|
| `I4_3p0 = advance1 + band1` | `7.15e-4` | `1.05e-5` | `1.80e-4` | Baseline |
| `I6_posthold = postholdPonly` | `7.15e-4` | `1.05e-5` | `1.80e-4` | Still identical up to `t = 0.5`; the switch has not had time to change the solution yet |

## Post-Hold Window Check at `0.5 <= t <= 0.8`

This window isolates the behavior after `t_hold = 0.5`. It should be used for judging the post-hold switches; whole-window averages over `0 <= t <= 0.8` mix in the forced phase and understate the post-hold effect.

| Case | Change Relative to `I4_3p0 = advance1 + band1` | `rho mean(meanabs)` | `rho mean(maxabs)` | `p mean(meanabs)` | `p mean(maxabs)` | `u mean(meanabs)` | `u mean(maxabs)` |
|---|---|---:|---:|---:|---:|---:|---:|
| `I4_band1` | Keep forcing `rho/u` after hold | `2.96e-3` | `2.97e0` | `3.44e-5` | `3.81e-2` | `5.86e-4` | `1.16e-1` |
| `I6_posthold` | Stop forcing both `rho` and `u` after hold | `2.53e-3` | `1.63e-1` | `3.46e-5` | `2.57e-3` | `1.40e-3` | `1.62e-2` |
| `I7_rhooff` | Stop forcing `rho`, keep forcing `u` after hold | `2.55e-3` | `2.15e-1` | `3.57e-5` | `2.48e-3` | `1.20e-3` | `5.10e-2` |
| `I8_uoff` | Keep forcing `rho`, stop forcing `u` after hold | `2.46e-3` | `3.33e-1` | `3.70e-5` | `3.89e-3` | `1.61e-3` | `2.04e-2` |
| `I9_relax0p1` | Exponentially relax both `rho/u` forcing after hold with `tau = 0.1` | `2.44e-3` | `1.89e-1` | `3.60e-5` | `3.09e-3` | `1.43e-3` | `1.58e-2` |

### Post-Hold Interpretation

The dominant post-hold improvement from `I6_posthold`, `I7_rhooff`, and `I8_uoff` is in peak `rho/p` errors, not in mean pressure error. All three reduce the large localized density and pressure spikes by more than an order of magnitude relative to continuously forcing the driven cell. Physically, this is consistent with the Euler fixed-grid treatment repeatedly overwriting a real cell near the moving boundary with prescribed drive material; after the drive pressure begins to decay, this creates an artificial mass/impedance source that the Lagrangian code does not have, because the Lagrangian boundary injects information through a ghost state/Riemann interface and updates density through moving-cell compression.

The tradeoff is velocity. Stopping both `rho` and `u` forcing gives the smallest `rho/p` peak errors and the lowest velocity peak error, but a larger velocity mean error than the original `band1` case. Keeping `u` forcing while turning off `rho` (`I7_rhooff`) gives the best velocity mean among the post-hold switch cases, but worsens velocity peak error relative to `I6_posthold`. Keeping `rho` forcing while turning off `u` (`I8_uoff`) gives a low `rho` mean error in this window, but it has worse `rho/p` peaks than `I6_posthold` and `I7_rhooff`, and the worst velocity mean error. This makes `I8_uoff` a diagnostic case rather than a better scheme: post-hold density overwrite is not the only issue, but continuing density forcing without velocity forcing is not physically balanced.

The exponential relaxation case `I9_relax0p1` is a better-balanced variant than abrupt component switching. It gives the lowest `rho` mean error among the post-hold tests and the lowest velocity peak error, while keeping `rho/p` peak errors far below the continuously forced `band1` case. It does not beat `I6_posthold` on `rho/p` peaks, so the best interpretation is that a finite relaxation time reduces kinematic transients but still leaves some thermodynamic impedance mismatch from residual forced-state blending. This points to testing shorter relaxation times or pressure-only relaxation next, rather than returning to hard post-hold density overwrite.

## Post-Hold Component Test Provenance

| Case | Intended Change | Status |
|---|---|---|
| `I-advance1-band1-posthold-uoff-fast-0p8` | Keep forcing `rho`, stop forcing `u` after hold | Completed to `t = 0.8` using the current `build/macos-2d/APEX` binary after loading Spack/openmpi |
| `I-advance1-band1-posthold-relax0p1-0p8` | Stop hard post-hold `rho/u` overwrite and blend toward the forced state with `tau = 0.1` | Completed to `t = 0.8` using the current `build/macos-2d/APEX` binary after loading Spack/openmpi |

Current practical direction: keep `drive_band_cells = 1`, avoid post-hold hard overwrite of both thermodynamic and kinematic state, and refine the relaxation idea. The next most useful tests are `tau < 0.1` for faster release and pressure-only relaxation, because `tau = 0.1` improved velocity peak behavior but did not minimize `rho/p` peaks.

## Long Post-Hold Check at `0.5 <= t <= 3.0`

The long runs use a larger output interval to control storage: `model.plt_save_dtime = 0.05` and `model.chk_save_step = 300000`. The relaxation and pressure-only runs completed to `t = 3.0` with 62 plotfiles and about 323 MB of output each.

| Case | Change Relative to `I4_3p0 = advance1 + band1` | `rho mean(meanabs)` | `rho mean(maxabs)` | `p mean(meanabs)` | `p mean(maxabs)` | `u mean(meanabs)` | `u mean(maxabs)` |
|---|---|---:|---:|---:|---:|---:|---:|
| `I4_band1` | Keep forcing `rho/u` after hold | `6.49e-2` | `1.02e2` | `4.33e-4` | `5.22e-1` | `1.13e-2` | `1.15e-1` |
| `I10_relax0p05` | Exponentially relax both `rho/u` forcing after hold with `tau = 0.05` | `2.77e-2` | `6.82e-1` | `4.05e-4` | `4.52e-3` | `3.77e-3` | `2.00e-2` |
| `I11_relax0p03` | Exponentially relax both `rho/u` forcing after hold with `tau = 0.03` | `2.77e-2` | `6.82e-1` | `4.05e-4` | `4.51e-3` | `3.78e-3` | `2.00e-2` |
| `I12_postholdPonly` | Stop post-hold `rho/u` overwrite; keep only pressure decay | `2.77e-2` | `6.81e-1` | `4.05e-4` | `4.51e-3` | `3.78e-3` | `2.01e-2` |
| `I13_postholdPonly_yoff` | Also stop post-hold material-fraction overwrite | `2.77e-2` | `6.81e-1` | `4.05e-4` | `4.51e-3` | `3.78e-3` | `2.01e-2` |
| `I14_postholdAllOff` | Stop all post-hold cell-state overwrites in the drive band | `2.75e-2` | `5.39e-2` | `4.03e-4` | `5.86e-4` | `3.52e-3` | `8.92e-3` |

### Long-Time Interpretation

The post-hold switch cases are all strongly better than continuous post-hold hard forcing over the full `0.5~3.0 s` window. The largest improvement is in peak errors: `rho` peak error drops from `O(10^2)` to `O(1)`, pressure peak error drops by about two orders of magnitude, and velocity peak error drops by roughly a factor of six. This supports the physical interpretation that the main late-time Euler/Lagrange discrepancy is not the first-order time advance itself, but the fixed-grid moving-boundary treatment repeatedly imposing a thermodynamic/kinematic state inside real Euler cells after the drive enters decay.

Reducing the relaxation time from `tau = 0.05` to `tau = 0.03` does not produce a meaningful improvement, and the pure pressure-only case is also effectively identical at this metric precision. Turning off the post-hold material-fraction overwrite (`I13_postholdPonly_yoff`) also has no meaningful effect. Stopping all post-hold cell-state overwrites (`I14_postholdAllOff`) gives a different result: mean errors improve only slightly, but peak errors drop strongly. This identifies the remaining `rho/p/u` peaks in `I12` as artifacts of the fixed-grid post-hold pressure overwrite. However, the long-time mean density error remains `O(10^-2)`, so removing all post-hold overwrite still does not reproduce the Lagrangian boundary mechanism. The remaining mean discrepancy is more likely tied to how the moving boundary geometry and mass/volume transfer are represented, not to the post-hold source value itself.

`I14_postholdAllOff` is a diagnostic lower-impulse case, not necessarily the physically correct drive model, because the Lagrangian solver still has a decaying boundary thermodynamic state after `t_hold`. Its value is that it separates two effects: fixed-grid pressure overwrite drives localized peaks, while the remaining broad mean error comes from geometric/boundary-transfer mismatch.

## Material-Fraction Overwrite Check

`I13_postholdPonly_yoff` adds `ICFImplosion.force_y_after_hold = 0`, so after `t_hold` the driven band no longer resets `y1/y2/y3`. Its `0.5~3.0 s` metrics are numerically indistinguishable from `I12_postholdPonly`. This rules out post-hold material-fraction overwrite as the dominant remaining error source for the current diagnostics.

## Pressure Overwrite Check

`I14_postholdAllOff` adds `ICFImplosion.force_p_after_hold = 0` on top of the `rho/u/y` post-hold shutoff. This removes every post-hold cell-state overwrite inside the drive band. Compared with `I12_postholdPonly`, it reduces mean peak errors substantially:

| Metric | `I12_postholdPonly` | `I14_postholdAllOff` | Interpretation |
|---|---:|---:|---|
| `rho mean(maxabs)` | `6.81e-1` | `5.39e-2` | pressure overwrite is the main source of localized density spikes |
| `p mean(maxabs)` | `4.51e-3` | `5.86e-4` | fixed-grid pressure forcing creates localized pressure peaks |
| `u mean(maxabs)` | `2.01e-2` | `8.92e-3` | velocity peaks are also partly pressure-overwrite driven |

The pressure overwrite check narrows the diagnosis: for peak errors, the post-hold fixed-grid pressure overwrite is the main remaining source; for mean errors, a broader moving-boundary transfer mismatch remains.
