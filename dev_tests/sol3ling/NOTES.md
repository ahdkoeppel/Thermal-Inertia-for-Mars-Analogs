# Tests of the sol3ling flux/conductivity edits

These notes cover the uncommitted sol3ling changes from 2026-12-22:
- CH/CE is the default flux scheme again, with MOST as an option.
- θk is set from porosity, and the conductivity model is selectable.
- The tower driver uses a parameter registry.
- Later fixes, made while testing:
  - non-converged runs are now marked at every bad time step;
  - layer-2 conductivity;
  - the LargeWxData error model.

Status: every scripted test below passes. The items under "Still to test" are not covered by a script yet.

The scripts in this folder find the repo root on their own and write outputs to `tempdir/tima_sol3ling_tests`:

```
matlab -batch "run('dev_tests/sol3ling/test_solvers.m')"   % ~1.5 min; builds reference copies of main's formod/ with git
matlab -batch "run_select=2:5; run('dev_tests/sol3ling/test_tower.m')"   % run_select picks fits (1-5); do_extras=false skips sections 3-5
matlab -batch "run('dev_tests/sol3ling/test_mapping.m')"   % ~4 min incl. parpool start
```

`WH2022Inputs.mat` predates `MData.slope_angle` and `MData.aspect_cwfromS`. The tower and mapping tests set both to 0. The tower fits use 16 walkers × 4 steps, so they test the plumbing; they are not converged fits.

## Verified

### Solvers (test_solvers.m)

- **CH/CE default vs main.** It reproduces main exactly (0 °C) in both solvers when main uses the branch's 0.5 m/s wind floor. Against main as committed, it differs by up to 1.41 °C on WH2022, all from the wind floor (1 → 0.5 m/s, a branch change that was kept).
- **Evaporation depth.** A scalar `evap_depth` gives the same result as a constant series.
- **MOST:**
  - Iteration convergence: 4 iterations land within 0.025 °C of the converged result and 5 (the default) within 0.009 °C.
  - Unstable exchange is 1.5–2.2× neutral; stable exchange is 0.06–0.16× neutral.
  - The z0 guard fires.
  - The struct and name-value forms give identical results.
  - Subsurface latent heat is zero under MOST.
- **Conductivity models.** lu2007, CK2005 and LD2015 all run.
- **Initialization.** `tima_full_model` with `'Initialize',true` runs with the real material.

### Tower driver (test_tower.m)

- **Forward-model path.** `tima_model_args` + `tima_full_model` equals a direct solver call (0 °C).
- **Fits:**

| Run | Setup | Fitted parameters | Check |
|---|---|---|---|
| (a) | CH/CE, θk from porosity, 1layer, MCMC | k, m, CH, CE, θE | θk = 0.501 logged as fixed |
| (b) | MOST, `FitZ0`, 1layer, MCMC | k, m, θE, log10 z0 | no CH/CE; site inputs logged; χ²ν 2.4 vs 10.3 for (a) |
| (c) | CH/CE, θk fitted, 2layer, MCMC | the original 8, in the original order | generic bounds prior |
| (d) | MOST, CK2005, 2layer_fixed_lower, MCMC | k, m, θE, depth | k_lower, θk and z0 logged as fixed |
| (e) | CH/CE, 2layer_fixed_depth, surrogateopt | k, m, CH, CE, θE, k_lower | 250 evaluations; best χ²ν 5.2; log and plots run |

- **Guards.** These error with clear messages: MOST with z0 = 0.5 m, `'m_max',2` with lu2007, and density 3200 (negative porosity).
- **Legacy plotting.** `tima_plot_results` works when called without `MData.free_idx` (results saved before these edits).
- **Prep label lookup.** Optional site inputs are read by label from a synthetic `Additional_Inputs` file; positional entries are unchanged.

### Mapping (test_mapping.m)

- Two pixels were generated with k = 0.17 and 0.30 W/mK, then mapped back:

| Scheme | Mapped k | χ²ν |
|---|---|---|
| CHCE | 0.169, 0.297 | 0.001, 0.004 |
| MOST | 0.169, 0.297 | 0.002, 0.005 |

- This also exercises porosity θk in mapping, the `'IncreaseSampling'` typo fix and `solver_opts` reaching the solver.

### Fixes made during testing

- **Non-converged runs could win a fit (also on main).**
  - `T_surf_C(~isreal(T_surf_C)) = -65535` replaced only the first element, because `isreal` returns one value for the whole array.
  - Complex temperatures then gave negative χ², so surrogateopt chose unstable parameter sets. In run (e) it picked k = 2.6, θE = 0.35. MCMC would be drawn to them in the same way.
  - Every complex or NaN step is now marked, in `tima_heat_transfer.m`, `tima_heat_transfer_skin.m` and the `tima_full_model.m` IncreaseSampling path.
  - Note: on the WH2022 grid (5 mm top layer, dt = 60 s), every k above ~0.6 W/mK goes unstable. The default `k_upper_max` is 3.7, so much of the prior lies in an unstable region.
- **Layer-2 conductivity.** The ground flux now gives layer 2 the properties of the unit it sits in: mantle, upper, lower or ice.
  - Previously the normal solver always used `k_dry_std_lower` and the skin solver always used `k_dry_std_upper`.
  - Effect on WH2022, measured against a pre-fix snapshot:

| Case | Max change | χ²ν before → after |
|---|---|---|
| 1-layer, both schemes | 0 | unchanged |
| 2-layer, k_lower 0.6 at 10 cm | 7.4 °C | 20.7 → 9.6 |
| 2-layer, k_lower 0.05 at 2 cm | 7.6 °C | 35.9 → 14.3 |
| Ice at 30 cm | 0 | unchanged |
| Mantle 1.2 cm, k_mantle 0.05 | 5.8 °C (4.1 °C skin) | — |
| Skin solver, 2-layer | 0 | unchanged (it already used the upper value) |

  - Runs (c) and (e) above were made before this fix. Their plumbing checks still hold, but their numbers would differ now.
- **`Prep_For_TIMA_LargeWxData.m`** now uses the ±3 W/m² longwave error, as in the Small scripts. This replaces the old ±5 K `erf`, which returned an n×n matrix, and the `Temps_to_Fit` typo.

## Still to test

1. Tower with `'Skin',true` under MOST. The skin solver was only tested directly, on 2 days.
2. Tower with `'Initialize',true`, `'IncreaseSampling',true` and `'Parallel',true`.
3. A full-length MCMC comparison of CH/CE against MOST on WH2022, with fitted log10 z0. This confirms the auxiliary report's result with the new iterated Beljaars–Holtslag scheme. The 4-step run (b) already gives χ²ν 2.4 at z0 ≈ 3 mm, against 10.3 for CH/CE.
4. An interactive run of each prep script on a real dataset (they use `uigetfile`), including LargeWxData after its error-model fix.
5. Re-run any 2-layer or mantle results that matter. The layer-2 fix changes them by several °C.

## Not changed on purpose (decide separately)

- The branch's depth-based layer transition, the 0.5 m/s wind floor and the k_wet fallback in all conductivity models are kept.
- `tima_particle_density.m` keeps the branch's values. Sandstone (2400) and clay (3000) look like bulk-rock densities rather than grain densities.
- Stability limit vs priors: k > ~0.6 W/mK is unstable on the WH2022 grid. Narrow `k_upper_max` or refine dt and the grid; such runs are now rejected rather than accepted.
