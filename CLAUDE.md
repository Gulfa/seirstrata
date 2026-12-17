# seirstrata

An R package with an age- and region-stratified SEIR-HD transmission model
with a ladder of immunity strata, in a deterministic (ODE) and a stochastic
(tau-leaping) version, written in odin2 and run with dust2; its observation
model gives a monty likelihood for fitting to hospital admissions. It holds
no pathogen-, country- or fitting-specific code: `sesong` (seasonal
respiratory scenarios for Norway) builds on it.

## Layout
- `inst/odin/seir_ode.R`, `inst/odin/seir_stoch.R`: the model equations
  (the source of truth). The two must keep the same parameters and states,
  in the same order.
- Generated from them by `odin2::odin_package(".")`, never edited by hand:
  `R/dust.R`, `R/cpp11.R`, `src/*.cpp`, `inst/dust/*.cpp`.
- `R/build_model.R`: `build_model()`, `update_model()`: user arguments →
  checked, expanded parameter list `model$pars`.
- `R/params.R`: expansion of parameters to age × region (and × stratum),
  contact-multiplier, `beta_t` and vaccination schedules.
- `R/mixing.R`, `R/r0.R`: mixing matrices; next-generation matrix, R0, R_eff.
- `R/run.R`, `R/output.R`, `R/summary_plot.R`, `R/compare.R`: running,
  output tables, summaries, plots, scenario comparison.
- `R/likelihood.R`: observation data, likelihood constructor.
- `R/example_data.R`: made-up admissions data.
- `docs/model_description.md` (equations), `docs/modifying_the_model.md`
  (checklist and worked example for changing the model).
- `tests/testthat/`: tests per area (model, strata, params, r0, beta
  schedules, beta random walk, vaccination schedule, output, compare,
  likelihood).

## Model
- Groups: age × region (`n_group = n_age * n_region`, age varying fastest);
  states are `[n_group, n_imm]` arrays (S, E, I, H, deaths, incidence) or
  `[n_group]` (R, doses, weekly admissions, `log_beta_rw`).
- Immunity: susceptibles sit on strata 1 (none) to `n_imm`; stratum
  multipliers `rel_susceptibility`, `rel_transmissibility`, `rel_hosp`
  (protection given infection), `rel_death`; waning k → k − 1 at
  `waning_rate[k]`. Infections keep their stratum. Everyone recovers into a
  single, fully protected `R`, which wanes (`waning_rate_R`) into
  `R_to_stratum`. Vaccination status is not tracked: doses move people below
  `vacc_stratum` up to it (doses to `R` are counted, change nothing).
- Transmission: `beta` (or calibrated from `R0` with the population all in
  stratum 1) × combined age/region mixing (`combine_mixing()`), changed over
  time by `mixing_schedule` (matrices), `beta_schedule` (group multipliers,
  `min(mult_i, mult_j)` between groups) and `beta_t` (global multiplier,
  linear between daily knots; for seasonality/holidays built outside).
  Stochastic model only: an optional random walk on log transmission from
  day `beta_rw_start` (sd `beta_rw_sd` per day; state `log_beta_rw`, same
  value in every group), for particle-filter fits; the ODE takes the
  parameters but ignores them, and `R0`/`R_eff` leave it out.
- Observation: admissions (daily, or weekly `inc_hosp_week` at days 7, 14,
  …, by age and/or region) ~ NegativeBinomial(`nb_size`).

## Exported functions
- `build_model(N, C_age, M_region, R0 | beta, latent_period,
  infectious_period, susceptibility, transmissibility, p_hosp,
  p_death_hosp, p_death_comm, dur_hosp, strata, rel_*, waning_rate,
  waning_rate_R, R_to_stratum, initial_strata, initial_R, vacc_stratum,
  vacc_schedule, I0, E0, mixing_schedule, beta_schedule, beta_t,
  beta_rw_sd = 0, beta_rw_start = 0)` →
  `seirstrata_model`. Group parameters: scalar, by age, by region or
  `n_age × n_region`; stratum parameters: scalar, by stratum or
  `n_age × n_imm`.
- `update_model(model, ...)`: rebuild with changed `build_model()` arguments.
- `run_model(model, type = "deterministic" | "stochastic", t_max, n_sim, dt,
  seed, n_threads, vars, state, t_start, pars)` → `seirstrata_run`
  (array `[age, region, stratum, sim, time]` per variable). `pars` replaces
  compiled parameters without rebuilding; `state` + `t_start` continue a run.
- `get_output(run, vars, by = character(0))` (`by`: any of `"age"`,
  `"region"`, `"stratum"`) → long data.table (`time`, `sim`, the `by`
  columns, `variable`, `value`), summed over what is not in `by`.
  Variables: `S E I H R D_hosp D_comm D`, `cum_infections cum_hosp
  cum_doses`, daily `inc_infections inc_hosp inc_deaths_hosp
  inc_deaths_comm inc_deaths inc_doses`, weekly `inc_hosp_week`, and
  `log_beta_rw` (summed like the others: use `run$states$log_beta_rw` or
  `by = c("age", "region")`, since every group holds the same value).
- `summary(run, by, level)`: per outcome (`cum_infections`, `cum_hosp`,
  `D` at the end, `peak_hosp_occupancy`, `peak_hosp_day`), mean, median and
  interval over simulations; also for comparisons. `plot(run, var, by,
  style = "spaghetti" | "ribbon")` → ggplot.
- `compare_scenarios(scenarios, t_max, type, n_sim, vars, ...)`: a named
  list of models (or runs) → `seirstrata_comparison` with a `scenario`
  column in `get_output()`.
- `R0(model)`, `R_eff(model, time)`: spectral radius of the
  next-generation matrix. `R0`: everyone in stratum 1, no multipliers, no
  `beta_t`. `R_eff`: the initial immunity distribution (people in `R` immune)
  with the multipliers and `beta_t` at `time`; not later infections, waning
  or doses.
- `combine_mixing(C_age, M_region)`: age and region mixing → group matrix.
- `model_data(data, model, period = "week" | "day", age_groups)`: admissions
  (`time`, `admissions`, optional `age`/`region`; weekly data at time 7, 14,
  …) → `seirstrata_data`. `age_groups` maps model ages to coarser data ages.
- `model_pars(model, overrides)`: `model$pars` with replacements (same names
  and sizes).
- `model_likelihood(model, data, pars, process, initial, type, nb_size,
  period, age_groups, n_particles, dt, n_threads, save_state,
  save_trajectories)` →
  `seirstrata_likelihood` (`$likelihood` monty model, `$packer`, `$filter`).
  Fitted `pars` are scalar model parameters, or mapped by `process(x)` →
  named list of model parameters (needs `initial`). Add a prior with monty
  and optimise or sample. `save_state`/`save_trajectories` keep each
  sample's end state (for `run_model(state = )` projections) and
  trajectories (`TRUE` or state names) in the samples' `observations`.
- `likelihood_pars(likelihood, x)`: model parameters at a fitted value, for
  `run_model(pars = ...)` (e.g. projections over posterior draws).
- `example_data()`: made-up weekly admissions.

## How to
- Dependencies: `dust2`, `monty` (and `odin2` for development) from
  https://mrc-ide.r-universe.dev (set in the container's Rprofile),
  `data.table`, `ggplot2`, `cpp11`.
- Install from the clone: `devtools::install("/cc_files/seirstrata",
  upgrade = FALSE)` (about 40 s, compiles C++). `sesong` uses the installed
  package.
- Change the model: edit both `inst/odin/*.R`, then
  `odin2::odin_package(".")`, `devtools::document()`, reinstall. Follow the
  checklist in `docs/modifying_the_model.md`.
- Test: `devtools::test()` (about 20 s including compilation).
- `devtools::load_all()` compiles without optimisation: the stochastic model
  and particle filters are several times slower; install before timing.

## Conventions and pitfalls
- data.table internally; exported results are data.tables, S3 classes
  `seirstrata_*` with print methods.
- A new parameter needs: an odin `parameter()` in both files, an argument in
  `build_model()` (expanded with `g()` if it varies by group), an entry in
  the `pars` list, a roxygen `@param`. `update_model()` then works for it.
- Anything that changes who infects whom must also change the
  next-generation matrix in `R/r0.R`, or R0 calibration is silently wrong.
- `model_pars()` / `run_model(pars = )` skip `build_model()`: nothing
  derived is recalculated (e.g. `beta` from `R0`), and array sizes are fixed.
- Weekly data must sit at model days 7, 14, …: model day 0 is the first day
  of a reporting week (a Monday for ISO weeks).
- A vector whose length equals both `n_age` and `n_imm` is read as by
  stratum.
- Tests check population conservation and deterministic/stochastic
  agreement: keep both when changing the model.
