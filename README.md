# Decoupled Trajectory Generation for Terrain Following Flights

MATLAB reference implementation for the paper

> **Decoupled Trajectory Generation for Terrain Following Flights: A Deterministic Approach**
> B. Tanyeri, İ. E. Uslu, Ü. C. Bekar, N. A. Güngör, F. Hashemzadeh, İ. Üstoğlu

The code generates a minimum-time, terrain-masked trajectory for a fixed-wing aircraft in the
vertical plane, without calling a numerical optimizer. The problem is decoupled into two stages
that are solved in sequence:

1. **Spatial altitude profile.** A quartic B-spline is initialized from the aircraft's launch state,
   the prominent terrain peaks and an exit tube, then repaired by a rule-based cycle that resolves
   terrain collisions, curvature (load factor) violations and flight path angle violations using
   upward-only control point shifts. The cycle terminates in a bounded number of iterations or
   flags the instance as infeasible.
2. **Velocity profile.** An adaptation of the Forward-Backward algorithm with Generic Acceleration
   constraints (FBGA) fits the time-optimal airspeed, throttle and speed brake schedule onto the
   fixed geometry, subject to the aircraft's V-n envelope, altitude-dependent thrust and drag polar.

Both stages are linear in the discretization size, so the whole pipeline runs in bounded,
deterministic time.

---

## Requirements

| Component | Needed for | Notes |
|---|---|---|
| MATLAB | everything | No build step; these are plain scripts and functions. |
| Signal Processing Toolbox | the generator | `findpeaks`, used for terrain peak prominence extraction. |
| Statistics and Machine Learning Toolbox | Monte Carlo analysis and figures | `prctile`. Not required to generate a trajectory. |
| **CasADi 3.5 or newer** | **`benchmark/` only** | Provides the NLP baseline the method is compared against. |

**The proposed algorithm itself needs no optimization solver.** CasADi is required only to reproduce
the comparison against the nonlinear programming (NLP) baseline in `benchmark/`.

### Installing CasADi

Download the MATLAB binary package for your platform from <https://web.casadi.org/get/>, unpack it,
and add the folder to the MATLAB path:

```matlab
addpath('/path/to/casadi-matlab');   % folder containing casadi.m / +casadi
import casadi.*
```

The benchmark scripts solve their NLPs with IPOPT and the MUMPS linear solver, both of which ship
with the standard CasADi binaries. No separate solver installation is needed.

---

## Quick start

One trajectory on one of the bundled terrain profiles, from the repository root:

```matlab
addpath('utils');

S      = load('downRangeVsMaxElev_20.mat');
x_grid = linspace(0, 10000, 401);
y_terr = interp1(S.rangeCenters(:,1), S.maxElev(:,1), x_grid, 'linear', 'extrap');

limits.nz_min = -2.5;      limits.nz_max = 4.0;
limits.n_work_min = -2.5;  limits.n_work_max = 4.0;
limits.n_limit_min = -3;   limits.n_limit_max = 7.33;
limits.v_stall = 80;  limits.v_max = 310;  limits.V_ne = 450;
limits.Mach_limit = 0.95;
limits.CL_max_pos = 0.9;  limits.CL_max_neg = -0.55;
limits.gamma_max = deg2rad(35);  limits.gamma_min = deg2rad(-22.5);
limits.h_safe = 50;

% params: mass, reference area, speed brake drag increment and the engine thrust
% grid over Mach and altitude. The full block is written out at the top of every
% benchmark/scenario*.m -- copy it from there.

init.x = 0;  init.y = y_terr(1) + 250;
init.gamma_rad = deg2rad(5);  init.v0 = 170;  init.alpha0 = deg2rad(2.86);

[Path, Profile, CP] = decoupled_optimizer(x_grid, y_terr, limits, init, params);
if isempty(Path)
    disp(lastwarn);            % infeasible within the present generation scheme
else
    plot(x_grid, y_terr, 'k', Path.x, Path.y, 'b', CP(1,:), CP(2,:), 'ro--');
end
```

---

## Repository layout

```
decoupled_optimizer.m       Stage 1 and the top-level driver: control polygon construction,
                            the rule-based repair cycle, launch tube spacing selection, and
                            the call into the velocity profiler.
fbga.m                      Stage 2. Forward-Backward velocity profiler: forward pass at full
                            thrust, backward pass at idle thrust with speed brake, intersected
                            against the operational limit curve.

utils/
  simple_basis_vec.m        Cox-de Boor quartic B-spline basis (single station).
  simple_basis_mat.m        Basis evaluated on a whole grid.
  simple_basis_deriv_vec.m  Analytic basis derivative, used for slope enforcement.
  simple_basis_deriv_mat.m  Basis derivative on a grid.
  calc_derivatives.m        Arc length, flight path angle and curvature from (Sx, Sy).
  launch_polygon.m          Initial control polygon: launch tube, terrain peaks, exit tube.
  launch_d_reach_ceil.m     Reachable-speed curvature ceilings over the entry window.
  launch_d_eval.m           Curvature ratio and terrain clearance for one candidate spacing.
  launch_d_query.m          Fast launch tube spacing selector.
  launch_d_exact.m          Reference feasible set for the spacing, by dense evaluation.
  thrust_lookup.m           Cached interpolant over the engine thrust grid.

benchmark/                  Comparison against the CasADi + IPOPT baseline (requires CasADi).
  scenario1.m               Fixed spatial path; both methods optimize only the velocity profile.
  scenario2.m               NLP optimizes control point altitudes on a uniform horizontal grid.
  scenario3.m               NLP optimizes control point altitudes on the horizontal grid chosen
                            by the proposed method.

monte_carlo_main.m          Monte Carlo robustness campaign (10,000 randomized scenarios).
mc_figures.m                Renders the Monte Carlo figures from a saved results file, without
                            re-running the campaign.

downRangeVsMaxElev_20.mat   The 20 terrain profiles used by every benchmark scenario.
```

---

## Reproducing the results in the paper

Run each script from its own directory so the relative paths resolve.

| Result | Script |
|---|---|
| Case study 1 (fixed path, velocity only) | `benchmark/scenario1.m` |
| Case study 2 (uniform horizontal grid NLP) | `benchmark/scenario2.m` |
| Case study 3 (deterministic horizontal grid NLP) | `benchmark/scenario3.m` |
| Monte Carlo campaign | `MC_N_OVERRIDE = 10000; monte_carlo_main` |
| Monte Carlo figures, without re-running | `mc_figures` |
| A single Monte Carlo figure | `mc_figures('mc_results.mat', 'figs_pub', 'time')` |

`cfg.N_runs` in `monte_carlo_main.m` defaults to 2000; the campaign reported in the paper is the
10,000-run one set with `MC_N_OVERRIDE` as above. The script sets the `TF_REACH` flag itself, so the
launch tube spacing is selected the same way as in the benchmark scenarios.

Each sampled initial state is screened against three necessary conditions before the planner is
called: a maximum-effort pull-up must clear the terrain, the terrain must not block the descent cone
into the exit point, and idle-thrust braking must be able to slow the aircraft to the speeds the
terrain ahead admits. States that fail are redrawn, so the console reports tens of thousands of
rejected draws for 10,000 retained scenarios; that is expected, not an error.

Each benchmark scenario prints a summary and the corresponding LaTeX table row for all 20 terrains.
`mc_figures` also echoes the computation-time statistics (median, mean, 90th and 99th percentile)
to the console, so the paper can be written from the console rather than read off the plot.

Two notes on the reported timings:

- The runtime quoted in the paper is the one the benchmark scripts print, measured inside the same
  loop as the NLP baseline so that both methods are timed under identical conditions. That loop
  interleaves an IPOPT solve between successive calls to the proposed method, and a sub-second
  measurement taken there picks up the solver's effect on processor clock and cache state, so it
  slightly overstates the generator's cost. Running the generator on its own, repeatedly, with
  nothing in between gives a lower figure. The higher in-loop number is reported deliberately: it
  errs against the proposed method rather than for it.
- The Monte Carlo campaign reports a larger mean than the benchmark. Its distribution is strongly
  right skewed: the typical run is of the same order as the benchmark, and the tail comes from the
  hardest instances, on which the scheme advances the maneuver target or re-selects the launch tube
  spacing and repeats the generation pass.

---

## Feasibility signalling

Infeasible instances are **not** raised as errors. The generator issues a MATLAB `warning` with an
`INFEASIBLE_*` identifier and returns empty outputs, so a caller must check for an empty return:

```matlab
[Path, Profile, CP] = decoupled_optimizer(terrain_x, terrain_y, limits, initial_state, params);
if isempty(Path)
    % infeasible within the present generation scheme; lastwarn() carries the reason
end
```

The identifiers distinguish infeasibility of the generation scheme from a genuine runtime failure,
and `monte_carlo_main.m` relies on that distinction when computing success rates. Keep the
identifiers intact if you extend the pipeline.

---

## Conventions

- Two structs are threaded through every function: `limits` (angles in radians, load factor bounds,
  stall and maximum speeds, lift coefficient bounds, safety clearance and ceiling altitudes) and
  `params` (mass, reference area, speed brake drag increment, and the engine thrust grid over Mach
  and altitude).
- `utils/calc_derivatives.m` is the single source of truth for arc length, flight path angle and
  curvature; do not recompute them elsewhere.
- The aircraft model, thrust grid and aerodynamic polynomials follow the generic supersonic aircraft
  of Bryson and the drag polar fits used by Lu and Pierson (1995).
- Setting the global `TF_DEBUG` to 2 or higher makes the generator emit per-stage diagnostic
  figures; it is off by default.

---

## Data

`downRangeVsMaxElev_20.mat` holds 20 downrange-versus-maximum-elevation terrain profiles
(`rangeCenters`, `maxElev`), extracted from DTED-2 elevation data through the uncertainty-aware
terrain scan described in the paper. All benchmark scenarios use the same 20 profiles under
identical initial conditions so the comparison isolates the algorithmic difference.

---

## Citation

<!-- TODO: replace with the final journal reference once the paper is published. -->

```bibtex
@article{tanyeri_terrain_following,
  title   = {Decoupled Trajectory Generation for Terrain Following Flights:
             A Deterministic Approach},
  author  = {Tanyeri, Bilgehan and Uslu, {\.I}brahim Enes and Bekar, {\"U}mit Can
             and G{\"u}ng{\"o}r, Nuri Arda and Hashemzadeh, Farzad
             and {\"U}sto{\u{g}}lu, {\.I}lker},
  journal = {},
  year    = {},
  doi     = {}
}
```

## Acknowledgements

The authors thank Turkish Aerospace Industries (TUSAŞ) for their support and the resources provided
during this research.
