# Roadmap

ventsim-mcp reads Ventsim `.vsm` models and has its own experimental solvers for airflow,
heat, gas and escape routes. The next step is less about new tools and more about trust:
checking what exists against Ventsim re-runs, then filling the physics that is still missing.

Every task below is a GitHub issue. Pick one, comment that you are on it, and follow
[CONTRIBUTING.md](CONTRIBUTING.md).

## Principles

1. **Check before you extend.** A result is only "matches Ventsim" when a Ventsim re-run says
   so. Reproducing a saved model is a reading check, not an accuracy figure.
2. **Say what is approximate.** Every experimental tool states in its docstring what it
   models, what it leaves out and how it was checked.
3. **No models in the repository.** Ventsim's examples and client models are not ours to
   share. Tests use small synthetic `.vsm` files; results from real models go into issues as
   numbers.
4. **Small pull requests.** One topic, one test, before/after bench output for solver changes.

## Milestones

### 0.15: validation

Check the tools that exist against Ventsim before adding more physics.

| Issue | Task | Needs Ventsim |
|---|---|---|
| #24 | Fan speed response on Tutorial2 | yes |
| #25 | Rock-heat response (`simulate_heat rock_temp`) | yes |
| #26 | Open and re-simulate every kind of written copy | yes |
| #27 | More before/after pairs for `bench/predict.py` | yes |
| #28 | `.vsm` files from other Ventsim versions | a file from that version |
| #29 | Fan pressure at the duty point (~0.7 % median) | no |
| #44 | Example prompts and outputs for every tool (prompts done in 0.16.0) | no |
| #45 | Lint and a synthetic-network benchmark in CI (done in 0.15) | no |
| #46 | Validation report page (done in 0.15) | no |

### 0.16: HVAC and transient

| Issue | Task |
|---|---|
| #32 | Solve airflow in HVAC models (rooms and doors) (0.16: rooms, duct ends in rooms and door links read by `hvac_layout`; `hvac.simulate` prototype still 38-117 % off, not a tool) |
| #33 | Leakage along auxiliary ventilation ducts (standalone `duct_leakage` in 0.15; inside the network open) |
| #34 | Time-dependent contaminant transport (gas, smoke, DPM) (done in 0.16.0: steady airflow) |

### 0.18: planning and emergencies

New tools without a Ventsim counterpart check yet (results welcome as validation issues):
`escape_under_smoke`, `fan_failure_matrix`, `airflow_requirement`, `methane_check`,
`vod_schedule`, `stopping_leakage`, `ventilation_report`; pressure readings in
`calibrate_airflow`; regulator and fan placement in `edit_airways` (placement needs a
Ventsim re-run, like #26).

### 0.19: critical path

`critical_path`: the intake-to-exhaust route with the largest frictional pressure drop, its
pressure profile and the regulator slack of every other airway (no Ventsim check yet).

### 0.20: fan and regulator planning

`system_curve` (fan duty over speed, fitted system curve), `air_age` (minutes since intake;
radon ages no longer fed by near-stagnant airways), `regulator_balance` (several target
airflows at once, fixed quantity method). No Ventsim check yet.

0.20.1: `critical_path` leaves regulators and doors out of the route drops, so slack is no
longer zero on balanced networks; regulator pressure on the path is reported apart
(`include_regulators=True` keeps the old sums).

### 0.21: pressure survey

`pressure_survey`: resistance and friction factor of each airway from measured pressure
drops (saved or measured airflow), compared with the model and optionally written to a copy
as custom resistances. No Ventsim check yet.

### 0.22: climate, dust, vehicles, survey files, regulators

`seasonal_climate` (month by month underground climate, rock heat responding),
`dust_spread` (steady dust with settling by particle size), `activity_track` (vehicle heat
and exhaust spread along a route), `goal_seek_target` (fan speed, resistance, heat or
cooling for airflow, temperature or gas targets), `ventlog_import` (VentLOG .vlg survey
files, optional access-parser), `regulator_curve` (airflow against regulator opening).
No Ventsim check yet.

### 0.23: rock heat and solver speed

`rock_heat` (sensible and latent rock heat, wet rock by the Lewis relation, rock age;
not yet coupled into `simulate_heat`). Solver about 6x faster on large models (#31).

### 0.24: growing fire

`fire_growth`: heat release alpha t^2 capped by oxygen, buoyancy and hot-air throttling
re-solved at each step, timeline and reversals (#35, quasi-steady; heat travel time open).

0.24.1: `heat_coupled` settles where it kept swinging (nearly still deep airways, two-step
oscillation); Fire and Fire2 examples from about 110 unsettled airways to none.

### 0.25: refuge placement

`place_refuges`: fewest new refuge stations (greedy cover) so every airway, or the working
places, is within a walking distance of a refuge or the surface.

### 0.26: diesel gases

`diesel_gases`: CO, CO2, NO, NO2 (ppm) and O2 use (%) from the diesel engines with
Ventsim's default emission factors, mixed along the airflow and checked against exposure
limits (#94).

### 0.27: contaminant source finding

`contaminant_source`: from gas readings (and clean readings) the airways that can explain
them, the release each needs and how well one release fits all readings (#95).

### 0.28: refuge capacity

`refuge_capacity`: crew numbers against refuge seats and supply duration, overflow to the
next nearest place with room (part of #103; exposure along the route still open).

### 0.29: exposure on the escape route

`escape_exposure`: gas breathed on the shortest escape route while it spreads: peak,
15-minute average against STEL, ppm.min dose, CO FED, self-rescuer duration (rest of #103).

### 0.30: life-of-mine stages

`stage_compare`: every stage solved from its inputs; intake, fan duty on the curve, fan
power and yearly cost, stages short of the required airflow, reversals between stages (#102).

### Backlog

| Issue | Task | Area |
|---|---|---|
| #30 | Couple natural ventilation with the heat solution (done in 0.16.0, `heat_airflow_coupled`) | solver |
| #31 | Speed up the solver on large models (0.23: per-airway fan solve by safeguarded Newton, about 6x faster on the examples) | solver |
| #35 | Transient fire: heat release, throttling, flow reversal (after #34) (steady simplification `fire_scenario` in 0.16; growth, oxygen limit and throttling as quasi-steady steps in `fire_growth`; heat travel time open) | heat & gas |
| #36 | Rock heat: wet rock and rock age (`rock_heat` in 0.23: wet wall by the Lewis relation, rock age in the conduction film; not yet coupled into `simulate_heat`) | heat & gas |
| #37 | `shortest_path`: horizontal, duct-free, follow-airflow modes (done in 0.16.0) | tools |
| #38 | `goal_seek`: resistance / regulator, velocity / pressure (done: resistance mode with airflow, velocity and pressure targets) | tools |
| #39 | `sensitivity`: heat mode (done in 0.16.0) | tools |
| #40 | `radon_steady`: progeny and dose units (done in 0.17.0: air age, F, WL, WLM, mSv/year) | tools |
| #41 | Import airways from DXF (done in 0.16.0) | tools |
| #42 | Compare survey measurements (VentLOG / CSV) with the model (done in 0.15) | tools |
| #43 | Airway size economics (NPV) (done in 0.15) | tools |

Not planned: Ventsim's 3D drawing interface, menus and toolbars. An MCP server works on the
model file; drawing stays in Ventsim or CAD (`export_dxf`, `render_network`).

## Labels

| Label | Meaning |
|---|---|
| `good first issue` | Self-contained, no Ventsim licence needed, clear test |
| `help wanted` | We would especially like outside help |
| `needs-ventsim` | Checking the result needs a licensed Ventsim DESIGN |
| `area: solver` | Airflow network solver |
| `area: heat & gas` | Heat, moisture, gas, DPM, radon, fire |
| `area: tools` | MCP tools and analysis features |
| `area: validation` | Comparison against Ventsim results |
| `area: file format` | `.vsm` parsing and writing |
| `area: docs & infra` | Documentation, CI, packaging |

## How work flows

```
issue (agree on the approach)
  -> branch from main
  -> code + test in tests/ (synthetic .vsm)
  -> pytest, and bench/fit.py before/after for solver changes
  -> pull request (template), CI green
  -> review, squash merge
  -> a maintainer bumps the version and creates a GitHub release
     (publish.yml sends it to PyPI and the MCP registry)
```

### Contributing without code

If you have a Ventsim licence you can move the project forward without writing Python:
take a `needs-ventsim` issue, make the copy with the tool it names, re-simulate it in Ventsim,
and post the numbers with the "Validation result" issue form. That is the most useful
contribution right now.
