# Validation

What each experimental tool has been checked against, in one place. Two kinds of check
are kept apart:

- **Ventsim re-run**: a copy written by this server was opened in Ventsim DESIGN 6.0.5 and
  re-simulated there, or two Ventsim-solved files are compared. Only these are accuracy
  figures.
- **Reading check**: an unchanged model is reproduced from its own saved state. That shows
  the file was read correctly; it says nothing about predictions for changes.
- **Hand check**: unit tests against exact calculations on small synthetic networks.

Numbers come from the 20 example models shipped with Ventsim DESIGN 6 (not in this
repository). New results: use the "Validation result" issue form.

## Airflow

| Tool | Check | Kind | Result |
|---|---|---|---|
| `what_if` | Fire -> Fire2 (two resistances changed), `bench/predict.py` | Ventsim pair | 0.03 % of total flow; 96.7 % of the change reproduced. One data point |
| `what_if` | Fire, fan 6 at 75 % | Ventsim re-run | airflow within 0.32 % (sum of abs. differences / total) |
| `what_if(compressible=True)` | Tutorial2 copy re-simulated compressible | Ventsim re-run | 0.5 % mean, 1.0 % worst airway (4.2 % / 6.9 % without) |
| `what_if` | unchanged models, `bench/fit.py` | reading | < 0.01 % on 17 of 20, at most 0.06 % (diamondmine) |
| `simulate_airflow` | unchanged models from inputs only | reading | 0 - 1.2 % on 8 models, 2 - 4 % on 4, 6 - 28 % on heat-driven ones without NVP |
| `energy_report`, fan power | Fire, three fans at 80 / 75 / 75 % | Ventsim re-run | 54.31 kW against 54.25 kW |
| `fan_duty_check` | saved duty pressure | reading | ~0.7 % median gap (issue #29) |

## Heat, gas and routes

| Tool | Check | Kind | Result |
|---|---|---|---|
| `simulate_heat` | unchanged heat examples | reading | mean 0.03 - 0.36 K dry bulb; Fire airways 1.1 K |
| `simulate_heat(rock_temp=...)` | none yet | - | issue #25 |
| `contaminant_arrival` | Tutorial1 saved Spread Time | reading | 131 / 131 airways within 0.1 % |
| `contaminant_spread`, `radon_steady`, `diesel_exhaust`, `diesel_gases`, `contaminant_source` | mixing at junctions | hand | exact |
| `contaminant_transient` | Tutorial1, release in airway 1, plug flow | against `contaminant_arrival` | half-concentration front of 130 airways at the arrival time plus half the source airway's travel time (release spread along it), within 5 s at the 95th percentile |
| `contaminant_transient` | steady limit G/Q, junction mixing | hand | within 0.1 % |
| `heat_airflow_coupled` | unchanged models (Fire, InclinedHeatMine, Natural Ventilation Effects) | reading | reproduces the frozen-NVP airflow (<= 0.0001 m3/s) |
| `heat_airflow_coupled` | saved NVP against g dz (rho - rho_ref) | reading | fits with one reference density per model (CoalMine mean residual 0.1 Pa); only the change is applied. Not yet compared with a Ventsim heat re-run; weak-flow airways can keep swinging and are reported |
| `escape_routes` | saved route flags | reading | 3262 / 3262 |

## Tools without a Ventsim counterpart check

`goal_seek`, `goal_seek_regulator`, `size_regulator`, `optimize_fans_tool` and
`sensitivity` use the `what_if` solver, `cooling_required` the `simulate_heat` network, so they inherit its accuracy. `compare_survey`,
`airway_size_economics`, `duct_leakage`, `fan_upgrade_npv` and `heat_stress` (TWL approximation, not compared with published TWL tables) are plain calculations
checked by hand in `tests/`.

## Planning and emergency tools (0.18)

| Tool | Check | Kind | Result |
|---|---|---|---|
| `escape_under_smoke` | synthetic two-shaft mine: smoke from one intake drive diverts the stope's escape to the refuge, late alarm traps it | hand | as constructed |
| `fan_failure_matrix`, `stopping_leakage` | what_if solver | inherits `what_if` | - |
| `calibrate_airflow(measured_pressure)` | resistance doubled in the solver, recovered from one pressure reading | hand | factor 2.000 |
| `airflow_requirement`, `methane_check` | closed-form criteria, junction mixing | hand | exact |
| `vod_schedule` | `optimize_fans_tool` per period | inherits it | - |

None of these has been compared with Ventsim (or VentFIRE for smoke) yet.

## Written copies

Copies with custom resistance, friction factor, length, Pathways, merged duplicates and
fan speed are prepared but not all re-simulated in Ventsim yet (issue #26). Ventsim drops an
AUTO resistance and a length that disagrees with the coordinates; the server writes custom
values instead (see README, "Checked in Ventsim").

## Continuous checks

CI runs `ruff` (errors and pyflakes), the unit tests on Python 3.10 and 3.12, and
`bench/synthetic.py`: a generated grid of airways, solved and re-solved, with a mass-balance
assertion and a time limit. It needs no Ventsim files.
