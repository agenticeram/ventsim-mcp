# Example prompts

One prompt per tool, as you would type it to an assistant that has ventsim-mcp connected.
Paths and Unique Nos are placeholders; replace them with your own. Tools marked
experimental in the README return a `note` that says what they leave out.

## Reading the model

| Tool | Prompt |
|---|---|
| `model_summary` | "Summarise `C:/mines/north.vsm`: airways, fans, total length, Ventsim version." |
| `list_airways` | "List the 20 airways with the highest velocity in north.vsm, in imperial units." |
| `get_airway` | "Show every field of airway 412 in north.vsm." |
| `list_fans` | "Which fans are in north.vsm and what curves do they use?" |
| `list_stages` | "Which stages does north.vsm have, and which one was simulated?" |
| `stage_compare` | "Run every stage of north.vsm; which stage needs more than 250 m3/s and does the fan keep up?" |
| `hvac_layout` | "Read the rooms and doors of HVACDemo.vsm." |
| `export_csv` | "Export the airway table of north.vsm to CSV." |
| `compare_models` | "What changed between north.vsm and north_v2.vsm?" |

## Checks

| Tool | Prompt |
|---|---|
| `check_flow_balance` | "Are there junctions in north.vsm where airflow does not balance?" |
| `velocity_check` | "Which airways are above 6 m/s or below 0.3 m/s?" |
| `fan_summary` | "Total fan power and airflow by fan model." |
| `fan_duty_check` | "Are any fans running near stall or off their curve?" |
| `model_check` | "Run Ventsim's model warnings: duplicates, loose ends, blocked fans." |
| `fix_model` | "Write a fixed copy of north.vsm with the safe fixes applied." |
| `activity_track` | "Three 400 kW trucks make 4 trips an hour up the decline 9-11-12-13. How much hotter does it get, and is there enough air?" |
| `compliance_check` | "Check minimum and maximum velocities and airflow per diesel kW." |
| `place_refuges` | "Where do refuge bays have to go so nobody walks more than 750 m to one or to the surface?" |
| `refuge_capacity` | "12 people in airway 455 and 8 in 470: do refuges 691 (16 seats, 36 h) hold them, and who has to walk on?" |
| `recirculation_check` | "Is any air recirculating through a fan in north.vsm?" |
| `compare_survey` | "Compare the readings in `survey_march.csv` with the model and flag anything more than 10 % off." |

## Airflow

| Tool | Prompt |
|---|---|
| `what_if` | "If airway 230 is closed and fan 12 runs at 85 %, how does the airflow change?" |
| `simulate_airflow` | "Simulate north.vsm from its inputs (no saved results) and compare." |
| `regulator_curve` | "A 3 x 4 m sliding door in 9: how far open for 90 m3/s, and what does each 10 % step give?" |
| `trace_airflow` | "Where does the air entering at airway 1 go?" |
| `size_regulator` | "Size a regulator in airway 305 so it carries 25 m3/s." |
| `goal_seek` | "What speed must fan 12 run at to give 40 m3/s in airway 518?" |
| `goal_seek_regulator` | "What regulator in 305 gives 1.5 m/s in airway 518?" / "...a 300 Pa drop across 305?" |
| `optimize_fans_tool` | "Find fan speeds that meet the required airflows with the least power." |
| `calibrate_airflow` | "Fit resistances so the model matches these readings: 101 = 42, 230 = 18 m3/s, and 180 Pa across 305." |
| `pressure_survey` | "Hose readings: 74 Pa across 9 and 31 Pa across 12 at 48 m3/s. What k factors, and which airways are off the model?" |
| `sensitivity` | "How sensitive is the airflow in 518 to +/- 10 % on all resistances?" |
| `fan_select` | "Pick a fan from the library for 120 m3/s at 2.5 kPa." |
| `energy_report` | "Yearly fan energy and cost at 0.12 per kWh." |
| `write_results` | "Write the what_if result with fan 12 at 85 % into a copy Ventsim can open." |

## Heat, gas and fire

| Tool | Prompt |
|---|---|
| `simulate_heat` | "Add a 400 kW diesel fleet in airway 610: how hot does the stope get?" |
| `seasonal_climate` | "Summer 32/24, winter 2/0 at the surface: which months go over 28 C wet bulb, and where?" |
| `rock_heat` | "How much heat does the rock give at 1, 5 and 20 years, and how much of it is moisture?" |
| `heat_stress` | "Where is the Thermal Work Limit below 140 W/m2, and the WBGT above 28 C?" |
| `cooling_required` | "How much cooling in airway 600 keeps the wet bulb leaving 610 and 611 below 27 C?" |
| `heat_sensitivity` | "How much does the wet bulb in the 20 hottest airways vary with +/- 20 % heat?" |
| `heat_airflow_coupled` | "With a 3 MW heater in the intake shaft, how does natural ventilation change the airflow?" |
| `fire_scenario` | "A 5 MW fire in airway 455 producing 0.3 m3/s of CO: which airways reverse and when is 25 ppm CO reached at the refuge?" |
| `contaminant_spread` | "0.02 m3/s of methane in airway 77: steady concentration downstream." |
| `contaminant_source` | "CO reads 12 ppm in 2105 and 4 ppm in 2230, 0 in 1880: where is it coming from?" |
| `contaminant_arrival` | "How long does smoke from airway 455 take to reach every airway?" |
| `contaminant_transient` | "Release 0.05 m3/s CO in 455 for 10 minutes: peak and clearing time at 610." |
| `blast_clearance` | "After blasting 400 kg at faces 610 and 611 (0.04 m3 CO/kg), when can we re-enter?" |
| `fire_growth` | "A fast-growing 20 MW truck fire in 765: when does the air reverse anywhere, and is it oxygen-limited?" |
| `diesel_exhaust` | "DPM concentration from the model's diesel engines at 0.1 g/kWh." |
| `diesel_gases` | "CO and NO2 from the loaders at 60 % load: where are we over the limits?" |
| `goal_seek_target` | "How much cooling in the decline (9) brings the wet bulb leaving 13 down to 28 C?" |
| `radon_steady` | "Radon from 0.5 Bq/s/m2 exhalation in the ore drives 300-320." |
| `methane_check` | "Longwall face 77 emits 0.4 m3/s of methane and the return 80 another 0.1: where are we over 1 %, and is there a layering risk?" |

## Escape and routes

| Tool | Prompt |
|---|---|
| `escape_routes` | "Escape route length and time from every workplace to the nearest refuge or exit." |
| `escape_under_smoke` | "A 10 MW truck fire in airway 455 making 0.3 m3/s of CO: with 2 minutes to raise the alarm, who can still reach a refuge or the surface, and whose route changes?" |
| `escape_exposure` | "A fire in airway 455 makes 0.3 m3/s of CO: walking their normal escape route after a 2-minute alarm, who goes over 100 ppm STEL or FED 0.3, and does a 30-minute self-rescuer cover them?" |
| `fan_failure_matrix` | "If any one main fan trips, which stopes fall below their required airflow? Check pairs too." |
| `shortest_path` | "Shortest horizontal route from airway 610 to 12, leaving out ducts under 2 m2." |
| `critical_path` | "Which route sets the main fan pressure, and how much regulator pressure can the east drive take?" |
| `regulator_balance` | "Set 20 m3/s in stope 412 and 15 in 418: what regulators, and what do the fans do?" |
| `air_age` | "Where is the air older than 30 minutes, and how old is the air leaving the mine?" |
| `system_curve` | "How do airflow, pressure and air power of fan 227 change between 60 and 120 % speed?" |

## Design and economics

| Tool | Prompt |
|---|---|
| `edit_airways` | "In a copy, make airway 230 6 m x 5 m and set its friction factor to 0.010." / "...add a 2.5 Ns2/m8 regulator to 305 and put two Test Fans in airway 12." |
| `add_airways` | "Add a 300 m drive from the end of 518 to (1200, 850, -420) like airway 518." |
| `import_dxf` | "Add the airways on layer NEW_DEV of `plan.dxf` to a copy, sized like airway 518." |
| `export_dxf` | "Export the airways of north.vsm to DXF for AutoCAD." |
| `dust_spread` | "The crusher at 214 makes 300 mg/s of dust, 40 % under 4 um. Where is respirable dust over 3 mg/m3?" |
| `render_network` | "Draw a plan of the network coloured by airflow." |
| `ventlog_import` | "Load last month's VentLOG survey and tell me which stations disagree with the model." |
| `airway_size_economics` | "Economic size of a 1.2 km drive carrying 150 m3/s, widths 4-8 m, 80 per m3." |
| `duct_leakage` | "800 m of 0.9 m duct, 0.08 m3/s leakage per 100 m at 1 kPa: fan airflow for 10 m3/s at the face." |
| `fan_upgrade_npv` | "NPV of replacing a 450 kW fan with a 380 kW one over 8 years at 10 %." |
| `airflow_requirement` | "Stope 610: two 350 kW loaders at 80 %, 6 people, 300 kg blasts in a 1500 m3 heading with 30 min re-entry. Does it get enough air?" |
| `vod_schedule` | "Production 5000 h/year needs 610 = 60 m3/s, nights 3000 h need 25: fan speeds per period and the yearly saving at 0.10 per kWh." |
| `stopping_leakage` | "If the stoppings are only average quality, how much air short-circuits and what does stope 610 lose?" |
| `ventilation_report` | "Write an HTML ventilation report of north.vsm at 0.12 per kWh." |
