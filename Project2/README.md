# MAE 451 Project 2 — one report run

Keep your existing **Project2.csm**. Extract the Python files into that same
folder, replacing the previous versions. Use the ESP Python environment you
already configured.

Run:

```bash
python Project2.py
```

Then open **results/submission/REPORT.html**. It is a standalone draft analysis
report with embedded figures. No JSON input editing or sequence of analysis
modes is required.

The run does the following automatically:

1. Imports ESP geometry and closes aircraft weight/fuel using the 2DOF mission.
2. Repairs modeled runway/dash/fuel constraint violations within the sizing bounds.
3. Runs wing-area, aspect-ratio and real airfoil-geometry trades, re-closing each
   distinct candidate. Selects the lowest closed gross weight among feasible
   candidates encountered in the sequential studies.
4. Writes report figures, tables, the selected geometry and the analysis narrative.

**Expect several minutes for the complete run.** Each trade flies the mission;
this is more work than a single closure. Progress is printed per candidate and
iteration. Existing wing tables and completed candidates are reused.

## Outputs you actually need

All are in **results/submission/**:

- **REPORT.html** — draft report with embedded figures; open in a browser.
- **REPORT.md** — editable text version of the same report.
- **analysis_figures.pdf** — consolidated figures for your written submission.
- Individual PNGs — concept and internal arrangement, mission, trim moment,
  weights, CG loading, nonlinear aero, drag components, performance, turn radius,
  V-n, landing gear, trades, wing loads and wing-box arrangement.
- CSV tables — weights, loading cases, mission, performance, trim/drag, trades,
  gear and structural sizing. Invalid points/candidates remain labeled.
- **selected_design.csm** — selected geometry copied from your source CSM with
  updated design parameters. The source CSM is not overwritten.
- **selected_inputs.py** — selected geometry/weight/engine inputs as ordinary
  Python assignments if you later want to freeze that candidate.
- **report_results.json** — complete numerical output for record keeping only.
- **runtime_summary.txt** — actual computer execution time.

Review actual requirement failures and model limitations before incorporating
results into the final submission. The report does not claim global optimality,
certified CG limits, a complete structural substantiation, or stock-Cherokee
performance validation. You can replace the schematic external figure with a
rendering of selected_design.csm in ESP.

## Inputs and code structure

Edit ordinary Python inputs near the top of **Project2.py**. REPORT_INPUTS has
trade values, the objective and preliminary material/wing-box assumptions.
DESIGN_INPUTS, WEIGHT_INPUTS, AERO_INPUTS and PROPULSION_INPUTS retain their roles.
There is no need to edit output JSON.

- Project2.py — inputs, ESP import, run entry point.
- project2_models.py — weights, nonlinear finite-wing aero, trim and propulsion.
- project2_mission.py — 2DOF mission, weight closure and bounded sizing.
- project2_report.py — studies, performance/gear/structure calculations and figures.
- project2_validation.py — optional comparison utility retained for compatibility;
  it is not part of the required report workflow.

Confidence is **advisory in the report workflow**: its value and context remain
in the report. It is not a project requirement or percentage accuracy. Actual
failed mission integration, invalid aerodynamic queries and unmet performance
constraints are not waived. The original raw threshold is not lowered.

The concept uses preliminary component drag and a generic constant-speed
propeller. The optimistic modeled speed relative to a stock Cherokee is explicitly
reported as a limitation; the code does not tune drag to force a handbook match.

Matplotlib is now listed in requirements.txt for the report plots. If it is
already installed, no reinstall is needed. Otherwise use the same ESP Python:

```bash
python -m pip install -r requirements.txt
```

For software checks only, `python Project2.py --demo` uses synthetic airfoil data;
its report and figures are marked **not aircraft results**. The supplied tests
can be run with `python -m unittest discover -s tests`.
