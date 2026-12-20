# Experimentally Calibrated DDLG Bench-Test Model

**MATLAB/Simulink model of a permanent-magnet direct-drive linear generator (DDLG)** for the laboratory-scale two-body Blue Economy Wave Energy Converter (BE-WEC) research program.

**Project status:** Experimentally **calibrated and benchmarked** against the November 2026 bench campaign; **not independently validated** with held-out experiments. The new calibration was inferred from the same test campaign used for comparisons.

## What it predicts

For a prescribed sinusoidal translator motion and external resistive load, the model simulates generator force, three-phase-equivalent electrical currents and voltages, mean absorbed mechanical power, electrical power delivered to the load, winding copper dissipation, equivalent residual/mechanical losses, efficiency, and PTO damping.

## Quick start

1. Install MATLAB and Simulink, and add a compatible WEC-Sim/PTO-Sim installation to the MATLAB path (`ptoSimClass` is required). The original environment used WEC-Sim 6.0.
2. From MATLAB, change the current folder to the **root of this project** (where `DDLG_BenchTest.slx` resides).
3. Run `quickstart`, or:

   ```matlab
   result = DDLG_run_case(1,4);  % Rload [Ohm], omega [rad/s]
   disp(result(:,{'P_mech','P_res','P_coil','P_loss','Eta_gen_pct'}));
   ```

4. To see the frequency lookup table at 0.2-rad/s increments, run `print_calibration_table`.

The calibration currently accepts **1.6–4.0 rad/s**, including intermediate frequencies via piecewise-linear interpolation. It intentionally rejects extrapolation. The mechanical stroke is **0.15 m peak-to-peak** (amplitude 0.075 m) in the current bench setup. The default case in `DDLG_BenchTest_Input.m` is 4 rad/s and 1 ohm.

## Main files

| File | Purpose |
|---|---|
| `DDLG_BenchTest.slx` | Standalone Simulink electromechanical generator and prescribed-motion test. |
| `DDLG_BenchTest_Input.m` | Base physical parameters, default operating condition, Simulink `ptoSim` parameters. |
| `DDLG_get_calibration.m` | Frequency-to-`K_f`, equivalent `B_fric`, and 2.2-ohm reference PTO damping lookup. |
| `DDLG_run_case.m` | Runs a specific `(Rload, omega)` pair and returns one-row results with power/efficiency/damping metrics. |
| `DDLG_BenchTest_Analysis.m` | Manual analysis of logged workspace signals after a stand-alone simulation; contains old illustrative experimental comparisons. |
| `quickstart.m` | Reproducible example using the active lookup. |
| `print_calibration_table.m` | Displays the 13-point interpolated calibration summary. |
| `MODEL_DOCUMENTATION.md` | Model assumptions, governing equations, calibration derivation and sign conventions. |
| `VALIDATION_STATUS.md` | What has and has not been validated, and comparisons for the latest calibration. |
| `References/` | Original technical derivation and November 24 bench-test reports; **confirm publication rights** before pushing to a public branch. |
| `scripts/legacy/`, `data/legacy_2026_11_20/`, `results/legacy/` | Historical November 20 analysis and figures, **not** current-calibration validation. See warnings below. |

## Active calibration

| Angular frequency [rad/s] | Effective `K_f` [N/A] | Equivalent `B_fric` [N s/m] | Observed PTO damping at 2.2 ohm [N s/m] |
|---:|---:|---:|---:|
| 1.6 | 4.7114 | 59.5 | 66.3 |
| 2.0 | 5.4874 | 51.6 | 61.4 |
| 2.4 | 5.9890 | 48.6 | 58.3 |
| 2.8 | 6.1473 | 44.7 | 55.6 |
| 3.2 | 6.1959 | 38.3 | 49.3 |
| 3.6 | 6.2905 | 31.3 | 42.6 |
| 4.0 | 6.3467 | 27.3 | 39.3 |

`K_f` values are **effective quasi-static fits**, averaged over low-load conditions, not direct force-constant measurements. `B_fric` values represent open-circuit equivalent residual-loss damping, not isolated physical friction. `B_PTO_ref` is a measured **reference at 2.2 ohm only**, not a separate damping force imposed on the model.

## Illustrative comparison (in-sample)

For `omega=4 rad/s`, `Rload=1 ohm` (December 2026 run), the model returned: 2.0602 W absorbed mechanical power, 0.4024 W delivered to the load, 0.4426 W coil heat, 1.2149 W residual loss, and 19.53% mechanical-to-load efficiency. The November 24 report gives 2.11 W, 0.4197 W, 0.46165 W, approximately 1.23 W open-circuit residual loss, and 19.9%, respectively. Results are close but are **not an independent validation**, because calibration used the same campaign.

## Historical scripts: important limitations

`scripts/legacy/DDLG_batch_compare.m` still targets the **old** 3.5605–12.566 rad/s campaign and uses a legacy CSV path. **Do not run it with the current 1.6–4.0 lookup**: high-frequency cases are outside the calibrated domain. `scripts/legacy/DDLG_LowFrequency_Predictions.m` includes 5 rad/s and will likewise stop with an out-of-range error. `scripts/legacy/DDLG_Experimental_Parameter_Trends.m` analyses the older experimental CSV, not the latest campaign. `scripts/legacy/DDLG_HighResistance_Sweep.m` is within range at 3.6 rad/s but its labels describe older fixed-parameter assumptions. These scripts are preserved for research provenance, not endorsed as current benchmark scripts.

The original full trial-level **November 24, 2026 dataset was not present in the supplied ZIP**. Appendix B of `References/Bench_testing_report.pdf` has published summary measurements; those summaries were used in the calibration. Historical CSVs are kept under `data/legacy_2026_11_20/`.

## Requirements and publication notes

This model relies on the external WEC-Sim/PTO-Sim `ptoSimClass` library (not bundled). Model compatibility, actual installed dependencies and execution on another machine require MATLAB testing. Before public release, confirm the team's permission to share the two reports and older experimental datasets. No software or data license is claimed in this project.
