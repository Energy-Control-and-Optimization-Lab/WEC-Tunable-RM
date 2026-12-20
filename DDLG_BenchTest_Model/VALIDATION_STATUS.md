# Calibration and validation status

## Status: calibrated and benchmarked; independent validation pending

The active frequency-dependent effective parameters were inferred from the November 24, 2026 bench campaign. That same campaign's summary table is used for illustrative power comparisons. Consequently, close agreement is an **in-sample calibration fit** and does not by itself demonstrate performance on unseen motion conditions.

## One checked operating point

| Quantity | November 24 test | Simulink (`omega=4 rad/s`, `Rload=1 ohm`) |
|---|---:|---:|
| Mean mechanical absorbed power (W) | 2.1100 | 2.0602 |
| Mean external load power (W) | 0.4197 | 0.4024 |
| Mean coil copper loss (W) | 0.46165 | 0.4426 |
| Equivalent residual loss (W) | ~1.23 (open circuit) | 1.2149 |
| Mechanical-to-load efficiency (%) | 19.9 | 19.53 |

Simulated power balance: `0.4024 + 0.4426 + 1.2149 = 2.0599 W` versus `2.0602 W` absorbed, a roughly 0.0003-W rounding residual. The residual term is parameterized by frequency, based on measured open-circuit losses, rather than measured under every loaded condition.

## What should be validated next

- Reproduce the seven-frequency, nine-load comparison with the **new campaign’s** actual processed dataset (not in supplied archive).
- Separate calibration conditions from held-out operating conditions.
- Verify repeatability, uncertainty, and correct external load-power/phase-transform scaling.
- Test whether equivalent parameters remain appropriate when translator motion differs from the 0.075-m bench amplitude, and in the full two-body WEC.
- Test high-resistance behavior and possible frequency extrapolation only with newly justified calibration.

The model has not been executed inside this prepared GitHub package environment; run `quickstart` in the research MATLAB installation before calling the published package reproducible.
