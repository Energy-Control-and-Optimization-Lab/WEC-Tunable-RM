# Model documentation: governing equations and parameter identification

## Configuration and scope

A prescribed single-frequency sinusoidal translator motion drives a permanent-magnet generator with an electrical resistance and inductance model. The original WEC-Sim/PTO-Sim DDLG subsystem is used with calibrated **effective** electromagnetic parameters. The physical bench hardware is one Arbor Scientific P8-6500 coil (nominal 560 turns; 1.1-ohm winding resistance; 0.013-H inductance) and DY08-N52 magnets. The script assumes a pole-pitch parameter of 0.0531 m, a 0.15-m peak-to-peak stroke, and a purely resistive load. The model uses an equivalent three-phase/d–q representation although the experimental generator has a single physical coil; three-phase individual voltages must not be interpreted as three real physical coils.

## Governing relationships

With relative translator velocity `v_rel`, angular electrical speed `omega_e=(pi/tau_p)*v_rel`, winding resistance `R_s`, load `R_L`, and `K_f=(pi/tau_p)*lambda_fd`, the reduced current equations are

```text
d(i_d)/dt = -(R_s+R_L)/L_s * i_d + omega_e*i_q
d(i_q)/dt = -(R_s+R_L)/L_s * i_q - omega_e*i_d - (K_f/L_s)*v_rel
F_DDLG   = K_f*i_q - B_fric*v_rel
```

Sign conventions in the actual Simulink input are `ptoSim.directLinearGenerator.Rload = -Rload` and `Bfric=-B_fric`. Absorbed mechanical power is `P_mech(t)=-F_DDLG(t)*v_rel(t)`. Electrical load dissipation and winding copper dissipation are calculated from the logged three-phase-equivalent currents:

```text
P_res(t)  = R_L * (i_a(t)^2+i_b(t)^2+i_c(t)^2)
P_coil(t) = R_s * (i_a(t)^2+i_b(t)^2+i_c(t)^2)
P_loss(t) = B_fric * v_rel(t)^2
eta_gen   = mean(P_res)/mean(P_mech) * 100 [%]
B_PTO     = mean(P_mech)/mean(v_rel^2)
B_PTOel   = (mean(P_res)+mean(P_coil))/mean(v_rel^2)
```

For an approximately periodic steady-state averaging window, the expected energy balance is `mean(P_mech) ≈ mean(P_res)+mean(P_coil)+mean(P_loss)`. Small deviations may arise from finite-window magnetic energy changes and numerical processing. This is an internal energy-balance check, not physical validation.

## Experimental parameter identification

The November 24, 2026 tests imposed a 0.075-m displacement amplitude at seven angular frequencies (`1.6,2.0,2.4,2.8,3.2,3.6,4.0 rad/s`) over loads spanning 1–470 ohms. Load and coil power are reported in Appendix B, Table 2; open-circuit mechanical losses in Table 3. For low-load conditions 1, 2.2, 3.3, 4.7 and 10 ohms, the equivalent quasi-static `K_f` at each load is inferred from

```text
<v_rel^2> = (A*omega)^2/2,  A = 0.075 m
B_el = (mean(P_res)+mean(P_coil))/<v_rel^2>
K_f,eff = sqrt(B_el*(R_s+R_L))
```

The active lookup contains the **mean of the inferred load-specific effective constants** at each tested frequency, rounded to four decimal places. The equivalent `B_fric` comes from the independently instrumented open-circuit condition within the same campaign. These are **frequency-dependent effective model parameters**, not proof that intrinsic physical magnetic flux linkage or friction coefficient varies with wave frequency. Values between the seven nodes use *piecewise-linear interpolation*; `omega` outside 1.6–4.0 rad/s causes an error.

The reference `B_PTO_ref` is the experimental total PTO damping at `R_L=2.2 ohms`; it is for checking simulations at that load, not part of the force law. The model calculates the actual mechanical and electrical damping from force and current dynamics.

## Simulation and logging

- `DDLG_BenchTest_Input.m` sets nominal parameters and the default bench condition.
- `DDLG_run_case(Rload,omega)` reruns the input script, **then reselects the calibration using the requested omega** (important: the default input is not the run condition). It updates `ptoSim` and uses `Simulink.SimulationInput` with the model.
- Logged signals: `vel_sim`, `force_sim`, `Vabc_sim`, `Iabc_sim`. The run function interpolates logged force/currents onto the velocity time vector.
- Current `DDLG_run_case.m` uses `t>=2 s` from its 10-second simulation. Change this consistently when matching a different experimental window.
- The 0.15-m peak-to-peak motion is *prescribed* in the bench model, not a hydrodynamically coupled WEC response.

## Model limitations

1. The calibration and model-evaluation campaign overlap; held-out experimental validation remains to be done.
2. Linear interpolation between test frequencies assumes smooth effective parameter variation. Irregular-wave/spectral operation is not implemented.
3. Residual loss damping lumps multiple physical mechanisms together.
4. Generator input uses a simplified power-equivalent electrical representation; no external rectifier/inverter/battery-conversion model is included.
5. Coil/magnet geometry estimates in the input are diagnostic references, not the active force calibration.
6. Source includes legacy scripts that must not be treated as new-calibration evaluation code (see README).

## Source documents

- `References/Bench_testing_report.pdf` — Matamala-Carvajal and Achong, bench tests conducted Nov 24, 2026, issued Nov 25, 2026; see Secs. 1, 4, App. B.
- `References/Complete_Electromechanical_Coupling_of_the_WEC_DDLG_System(draft 1).pdf` — derivation of coupled electromagnetic, load and energy-balance equations. It predates the current calibrated parameters; its numerical example is not the new model calibration.
