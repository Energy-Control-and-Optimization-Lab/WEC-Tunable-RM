# Time-domain model (WEC-Sim)

WEC-Sim simulations of the BE-WEC in regular waves, with the frequencies and measured wave heights of the tank tests and the PTO damping identified in the bench tests.

## Structure

```
wecsim/
├── WECSim_OC/                 Open circuit
│   ├── Import_OC.m            Post-processing of the five runs
│   ├── OC_w24_h012/           One folder per run (w = 10·ω [rad/s], h = H [m])
│   ├── OC_w28_h013/
│   ├── OC_w32_h006/
│   ├── OC_w36_h012/
│   └── OC_w40_h009/
├── WECSim_R1/                 Load resistance R = 1 Ω
│   ├── Import_R1.m
│   ├── R1_w24_h011/
│   ├── R1_w28_h024/
│   ├── R1_w32_h012/
│   ├── R1_w36_h019/
│   └── R1_w40_h015/
```

Each run folder contains:

| File | Description |
|---|---|
| `wecSimInputFile.m` | Simulation, wave, body, and PTO definition |
| `ECO_RM_WEC_SD.slx` | Simulink model (two bodies, a translational PTO, and a constraint) |
| `userDefinedFunctions.m` | WEC-Sim post-processing hook |
| `geometry/float.stl`, `geometry/spar.stl` | Body geometries |
| `hydroData/ECO_RM_WEC.nc` | Capytaine results |
| `hydroData/ECO_RM_WEC.h5` | BEMIO hydrodynamic database used by WEC-Sim |
| `hydroData/rm3_stl.py`, `hydroData/call_capytaine_stl.py` | Scripts that generate `ECO_RM_WEC.nc` with Capytaine |
| `hydroData/bemio.m` | Script that converts `ECO_RM_WEC.nc` into `ECO_RM_WEC.h5` |

The `hydroData/`, `geometry/`, and Simulink model are identical in all runs. They are repeated so that each run can be executed directly from its own folder.

## Running the simulations

Requires MATLAB, Simulink, Simscape Multibody, and [WEC-Sim](https://github.com/WEC-Sim/WEC-Sim).

1. Open a run folder in MATLAB (e.g., `WECSim_OC/OC_w24_h012/`) and run `wecSim`. Repeat for the five runs of each case.
2. Run `Import_OC.m` (or `Import_R1.m`) from the case folder. It reads the five `output/` folders and writes `WECSIM_values_OC.mat` (or `WECSIM_values_R1.mat`) in the same folder, with the relative motion RAO, the mechanical power, and the load power, P_load = η_PTO · P_mech. These files are read by `analysis/tank/fig_tank.py` to produce Figs. 7 and 8.

## Configuration used in the paper

| Parameter | Value |
|---|---|
| Simulation time | 120 s |
| Ramp time | 30 s |
| Time step | 0.25 ms |
| Waves | Regular, ω = 2.4–4.0 rad/s, measured H of each tank test |
| Viscous damping | B_v^buoy = 0, B_v^spar = 257.64 kg/s (heave) |
| PTO stiffness | 0 |
| PTO damping, open circuit | 48.6, 44.7, 38.3, 31.3, 27.3 kg/s |
| PTO damping, R = 1 Ω | 68.5, 62.8, 56.7, 50.5, 46.9 kg/s |
| PTO efficiency, R = 1 Ω | 0.138, 0.137, 0.154, 0.181, 0.199 (applied in `Import_R1.m`) |
| BEM water depth | 2.4 m |
| BEM frequencies | 0.05–12.0 rad/s |
