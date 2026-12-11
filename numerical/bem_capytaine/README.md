# Frequency-domain model (Capytaine BEM)

Hydrodynamic coefficients of the BE-WEC computed with Capytaine, and frequency-domain relative motion RAO and power using the PTO damping and efficiency identified in the bench tests.

## Structure

```
bem_capytaine/
├── St1_Values.py            1. Geometry definition (D1–D5)
├── St2_Hydro.py             2. Mesh generation and BEM analysis (Capytaine)
├── St3_RAO_Power_Bench.py   3. RAO and power with the bench-identified PTO damping and efficiency
└── EcoFunctions/            Functions used by the scripts
    ├── Eco_StlRev.py        Revolution-solid STL generation from a 2D profile
    ├── Eco_Cap2B.py         Two-body Capytaine analysis (A, B, Fe, M, C), finite depth
    ├── Eco_Cap1B.py         Single-body Capytaine analysis
    ├── Eco_RAO.py           Heave RAOs of the 2x2 system without PTO
    ├── Eco_Power.py         Heave RAOs and power with a constant PTO damping
    └── Eco_DOE.py           Design of experiments generator (not used in this paper)
```

## Workflow

Run the scripts in order from this folder. All outputs, including the meshes, the hydrodynamic database, and the results, are written to `EcoData/`.

```bash
cd numerical/bem_capytaine
python St1_Values.py           # -> EcoData/St1_Experiments/Experiments.pkl
python St2_Hydro.py            # -> EcoData/St2_EcoBatch/Exp_001/geometry/ (meshes)
                               #    EcoData/St2_EcoBatch/Exp_001/hydroData/ (A, B, Fe, M, C)
python St3_RAO_Power_Bench.py  # -> EcoData/St3_RAO_Power_Bench/Exp_001/Exp_001_RAO_Power_Bench_summary.mat
```

The last file is read by `analysis/tank/fig_tank.py` to produce Figs. 7 and 8.

## Configuration used in the paper

| Parameter | Value | Script |
|---|---|---|
| Geometry [D1, D2, D3, D4, D5] | [0.7 m, 0.1 m, 0°, 1.3 m, 1.0 m] | `St1_Values.py` |
| Fixed parameters F1–F4 | 0.2, 0.04, 0.15, 0.4 m | `St2_Hydro.py` |
| Water depth | 2.4 m (`SEA_BOTTOM = -2.4`) | `St2_Hydro.py` |
| Frequencies | 0.5–8.0 rad/s, Δω = 0.1 rad/s | `St2_Hydro.py` |
| Degrees of freedom retained | Heave of the buoy and the spar-plate (2x2 system) | `St3_RAO_Power_Bench.py` |
| Viscous damping | B_v^buoy = 0, B_v^spar = 258 kg/s | `St3_RAO_Power_Bench.py` |
| PTO damping, open circuit | 48.6, 44.7, 38.3, 31.3, 27.3 kg/s at ω = 2.4–4.0 rad/s | `St3_RAO_Power_Bench.py` |
| PTO damping, R = 1 Ω | 68.5, 62.8, 56.7, 50.5, 46.9 kg/s | `St3_RAO_Power_Bench.py` |
| PTO efficiency, R = 1 Ω | 0.138, 0.137, 0.154, 0.181, 0.199 | `St3_RAO_Power_Bench.py` |

The bench values are interpolated linearly between 2.4 and 4.0 rad/s and held constant outside that range.

## Requirements

```bash
pip install capytaine xarray netCDF4 h5netcdf
```
