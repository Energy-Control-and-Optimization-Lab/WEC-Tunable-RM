# BEM Modeling of a Two-Body Point-Absorber WEC

Frequency-domain hydrodynamic model of a two-body point-absorber wave energy converter (WEC): a floating buoy that slides along a spar fitted with a submerged damping plate. The hydrodynamic coefficients are computed with the BEM solver [Capytaine](https://github.com/capytaine/capytaine), and the heave response and absorbed power are then calculated for a range of PTO damping values.

This repository is a simplified version of the optimization workflow used to determine the WEC geometry. It analyses one or more user-defined geometries in the finite water depth of the UNH wave tank (h = 2.4 [m]).

## Repository structure

```
BEM Modeling/
├── St1_Values.py          # Step 1: define the geometry (D1-D5)
├── St2_Hydro.py           # Step 2: generate meshes and solve the BEM problem
├── St3_RAO_Power.py       # Step 3: compute RAOs and absorbed power
├── EcoFunctions/          # Functions called by the scripts
│   ├── __init__.py
│   ├── Eco_StlRev.py      # Revolution-solid mesh generation (STL)
│   ├── Eco_Cap2B.py       # Two-body Capytaine analysis
│   ├── Eco_Cap1B.py       # Single-body Capytaine analysis (not used by the main scripts)
│   ├── Eco_DOE.py         # Design-of-experiments generator (not used by the main scripts)
│   ├── Eco_RAO.py         # Heave RAOs without PTO
│   └── Eco_Power.py       # Heave RAOs and power with PTO + viscous damping
└── EcoData/               # Results (created when the scripts are run)
```

## Installation

Install Python with [Anaconda](https://www.anaconda.com/) and create a dedicated environment from the Anaconda Prompt:

```bash
conda create -n bem python=3.11
conda activate bem
conda install -c conda-forge capytaine numpy scipy matplotlib xarray netcdf4 spyder
```

| Package | Use |
|---|---|
| `capytaine` | BEM solver |
| `numpy`, `scipy` | Numerical calculations and `.mat` export |
| `matplotlib` | Figures |
| `xarray`, `netcdf4` | Capytaine results and NetCDF export |

## Usage

Open Spyder from the `bem` environment (`conda activate bem`, then `spyder`) and run the scripts **in order** from the `BEM Modeling` folder. All paths are relative to this folder, so it must be the working directory. Each script reads the output of the previous one.

### Step 1: Define the geometry (`St1_Values.py`)

The geometry is defined by five parameters, written as one row per geometry in the list `EXPERIMENTS`:

| Parameter | Description | Unit |
|---|---|---|
| D1 | Floater diameter | [m] |
| D2 | Floater draft | [m] |
| D3 | Floater bottom angle | [deg] |
| D4 | Spar draft | [m] |
| D5 | Spar plate diameter | [m] |

```python
EXPERIMENTS = [
    # [D1,  D2,  D3, D4,  D5 ]
    [0.7, 0.1, 0, 1.3, 1.0],
]
```

The remaining dimensions are fixed in `St2_Hydro.py`: floater freeboard 0.15 [m], spar height above the waterline 0.4 [m], central column diameter 0.2 [m] and plate thickness 0.04 [m].

**Output:** `EcoData/St1_Experiments/Experiments.pkl` (and `.mat`).

### Step 2: Generate the meshes and solve the BEM problem (`St2_Hydro.py`)

For each geometry, the script builds the 2D profiles of the floater and the spar, revolves them around the vertical axis to generate the meshes, and solves the radiation and diffraction problems of the two bodies with Capytaine.

Main settings (top of the script):

| Variable | Default | Description |
|---|---|---|
| `frequencies` | 0.5–8 [rad/s], step 0.1 [rad/s] | Wave frequencies |
| `SEA_BOTTOM` | −2.4 [m] | Water depth (use `-np.inf` for deep water) |
| `NUM_SEGMENTS_*`, `Z_SUBDIVISIONS_*` | — | Mesh resolution |

**Output:** `EcoData/St2_EcoBatch/Exp_XXX/`
- `geometry/`: meshes `float.stl` and `spar.stl` and their profile plots.
- `hydroData/`: hydrodynamic coefficients A(ω) [kg], B(ω) [kg/s], Fe(ω) [N/m], M [kg] and C [N/m] (`HydCoeff.pkl`, `.npz`, `.mat`), the NetCDF file `Eco2BPA.nc`, and plots of the geometry, added mass and radiation damping.
- `experiment_summary.json`: summary of the run.

### Step 3: Compute the RAOs and absorbed power (`St3_RAO_Power.py`)

For each geometry, the script keeps the heave degrees of freedom of the floater and the spar and solves the two-body model for a unit wave amplitude (η = 1 [m]):

```
Z(ω) = −ω² (M + A) + iω (B_hyd + B_visc + B_PTO K) + C,     K = [[1, −1], [−1, 1]]
P(ω) = ½ B_PTO ω² |ξ_float − ξ_spar|²
```

Main settings (top of the script):

| Variable | Default | Description |
|---|---|---|
| `B_PTO_VALUES` | 0–100 [kg/s], step 10 [kg/s] | PTO damping values |
| `B_VISC_FLOAT` | 0 [kg/s] | Viscous damping of the floater |
| `B_VISC_SPAR` | 257.6 [kg/s] | Viscous damping of the spar |
| `SAVE_CASE_PLOTS` | `False` | Individual plots for each B_PTO |

The script computes a reference RAO without PTO or viscous damping, and then, for each B_PTO, the displacement, velocity and acceleration RAOs of the floater, spar and relative motion, the relative phase and the absorbed power.

**Output:** `EcoData/St3_RAO_Power/Exp_XXX/`
- `RAO_reference/`: RAO without PTO or viscous damping.
- `BPTO_XXXpX/`: one folder per B_PTO value.
- `Exp_XXX_RAO_Power_summary` (`.pkl`, `.npz`, `.mat`): all B_PTO cases in arrays of size [n_B_PTO × n_ω].
- `Exp_XXX_RAO_Power_summary.png`: relative displacement, velocity and acceleration RAOs and power for every B_PTO.

| Variable in summary file | Unit |
|---|---|
| `RAO_float_abs`, `RAO_spar_abs`, `RAO_relative_abs` | [m/m] |
| `RAO_vel_float`, `RAO_vel_spar`, `RAO_vel_relative` | [(m/s)/m] |
| `RAO_acc_float`, `RAO_acc_spar`, `RAO_acc_relative` | [(m/s²)/m] |
| `phase_relative_deg` | [deg] |
| `P_omega` | [W/m²] |
| `RAO_ref_*` | Same as above, without PTO or viscous damping |

## Notes

- All responses are per unit wave amplitude. For a wave of amplitude η, multiply the RAOs by η [m] and the power by η² [m²].
- Only heave is considered: the device is axisymmetric, the PTO acts along the vertical axis, and power is extracted from the relative heave between floater and spar.
- The files written by `Eco_RAO.py` and `Eco_Power.py` inside each folder keep the prefix `DOE_Exp_XXX` from the original optimization workflow.
- Results already computed with folder names `DOE_Exp_XXX` must be renamed to `Exp_XXX`, or Step 2 run again, before running Step 3.

## Author

Pablo Antonio Matamala Carvajal — University of New Hampshire
