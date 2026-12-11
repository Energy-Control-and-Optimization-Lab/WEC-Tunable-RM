"""
St1_Values.py - Geometry definition
Defines the WEC geometries (D1-D5) to be analysed with Capytaine.

Author: Pablo Antonio Matamala Carvajal
Date: 2025-02-05
Updated: 2026-11-20 - D6 (PTO damping) removed: B_PTO is now defined in
                      St3_RAO_Power_Bench.py from the bench tests.
                      Optimisation ranges removed: geometries are defined
                      directly by the user.
Description:
- Define one or more geometries (D1-D5 values), one row per experiment
- Saves the experiment matrix read by St2_Hydro.py
"""

import numpy as np
import pickle
import os
import sys

#%%============================================================================
# CONFIGURATION
#==============================================================================

# Output configuration
OUTPUT_FOLDER = "EcoData/St1_Experiments"
OUTPUT_FILENAME = "Experiments"  # Without extension

# WEC geometry parameters
wec_parameters = {
    'D1': 'Floater diameter [m]',
    'D2': 'Floater draft [m]',
    'D3': 'Floater bottom angle [deg]',
    'D4': 'Spar draft [m]',
    'D5': 'Spar plate diameter [m]',
}

#%%============================================================================
# GEOMETRY DEFINITION
#==============================================================================

# *** DEFINE YOUR GEOMETRIES HERE ***
# Each row is one experiment: [D1, D2, D3, D4, D5]

EXPERIMENTS = [

    # EXPERIMENT 1: [D1,  D2,  D3, D4,  D5 ]
    [0.7, 0.1, 0, 1.3, 1.0],

    # EXPERIMENT 2: [D1,  D2,  D3, D4,  D5 ]
    #[0.7, 0.1, 5, 1.3, 1.0],

    # *** ADD MORE ROWS HERE ***
]

#%%============================================================================
# PROCESS EXPERIMENTS
#==============================================================================

print("="*70)
print("GEOMETRY DEFINITION")
print("="*70)

experiment_matrix = np.atleast_2d(np.array(EXPERIMENTS, dtype=float))
n_experiments, n_parameters = experiment_matrix.shape
parameter_names = list(wec_parameters.keys())

# Verify array dimensions
if n_parameters != len(parameter_names):
    print(f"❌ ERROR: Expected {len(parameter_names)} parameters, got {n_parameters}")
    print(f"   Each row must have exactly {len(parameter_names)} values {parameter_names}")
    sys.exit(1)

print(f"\n📋 Parameters:")
for name, desc in wec_parameters.items():
    print(f"   {name}: {desc}")

print(f"\n⚙️ Number of experiments: {n_experiments}")
for i in range(n_experiments):
    vector_str = ", ".join([f"{val:7.3f}" for val in experiment_matrix[i]])
    print(f"  Exp {i+1:2d}: [{vector_str}]")

#%%============================================================================
# SAVE DATA
#==============================================================================

os.makedirs(OUTPUT_FOLDER, exist_ok=True)

experiments = {
    'experiment_matrix': experiment_matrix,     # [n_experiments, 5]
    'parameter_names': parameter_names,
    'parameter_descriptions': wec_parameters,
    'n_experiments': n_experiments,
}

# Pickle (primary format, read by St2_Hydro.py and St3_RAO_Power_Bench.py)
pickle_path = os.path.join(OUTPUT_FOLDER, f"{OUTPUT_FILENAME}.pkl")
with open(pickle_path, 'wb') as f:
    pickle.dump(experiments, f)
print(f"\n✅ Saved: {pickle_path}")

# MATLAB compatible
try:
    from scipy.io import savemat
    mat_path = os.path.join(OUTPUT_FOLDER, f"{OUTPUT_FILENAME}.mat")
    savemat(mat_path, {
        'experiment_matrix': experiment_matrix,
        'parameter_names': parameter_names,
        'n_experiments': n_experiments,
    })
    print(f"✅ Saved: {mat_path}")
except ImportError:
    print(f"⚠️ scipy not available - MATLAB file not saved")

print(f"\n📄 Next step: run St2_Hydro.py")
print("="*70)
