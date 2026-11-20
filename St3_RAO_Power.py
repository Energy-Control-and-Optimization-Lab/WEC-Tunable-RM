"""
St3_RAO_Power.py - RAO and power calculation for a vector of PTO dampings
Merges the former St3_A_RAO.py and St3_B_Power.py.

Author: Pablo Antonio Matamala Carvajal
Date: 2026-11-20
Description:
    For each geometry computed in St2_Hydro.py:
      1. Loads the Capytaine coefficients and extracts the 2x2 heave system
         (index 2 = float heave, index 8 = spar heave).
      2. Computes the heave RAOs without PTO or viscous damping
         (calculate_rao_heave), as a reference.
      3. For each value in B_PTO_VALUES, computes the RAOs and the absorbed
         power with PTO + viscous damping (calculate_power):
             Z(w) = -w^2 (M + A) + i w (B_hyd + B_visc + B_PTO K) + C
             K    = [[1, -1], [-1, 1]]   (PTO acts on the relative motion)
             P(w) = 1/2 B_PTO w^2 |X_float - X_spar|^2     (unit wave amplitude)
      4. Computes the velocity and acceleration RAOs (harmonic motion):
             |xi_dot / eta|  = w   |xi / eta|
             |xi_ddot / eta| = w^2 |xi / eta|
      5. Saves one summary file per geometry with all B_PTO cases, and a
         figure with the relative displacement, velocity and acceleration
         RAOs and P(w) for every B_PTO.

    All responses are per unit wave amplitude (eta = 1 m): multiply RAOs by
    eta and P by eta^2 for a given wave.

EcoFunctions are used unchanged.
"""

import os
import sys
import pickle
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# Add EcoFunctions to path
sys.path.append(os.path.join(os.path.dirname(__file__), 'EcoFunctions'))

from EcoFunctions.Eco_RAO import calculate_rao_heave
from EcoFunctions.Eco_Power import calculate_power

#%%============================================================================
# CONFIGURATION
#==============================================================================

# Input
EXP_FILE     = "EcoData/St1_Experiments/Experiments.pkl"   # from St1_Values.py
BATCH_FOLDER = "EcoData/St2_EcoBatch"                   # from St2_Hydro.py

# Output
OUTPUT_FOLDER = "EcoData/St3_RAO_Power"

# PTO damping values to evaluate [kg/s]
B_PTO_VALUES = np.array([0, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100], dtype=float)

# Viscous damping [kg/s] (constant values set by the user)
B_VISC_FLOAT = 0.0
B_VISC_SPAR  = 257.6

# Physical constants (wave tank: fresh water)
RHO = 1000   # [kg/m^3]
G   = 9.81   # [m/s^2]

# Output options
SAVE_CASE_FILES = True    # .npz/.pkl/.mat for every B_PTO case
SAVE_CASE_PLOTS = False   # individual RAO/Power plots for every B_PTO case

# Resume configuration
START_FROM_EXPERIMENT = 1

#%%============================================================================
# LOAD GEOMETRY LIST
#==============================================================================

print("="*70)
print("RAO + POWER CALCULATION")
print("="*70)

try:
    with open(EXP_FILE, 'rb') as f:
        exp_data = pickle.load(f)
except FileNotFoundError:
    print(f"❌ ERROR: file not found: {EXP_FILE}")
    print(f"   Please run St1_Values.py and St2_Hydro.py first")
    sys.exit(1)

n_experiments   = exp_data['n_experiments']
experiment_matrix   = exp_data['experiment_matrix']
parameter_names = exp_data['parameter_names']

if not os.path.exists(BATCH_FOLDER):
    print(f"❌ ERROR: batch folder not found: {BATCH_FOLDER}")
    print(f"   Please run St2_Hydro.py first")
    sys.exit(1)

os.makedirs(OUTPUT_FOLDER, exist_ok=True)

print(f"\n⚙️ Configuration:")
print(f"   Geometries:   {n_experiments}")
print(f"   B_PTO values: {B_PTO_VALUES} kg/s")
print(f"   B_visc_float: {B_VISC_FLOAT:.1f} kg/s")
print(f"   B_visc_spar:  {B_VISC_SPAR:.1f} kg/s")
print(f"   Output:       {OUTPUT_FOLDER}/")

#%%============================================================================
# PROCESS ALL GEOMETRIES
#==============================================================================

successful = 0
failed = 0

for exp_id in range(START_FROM_EXPERIMENT, n_experiments + 1):

    print(f"\n{'='*70}")
    print(f"Geometry {exp_id}/{n_experiments}: " +
          ", ".join(f"{n}={v:.3f}" for n, v in zip(parameter_names, experiment_matrix[exp_id - 1])))
    print(f"{'='*70}")

    hydro_file = os.path.join(BATCH_FOLDER, f"Exp_{exp_id:03d}", "hydroData", "HydCoeff.pkl")
    if not os.path.exists(hydro_file):
        print(f"⚠️ Hydrodynamic data not found: {hydro_file}")
        failed += 1
        continue

    exp_folder = os.path.join(OUTPUT_FOLDER, f"Exp_{exp_id:03d}")
    os.makedirs(exp_folder, exist_ok=True)

    try:
        # ── 1. Load coefficients and extract heave system ────────────────────
        with open(hydro_file, 'rb') as f:
            hydro = pickle.load(f)

        # Convert to plain NumPy arrays (Capytaine stores M and C as xarray
        # DataArrays, which do not accept NumPy-style fancy indexing)
        w       = np.asarray(hydro['w'])               # [n_w]
        A_full  = np.asarray(hydro['A'])               # [n_w, 12, 12]
        B_full  = np.asarray(hydro['B'])               # [n_w, 12, 12]
        M_full  = np.asarray(hydro['M'])               # [12, 12]
        C_full  = np.asarray(hydro['C'])               # [12, 12]
        Fe_full = np.asarray(hydro['Fe'])
        if Fe_full.shape[0] != len(w):                 # ensure [n_w, 12]
            Fe_full = Fe_full.T

        idx = [2, 8]                                   # float heave, spar heave
        A_heave  = A_full[:, idx, :][:, :, idx]        # [n_w, 2, 2]
        B_heave  = B_full[:, idx, :][:, :, idx]        # [n_w, 2, 2]
        M_heave  = M_full[np.ix_(idx, idx)]            # [2, 2]
        C_heave  = C_full[np.ix_(idx, idx)]            # [2, 2]
        Fe_heave = Fe_full[:, idx]                     # [n_w, 2]

        print(f"✅ Heave system loaded: {len(w)} frequencies "
              f"[{w[0]:.2f}, {w[-1]:.2f}] rad/s")

        # ── 2. Reference RAO (no PTO, no viscous damping) ────────────────────
        rao_ref = calculate_rao_heave(
            A_heave=A_heave, B_heave=B_heave, M_heave=M_heave, C_heave=C_heave,
            Fe_heave=Fe_heave, frequencies=w, experiment_id=exp_id,
            output_folder=os.path.join(exp_folder, "RAO_reference"),
            save_plots=True, save_data=True, rho=RHO, g=G)

        # ── 3. RAO and power for each B_PTO ──────────────────────────────────
        nB, nW = len(B_PTO_VALUES), len(w)
        RAO_float_abs = np.zeros((nB, nW))
        RAO_spar_abs  = np.zeros((nB, nW))
        RAO_rel_abs   = np.zeros((nB, nW))
        phase_rel_deg = np.zeros((nB, nW))
        P_omega       = np.zeros((nB, nW))

        for k, B_PTO in enumerate(B_PTO_VALUES):
            case_folder = os.path.join(exp_folder, f"BPTO_{B_PTO:05.1f}".replace('.', 'p'))
            res = calculate_power(
                A_heave=A_heave, B_heave=B_heave, M_heave=M_heave, C_heave=C_heave,
                Fe_heave=Fe_heave, frequencies=w,
                B_PTO=B_PTO, B_visc_float=B_VISC_FLOAT, B_visc_spar=B_VISC_SPAR,
                experiment_id=exp_id, output_folder=case_folder,
                save_plots=SAVE_CASE_PLOTS, save_data=SAVE_CASE_FILES,
                omega_nat_used=None, manual_override=False, rho=RHO, g=G)

            RAO_float_abs[k] = res['RAO_with_PTO_float_abs']
            RAO_spar_abs[k]  = res['RAO_with_PTO_spar_abs']
            RAO_rel_abs[k]   = res['RAO_with_PTO_relative_abs']
            phase_rel_deg[k] = res['phase_relative_deg']
            P_omega[k]       = res['P_omega']

        # ── 4. Velocity and acceleration RAOs (harmonic motion) ──────────────
        #    |xi_dot/eta| = w |xi/eta| ,  |xi_ddot/eta| = w^2 |xi/eta|
        RAO_vel_float = w * RAO_float_abs          # [nB, n_w] (m/s)/m
        RAO_vel_spar  = w * RAO_spar_abs
        RAO_vel_rel   = w * RAO_rel_abs
        RAO_acc_float = w**2 * RAO_float_abs       # [nB, n_w] (m/s^2)/m
        RAO_acc_spar  = w**2 * RAO_spar_abs
        RAO_acc_rel   = w**2 * RAO_rel_abs

        ref_float = rao_ref['RAO_heave_float_abs']    # no PTO, no viscous damping
        ref_spar  = rao_ref['RAO_heave_spar_abs']
        ref_rel   = rao_ref['RAO_heave_relative_abs']

        # ── 5. Summary file (all B_PTO cases) ────────────────────────────────
        summary = {
            'frequencies': w,                       # [n_w] rad/s
            'B_PTO': B_PTO_VALUES,                  # [nB] kg/s
            'B_visc_float': B_VISC_FLOAT,           # kg/s
            'B_visc_spar': B_VISC_SPAR,             # kg/s
            'RAO_float_abs': RAO_float_abs,         # [nB, n_w] m/m
            'RAO_spar_abs': RAO_spar_abs,           # [nB, n_w] m/m
            'RAO_relative_abs': RAO_rel_abs,        # [nB, n_w] m/m  (xi_WEC / eta)
            'RAO_vel_float': RAO_vel_float,         # [nB, n_w] (m/s)/m
            'RAO_vel_spar': RAO_vel_spar,           # [nB, n_w] (m/s)/m
            'RAO_vel_relative': RAO_vel_rel,        # [nB, n_w] (m/s)/m  (xi_dot_WEC / eta)
            'RAO_acc_float': RAO_acc_float,         # [nB, n_w] (m/s^2)/m
            'RAO_acc_spar': RAO_acc_spar,           # [nB, n_w] (m/s^2)/m
            'RAO_acc_relative': RAO_acc_rel,        # [nB, n_w] (m/s^2)/m (xi_ddot_WEC / eta)
            'phase_relative_deg': phase_rel_deg,    # [nB, n_w] deg
            'P_omega': P_omega,                     # [nB, n_w] W/m^2 (P / eta^2)
            # Reference (no PTO, no viscous damping)
            'RAO_ref_float_abs': ref_float,         # [n_w] m/m
            'RAO_ref_spar_abs': ref_spar,
            'RAO_ref_relative_abs': ref_rel,
            'RAO_ref_vel_float': w * ref_float,     # [n_w] (m/s)/m
            'RAO_ref_vel_spar': w * ref_spar,
            'RAO_ref_vel_relative': w * ref_rel,
            'RAO_ref_acc_float': w**2 * ref_float,  # [n_w] (m/s^2)/m
            'RAO_ref_acc_spar': w**2 * ref_spar,
            'RAO_ref_acc_relative': w**2 * ref_rel,
            'geometry': dict(zip(parameter_names, experiment_matrix[exp_id - 1].tolist())),
            'experiment_id': exp_id,
            'rho': RHO, 'g': G,
        }

        base = os.path.join(exp_folder, f"Exp_{exp_id:03d}_RAO_Power_summary")
        with open(base + ".pkl", 'wb') as f:
            pickle.dump(summary, f, protocol=pickle.HIGHEST_PROTOCOL)
        np.savez_compressed(base + ".npz",
                            **{k: v for k, v in summary.items() if k != 'geometry'})
        try:
            from scipy.io import savemat
            savemat(base + ".mat",
                    {k: v for k, v in summary.items() if k != 'geometry'},
                    do_compression=True)
        except ImportError:
            print("⚠️ scipy not available - .mat summary not saved")
        print(f"✅ Summary saved: {base}.pkl/.npz/.mat")

        # ── 6. Summary figure ────────────────────────────────────────────────
        fig, (ax1, ax2, ax3, ax4) = plt.subplots(4, 1, figsize=(10, 14), sharex=True)
        cmap = plt.cm.viridis(np.linspace(0, 0.9, nB))
        for k, B_PTO in enumerate(B_PTO_VALUES):
            ax1.plot(w, RAO_rel_abs[k], color=cmap[k], lw=1.5, label=f"{B_PTO:.0f}")
            ax2.plot(w, RAO_vel_rel[k], color=cmap[k], lw=1.5)
            ax3.plot(w, RAO_acc_rel[k], color=cmap[k], lw=1.5)
            ax4.plot(w, P_omega[k],     color=cmap[k], lw=1.5)
        ax1.set_ylabel(r'$\xi_{\mathrm{WEC}}/\eta$ [m/m]')
        ax2.set_ylabel(r'$\dot{\xi}_{\mathrm{WEC}}/\eta$ [(m/s)/m]')
        ax3.set_ylabel(r'$\ddot{\xi}_{\mathrm{WEC}}/\eta$ [(m/s$^2$)/m]')
        ax4.set_ylabel(r'$P_{\mathrm{mech}}/\eta^2$ [W/m$^2$]')
        ax4.set_xlabel(r'$\omega$ [rad/s]')
        for ax in (ax1, ax2, ax3, ax4):
            ax.grid(True, alpha=0.3)
            ax.set_xlim(w[0], w[-1])
        ax1.legend(title=r'$B_{\mathrm{PTO}}$ [kg/s]', ncol=2, fontsize=9)
        ax1.set_title(f"Geometry {exp_id:03d} - "
                      f"$B_{{visc,spar}}$ = {B_VISC_SPAR:.1f} kg/s")
        fig.tight_layout()
        fig.savefig(base + ".png", dpi=300, bbox_inches='tight')
        plt.close(fig)
        print(f"✅ Figure saved: {base}.png")

        successful += 1

    except Exception as e:
        import traceback
        print(f"❌ ERROR processing geometry {exp_id:03d}: {type(e).__name__}: {e}")
        traceback.print_exc()
        failed += 1
        continue

#%%============================================================================
# FINAL SUMMARY
#==============================================================================

print("\n" + "="*70)
print("RAO + POWER CALCULATION COMPLETED")
print("="*70)
print(f"Geometries: {n_experiments} | Successful: {successful} | Failed: {failed}")
print(f"Results in: {OUTPUT_FOLDER}/Exp_XXX/")
print(f"   RAO_reference/                      RAO without PTO or viscous damping")
print(f"   BPTO_XXXpX/                         one folder per B_PTO case")
print(f"   Exp_XXX_RAO_Power_summary.*     all B_PTO cases (pkl/npz/mat/png)")
print("="*70)
