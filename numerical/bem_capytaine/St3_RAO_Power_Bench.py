"""
St3_RAO_Power_Bench.py - RAO and power with the PTO damping measured on the bench

Author: Pablo Antonio Matamala Carvajal
Date: 2026-12-05
Description:
    For each geometry computed in St2_Hydro.py, two PTO conditions are
    evaluated with the frequency-dependent damping measured on the bench:
        - Open circuit (OC):      B_PTO(w) from the bench, eta_PTO = 0
        - R = 1.0 ohm load (R1):  B_PTO(w) and eta_PTO(w) from the bench

    B_PTO(w) and eta_PTO(w) are linearly interpolated between the bench
    frequencies (2.4-4.0 rad/s) and held constant outside that range
    (value at 2.4 rad/s below, value at 4.0 rad/s above).

    For each frequency:
        Z(w) = -w^2 (M + A) + i w (B_hyd + B_visc + B_PTO(w) K) + C
        K    = [[1, -1], [-1, 1]]   (PTO acts on the relative motion)
        P_mech / zeta^2 = 1/2 B_PTO(w) w^2 |xi_rel / zeta|^2
        P_load / zeta^2 = eta_PTO(w) * P_mech / zeta^2

    All responses are per unit wave amplitude (zeta = 1 m): multiply RAOs by
    zeta and powers by zeta^2 for a given wave.

EcoFunctions are not modified (calculate_power only accepts a scalar B_PTO,
so the 2x2 system is solved here, with the same equations).
"""

import os
import sys
import pickle
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

#%%============================================================================
# CONFIGURATION
#==============================================================================

# Input
EXP_FILE     = "EcoData/St1_Experiments/Experiments.pkl"   # from St1_Values.py
BATCH_FOLDER = "EcoData/St2_EcoBatch"                       # from St2_Hydro.py

# Output
OUTPUT_FOLDER = "EcoData/St3_RAO_Power_Bench"

# Bench test results (PTO characterization)
W_BENCH       = np.array([2.4, 2.8, 3.2, 3.6, 4.0])          # [rad/s]
B_PTO_OC      = np.array([48.6, 44.7, 38.3, 31.3, 27.3])     # [kg/s] open circuit
B_PTO_R1      = np.array([68.5, 62.8, 56.7, 50.5, 46.9])     # [kg/s] R = 1.0 ohm
ETA_PTO_OC    = np.zeros(5)                                  # [-]    no load
ETA_PTO_R1    = np.array([0.138, 0.137, 0.154, 0.181, 0.199])  # [-] P_load / P_mech

CASES = [
    # key,  label,                        B_PTO,    eta_PTO,    color
    ('OC', 'Open circuit',                B_PTO_OC, ETA_PTO_OC, '#1f77b4'),
    ('R1', r'$R = 1.0\ \Omega$',          B_PTO_R1, ETA_PTO_R1, '#d62728'),
]

# Viscous damping [kg/s]
B_VISC_FLOAT = 0.0
B_VISC_SPAR  = 258

# Physical constants (wave tank: fresh water)
RHO = 1000   # [kg/m^3]
G   = 9.81   # [m/s^2]

# Plot range [rad/s]
W_PLOT = None   # e.g. [1.0, 6.0]; None = full BEM range

# Resume configuration
START_FROM_EXPERIMENT = 1

#%%============================================================================
# FUNCTIONS
#==============================================================================

def interp_bench(w, w_bench, values):
    """Linear interpolation, constant outside [w_bench[0], w_bench[-1]]."""
    return np.interp(w, w_bench, values, left=values[0], right=values[-1])


def solve_two_body(w, A_heave, B_heave, M_heave, C_heave, Fe_heave, B_PTO_w):
    """Solve the 2x2 heave system with a frequency-dependent B_PTO.
    Returns complex RAOs (float, spar, relative) per unit wave amplitude."""
    K = np.array([[1.0, -1.0], [-1.0, 1.0]])
    B_visc = np.diag([B_VISC_FLOAT, B_VISC_SPAR])
    X_float = np.zeros(len(w), dtype=complex)
    X_spar  = np.zeros(len(w), dtype=complex)
    for i, om in enumerate(w):
        B_tot = B_heave[i] + B_visc + B_PTO_w[i] * K
        Z = -om**2 * (M_heave + A_heave[i]) + 1j * om * B_tot + C_heave
        try:
            X = np.linalg.solve(Z, Fe_heave[i])
        except np.linalg.LinAlgError:
            print(f"   ⚠️ Singular matrix at w={om:.3f} rad/s - setting outputs=0")
            X = np.zeros(2, dtype=complex)
        X_float[i], X_spar[i] = X
    return X_float, X_spar, X_float - X_spar

#%%============================================================================
# LOAD GEOMETRY LIST
#==============================================================================

print("="*70)
print("RAO + POWER WITH BENCH PTO DAMPING")
print("="*70)

try:
    with open(EXP_FILE, 'rb') as f:
        exp_data = pickle.load(f)
except FileNotFoundError:
    print(f"❌ ERROR: file not found: {EXP_FILE}")
    print(f"   Please run St1_Values.py and St2_Hydro.py first")
    sys.exit(1)

n_experiments     = exp_data['n_experiments']
experiment_matrix = exp_data['experiment_matrix']
parameter_names   = exp_data['parameter_names']

if not os.path.exists(BATCH_FOLDER):
    print(f"❌ ERROR: batch folder not found: {BATCH_FOLDER}")
    print(f"   Please run St2_Hydro.py first")
    sys.exit(1)

os.makedirs(OUTPUT_FOLDER, exist_ok=True)

print(f"\n⚙️ Configuration:")
print(f"   Geometries:   {n_experiments}")
print(f"   Bench w:      {W_BENCH} rad/s")
for key, label, B, eta, _ in CASES:
    print(f"   {key}: B_PTO = {B} kg/s, eta_PTO = {eta}")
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

        w       = np.asarray(hydro['w'])
        A_full  = np.asarray(hydro['A'])
        B_full  = np.asarray(hydro['B'])
        M_full  = np.asarray(hydro['M'])
        C_full  = np.asarray(hydro['C'])
        Fe_full = np.asarray(hydro['Fe'])
        if Fe_full.shape[0] != len(w):                 # ensure [n_w, 12]
            Fe_full = Fe_full.T

        idx = [2, 8]                                   # float heave, spar heave
        A_heave  = A_full[:, idx, :][:, :, idx]
        B_heave  = B_full[:, idx, :][:, :, idx]
        M_heave  = M_full[np.ix_(idx, idx)]
        C_heave  = C_full[np.ix_(idx, idx)]
        Fe_heave = Fe_full[:, idx]

        print(f"✅ Heave system loaded: {len(w)} frequencies "
              f"[{w[0]:.2f}, {w[-1]:.2f}] rad/s")

        # ── 2. RAOs and power for each PTO condition ─────────────────────────
        summary = {
            'frequencies': w,
            'W_bench': W_BENCH,
            'B_visc_float': B_VISC_FLOAT,
            'B_visc_spar': B_VISC_SPAR,
            'rho': RHO, 'g': G,
            'experiment_id': exp_id,
        }

        for key, label, B_bench, eta_bench, _ in CASES:
            B_PTO_w   = interp_bench(w, W_BENCH, B_bench)
            eta_PTO_w = interp_bench(w, W_BENCH, eta_bench)

            Xf, Xs, Xr = solve_two_body(w, A_heave, B_heave, M_heave,
                                        C_heave, Fe_heave, B_PTO_w)
            rel = np.abs(Xr)
            P_mech = 0.5 * B_PTO_w * w**2 * rel**2      # W/m^2 (P_mech / zeta^2)
            P_load = eta_PTO_w * P_mech                 # W/m^2 (P_load / zeta^2)

            summary.update({
                f'{key}_B_PTO_bench':        B_bench,         # [5] kg/s
                f'{key}_eta_PTO_bench':      eta_bench,       # [5] -
                f'{key}_B_PTO':              B_PTO_w,         # [n_w] kg/s
                f'{key}_eta_PTO':            eta_PTO_w,       # [n_w] -
                f'{key}_RAO_float_abs':      np.abs(Xf),      # m/m
                f'{key}_RAO_spar_abs':       np.abs(Xs),      # m/m
                f'{key}_RAO_relative_abs':   rel,             # m/m  (xi_rel / zeta)
                f'{key}_RAO_vel_relative':   w * rel,         # (m/s)/m
                f'{key}_RAO_acc_relative':   w**2 * rel,      # (m/s^2)/m
                f'{key}_phase_relative_deg': np.degrees(np.angle(Xr)),
                f'{key}_P_mech':             P_mech,          # W/m^2
                f'{key}_P_load':             P_load,          # W/m^2
            })

            k_pk = np.argmax(P_mech)
            print(f"   {key}: peak |xi_rel/zeta| = {rel.max():.3f} m/m at "
                  f"w = {w[np.argmax(rel)]:.2f} rad/s; peak P_mech/zeta^2 = "
                  f"{P_mech[k_pk]:.1f} W/m^2 at w = {w[k_pk]:.2f} rad/s")

        # ── 3. Summary file ──────────────────────────────────────────────────
        base = os.path.join(exp_folder, f"Exp_{exp_id:03d}_RAO_Power_Bench_summary")
        summary_save = dict(summary)
        summary_save['geometry'] = dict(zip(parameter_names,
                                            experiment_matrix[exp_id - 1].tolist()))
        with open(base + ".pkl", 'wb') as f:
            pickle.dump(summary_save, f, protocol=pickle.HIGHEST_PROTOCOL)
        np.savez_compressed(base + ".npz", **summary)
        try:
            from scipy.io import savemat
            savemat(base + ".mat", summary, do_compression=True)
        except ImportError:
            print("⚠️ scipy not available - .mat summary not saved")
        print(f"✅ Summary saved: {base}.pkl/.npz/.mat")

        # ── 4. Summary figure ────────────────────────────────────────────────
        fig, axs = plt.subplots(5, 1, figsize=(10, 17), sharex=True)
        ax0, ax1, ax2, ax3, ax4 = axs
        ax0r = ax0.twinx()

        for key, label, B_bench, eta_bench, col in CASES:
            # (a) B_PTO(w) (solid, left axis) and eta_PTO(w) (dashed, right axis)
            ax0.plot(w, summary[f'{key}_B_PTO'], color=col, lw=1.5, label=label)
            ax0.plot(W_BENCH, B_bench, 'o', color=col, ms=5)
            if np.any(eta_bench > 0):
                ax0r.plot(w, summary[f'{key}_eta_PTO'], '--', color=col, lw=1.2)
                ax0r.plot(W_BENCH, eta_bench, 's', color=col, ms=4, mfc='white')
            # (b)-(d) relative motion RAOs
            ax1.plot(w, summary[f'{key}_RAO_relative_abs'], color=col, lw=1.5, label=label)
            ax2.plot(w, summary[f'{key}_RAO_vel_relative'], color=col, lw=1.5)
            ax3.plot(w, summary[f'{key}_RAO_acc_relative'], color=col, lw=1.5)
            # (e) power: P_mech solid, P_load dashed (only if eta > 0)
            ax4.plot(w, summary[f'{key}_P_mech'], color=col, lw=1.5,
                     label=rf'$P_{{\mathrm{{mech}}}}/\zeta^2$, {label}')
            if np.any(eta_bench > 0):
                ax4.plot(w, summary[f'{key}_P_load'], '--', color=col, lw=1.5,
                         label=rf'$P_{{\mathrm{{load}}}}/\zeta^2$, {label}')

        # Bench frequency range
        for ax in axs:
            ax.axvspan(W_BENCH[0], W_BENCH[-1], color='0.92', zorder=0)
            ax.grid(True, alpha=0.3)
            ax.set_xlim(W_PLOT if W_PLOT is not None else (w[0], w[-1]))

        ax0.set_ylabel(r'$B_{\mathrm{PTO}}$ [kg/s]  (solid)')
        ax0r.set_ylabel(r'$\eta_{\mathrm{PTO}}$ [–]  (dashed)')
        ax0r.set_ylim(0, max(0.3, 1.2 * ETA_PTO_R1.max()))
        ax0.set_ylim(0, None)
        ax1.set_ylabel(r'$|\xi_{\mathrm{rel}}|/\zeta$ [m/m]')
        ax2.set_ylabel(r'$|\dot{\xi}_{\mathrm{rel}}|/\zeta$ [(m/s)/m]')
        ax3.set_ylabel(r'$|\ddot{\xi}_{\mathrm{rel}}|/\zeta$ [(m/s$^2$)/m]')
        ax4.set_ylabel(r'$P/\zeta^2$ [W/m$^2$]')
        ax4.set_xlabel(r'$\omega$ [rad/s]')

        ax0.legend(loc='upper right', fontsize=9,
                   title='Markers: bench data', title_fontsize=8)
        ax4.legend(loc='upper right', fontsize=9)
        for ax, lab in zip(axs, 'abcde'):
            ax.text(0.01, 0.95, f'({lab})', transform=ax.transAxes,
                    va='top', fontweight='bold')
        ax0.set_title(f"Geometry {exp_id:03d} - bench PTO damping - "
                      f"$B_{{visc,spar}}$ = {B_VISC_SPAR:.1f} kg/s")
        fig.tight_layout()
        fig.savefig(base + ".png", dpi=300, bbox_inches='tight')
        fig.savefig(base + ".pdf", bbox_inches='tight')
        plt.close(fig)
        print(f"✅ Figure saved: {base}.png/.pdf")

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
print("RAO + POWER (BENCH PTO) COMPLETED")
print("="*70)
print(f"Geometries: {n_experiments} | Successful: {successful} | Failed: {failed}")
print(f"Results in: {OUTPUT_FOLDER}/Exp_XXX/")
print(f"   Exp_XXX_RAO_Power_Bench_summary.*   OC and R1 cases (pkl/npz/mat/png/pdf)")
print("="*70)
