"""
pto_power_analysis.py
Power balance of the PTO bench tests (2026-11-24 campaign).
Reads the per-condition .mat files from make_raw_mat.py and loops over the
repetitions that are available in each test (S.WXX.reps).

Usage: python3 pto_power_analysis.py [mat_dir] [out_dir]   (defaults: current folder)
Output: results_pto_reps.csv (one row per repetition)
"""
import sys, os, glob
import numpy as np
from scipy.io import loadmat

Ra = 3.3        # motor armature resistance [ohm]
Rc = 1.1        # coil resistance [ohm]
xi_BT = 0.075   # bench stroke amplitude [m] (15 cm peak-to-peak)
T_WIN = 35.0    # analysis window [s]
G_V = 0.8       # gain of the load-voltage conditioning (RC filter + AC coupling): Vrms_actual = Vrms_measured / G_V

mat_dir = sys.argv[1] if len(sys.argv) > 1 else '.'
out_dir = sys.argv[2] if len(sys.argv) > 2 else '.'
os.makedirs(out_dir, exist_ok=True)

def load(cond):
    return loadmat(os.path.join(mat_dir, cond + '.mat'), squeeze_me=True, struct_as_record=False)['S']

def wfields(S):
    return sorted(k for k in S._fieldnames if k.startswith('W'))

def per_rep(rec, R):
    w = rec.t_s <= T_WIN                                   # first 35 s
    Vm, Im = rec.Vm_V[w], rec.Im_A[w]
    V = rec.V_V[w] - np.mean(rec.V_V[w])                  # remove DC offset of the load-voltage channel
    P_in = np.mean(Vm * Im)                                # P_in = mean(Vm*Im)
    P_shaft = P_in - Ra * np.mean(Im**2)                   # P_shaft = P_in - Ra*mean(Im^2)
    Vrms = np.sqrt(np.mean(V**2)) / G_V                    # Vrms = sqrt(mean(V^2)) / G_V  (gain applied to the load voltage only)
    if np.isnan(R):                                        # Rotor / Coil: no load
        P_load = P_coil = 0.0
    else:
        P_load = Vrms**2 / R                               # P_load = Vrms^2/R
        P_coil = (Vrms / R)**2 * Rc                        # P_coil = (Vrms/R)^2*Rc
    return P_shaft, P_load, P_coil, Vrms

# Reference: mean P_shaft of the Rotor repetitions at each frequency
Srot = load('Rotor')
P_ref = {}
for wk in wfields(Srot):
    W = getattr(Srot, wk)
    P_ref[wk] = np.mean([per_rep(getattr(W, f'rep{int(r)}'), np.nan)[0] for r in np.atleast_1d(W.reps)])

rows = []
for f in sorted(glob.glob(os.path.join(mat_dir, '*.mat'))):
    cond = os.path.basename(f)[:-4]
    if cond == 'Rotor':
        continue
    S = load(cond); R = float(S.R_ohm)
    for wk in wfields(S):
        W = getattr(S, wk); om = float(W.omega_rad_s)
        for r in np.atleast_1d(W.reps):
            P_shaft, P_load, P_coil, Vrms = per_rep(getattr(W, f'rep{int(r)}'), R)
            P_mech = P_shaft - P_ref[wk]                   # P_mech = P_shaft - P_ref
            P_loss = P_mech - P_load - P_coil              # P_loss = P_mech - P_load - P_coil
            eta = P_load / P_mech if not np.isnan(R) else np.nan   # eta_gen = P_load/P_mech
            B = lambda P: 2 * P / (xi_BT * om)**2          # B = 2P/(xi_BT*omega)^2
            rows.append(dict(cond=cond, R=R, w=wk, omega=om, rep=int(r), Vrms=Vrms,
                             P_shaft=P_shaft, P_ref=P_ref[wk], P_mech=P_mech, P_load=P_load,
                             P_coil=P_coil, P_loss=P_loss, eta_gen=eta, B_PTO=B(P_mech)))

import csv
keys = list(rows[0].keys())
with open(os.path.join(out_dir, 'results_pto_reps.csv'), 'w', newline='') as fh:
    wr = csv.DictWriter(fh, keys); wr.writeheader(); wr.writerows(rows)
print(f'{len(rows)} repetitions processed')
