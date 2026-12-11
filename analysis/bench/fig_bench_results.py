"""fig_bench_results.py - Fig. 6 of the paper: summary of the PTO bench-test results as a function of the
frequency, one line per load resistance (mean +/- std of the repetitions), omega = 2.4-4.0 rad/s.
Constant-loss assumption: P_loss(R,omega) ~ P_loss^oc(omega) (open-circuit losses)
    (a) P_load = Vrms^2/R         (b) P_coil = (Vrms/R)^2*Rc     (c) P_mech = P_load + P_coil + P_loss^oc
    (d) Vrms                      (e) eta_PTO = P_load/P_mech     (f) B_PTO^mech = 2 P_mech/(xi_BT*omega)^2
Size: 190 mm wide (full page width, Elsevier), fonts 12 pt.
Usage: python3 fig_bench_results.py [results_pto_reps.csv] [out_basename]"""
import sys, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
src = sys.argv[1] if len(sys.argv) > 1 else 'results_pto_reps.csv'
out = sys.argv[2] if len(sys.argv) > 2 else 'fig_bench_results'
import os; os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
W_PAPER = [2.4, 2.8, 3.2, 3.6, 4.0]                                     # frequencies used in the paper [rad/s]
fams = {f.name for f in fm.fontManager.ttflist}
serif = next((f for f in ['Times New Roman', 'Liberation Serif'] if f in fams), 'serif')
plt.rcParams.update({'pdf.fonttype': 42, 'ps.fonttype': 42})
plt.rcParams.update({'font.family': serif, 'mathtext.fontset': 'stix', 'font.size': 12,
                     'axes.grid': True, 'axes.axisbelow': True, 'grid.color': '#e3e3e3', 'grid.linewidth': 0.6})
xi = 0.075
d_all = pd.read_csv(src); d_all = d_all[d_all.omega.round(1).isin(W_PAPER)]
Ploss = d_all[d_all.cond == 'Coil'].groupby('omega').P_mech.mean()       # P_loss^oc(omega)
d = d_all[d_all.cond.str.match(r'R\d{4}')].copy()
d['P_mech_oc'] = d.P_load + d.P_coil + d.omega.map(Ploss)               # P_mech = P_load + P_coil + P_loss^oc
d['eta_oc'] = d.P_load / d.P_mech_oc                                    # eta_PTO = P_load / P_mech
d['B_oc'] = 2 * d.P_mech_oc / (xi * d.omega)**2                         # B_PTO^mech
g = d.groupby(['R', 'omega']); m, s = g.mean(numeric_only=True), g.std(numeric_only=True)
Rs = sorted(d.R.unique()); W = sorted(d.omega.unique())
cols = plt.cm.turbo(np.linspace(0.05, 0.95, len(Rs)))                  # one colour per load resistance (turbo, dark ends trimmed)
fig, ax = plt.subplots(2, 3, figsize=(7.48, 4.6), sharex=True, constrained_layout=True)   # 190 mm: full page width, Elsevier
# row 1: P_load, P_coil, P_mech; row 2: V_rms, eta_PTO, B_PTO^mech
panels = [(ax[0, 0], 'P_load', 1, r'$P_{\mathrm{load}}$ [W]', 'a'),
          (ax[0, 1], 'P_coil', 1, r'$P_{\mathrm{coil}}$ [W]', 'b'),
          (ax[0, 2], 'P_mech_oc', 1, r'$P_{\mathrm{mech}}$ [W]', 'c'),
          (ax[1, 0], 'Vrms', 1, r'$V_{\mathrm{rms}}$ [V]', 'd'),
          (ax[1, 1], 'eta_oc', 100, r'$\eta_{\mathrm{PTO}}$ [%]', 'e'),
          (ax[1, 2], 'B_oc', 1, r'$B_{\mathrm{PTO}}^{\mathrm{mech}}$ [kg/s]', 'f')]
for i, R in enumerate(Rs):
    mm, ss = m.loc[R], s.loc[R].fillna(0)
    lab = rf'$R$ = {R:.1f} [$\Omega$]' if R < 10 else rf'$R$ = {R:g} [$\Omega$]'
    for a_, col, k, yl, tag in panels:
        a_.errorbar(W, mm[col] * k, yerr=ss[col] * k, color=cols[i], marker='o', ms=5, lw=1.2,
                    capsize=1.8, elinewidth=0.6, label=lab)
for a_, col, k, yl, tag in panels:
    a_.set_ylabel(yl); a_.set_ylim(bottom=0); a_.set_xticks([2.4, 2.8, 3.2, 3.6, 4.0])
    a_.text(0.03, 0.95, f'({tag})', transform=a_.transAxes, va='top', ha='left')   # panel tag, top-left
for a_ in ax[1, :]: a_.set_xlabel(r'$\omega$ [rad/s]')
for a_ in ax[0, :]: a_.set_ylim(0, 2.5); a_.set_yticks(np.arange(0, 2.51, 0.5))   # same power scale in (a)-(c)
ax[1, 0].set_ylim(0, 1.5)                                   # (d) V_rms
ax[1, 1].set_ylim(0, 25); ax[1, 1].set_yticks(np.arange(0, 26, 5))   # (e) eta_PTO
ax[1, 2].set_ylim(0, 100); ax[1, 2].set_yticks(np.arange(0, 101, 20))                                    # (f) B_PTO^mech
fig.legend(*ax[0, 0].get_legend_handles_labels(), loc='outside upper center', ncol=5, frameon=True,
           edgecolor='black', fancybox=False, fontsize=12, handlelength=1.4, columnspacing=0.8, handletextpad=0.35)
fig.savefig(out + '.pdf'); fig.savefig(out + '.png', dpi=200)
