"""fig_bench_losses.py - Fig. 5 of the paper: (a) open-circuit losses of the PTO and (b) the corresponding damping as
a function of the frequency, omega = 2.4-4.0 rad/s.
    Tests with load:  P_loss(R,omega) = P_mech - P_load - P_coil   (box: interquartile range, whiskers: min-max,
                      line: median; squares: mean over all load resistances)
    Open circuit:     P_loss^oc(omega) = P_mech (no current)        (circles: mean of the repetitions)
    B_PTO^loss = 2 P_loss/(xi_BT*omega)^2
Colours: (a) red tones, (b) blue tones; open circuit in the darkest tone.
Size: 90 mm wide (single column, Elsevier), fonts 12 pt.
Usage: python3 fig_bench_losses.py [results_pto_reps.csv] [out_basename]"""
import sys, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
src = sys.argv[1] if len(sys.argv) > 1 else 'results_pto_reps.csv'
out = sys.argv[2] if len(sys.argv) > 2 else 'fig_bench_losses'
import os; os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
W_PAPER = [2.4, 2.8, 3.2, 3.6, 4.0]                                     # frequencies used in the paper [rad/s]
fams = {f.name for f in fm.fontManager.ttflist}
serif = next((f for f in ['Times New Roman', 'Liberation Serif'] if f in fams), 'serif')
plt.rcParams.update({'pdf.fonttype': 42, 'ps.fonttype': 42})
plt.rcParams.update({'font.family': serif, 'mathtext.fontset': 'stix', 'font.size': 12,
                     'axes.grid': True, 'axes.axisbelow': True, 'grid.color': '#e3e3e3', 'grid.linewidth': 0.6})
xi = 0.075
d = pd.read_csv(src); d = d[d.omega.round(1).isin(W_PAPER)]
d['B_loss'] = 2 * d.P_loss / (xi * d.omega)**2                     # B_loss = 2*P_loss/(xi_BT*omega)^2
L  = d[d.cond.str.match(r'R\d{4}')]; OC = d[d.cond == 'Coil']
omegas = sorted(d.omega.unique()); x = np.arange(1, len(omegas) + 1)
fig, axs = plt.subplots(2, 1, figsize=(3.54, 4.3), sharex=True, constrained_layout=True)   # single column of a paper
# panel: axis, variable, y label, y limits, y ticks, colours (box edge, box fill, mean, open circuit), legend labels
P = [(axs[0], 'P_loss', r'$P_{\mathrm{loss}}$ [W]', (0, 2.0), np.arange(0, 2.01, 0.5),
      ('#c0392b', '#f6c9c3', '#c0392b', '#7b1a10'),
      [r'$P_{\mathrm{loss}}(R,\omega)$', 'Mean', r'$P_{\mathrm{loss}}^{\mathrm{oc}}(\omega)$'],),
     (axs[1], 'B_loss', r'$B_{\mathrm{PTO}}^{\mathrm{loss}}$ [kg/s]', (0, 80), np.arange(0, 81, 20),
      ('#2f62b8', '#c6d7f2', '#2f62b8', '#12306e'),
      [r'$B_{\mathrm{PTO}}^{\mathrm{loss}}(R,\omega)$', 'Mean', r'$B_{\mathrm{PTO}}^{\mathrm{loss\ oc}}(\omega)$'])]
for ax, col, ylab, ylim, yt, (edge, fill, c_mean, c_oc), labs in P:
    data = [L.loc[L.omega == w, col].values for w in omegas]       # tests with load: P_loss = P_mech - P_load - P_coil
    ax.boxplot(data, positions=x, widths=0.4, whis=(0, 100), patch_artist=True,          # box: IQR, whiskers: min-max
               boxprops=dict(facecolor=fill, edgecolor=edge, lw=1.0), medianprops=dict(color=edge, lw=1.0),
               whiskerprops=dict(color=edge, lw=1.0), capprops=dict(color=edge, lw=1.0))
    ax.plot(x, [v.mean() for v in data], color=c_mean, marker='s', ms=5.5, lw=1.3)
    ax.plot(x, [OC.loc[OC.omega == w, col].mean() for w in omegas], color=c_oc, marker='o', ms=5.5, lw=1.5)  # open circuit
    ax.set_ylabel(ylab); ax.set_ylim(*ylim); ax.set_yticks(yt); ax.grid(axis='x', visible=False)
    h = [Patch(facecolor=fill, edgecolor=edge, label=labs[0]),
         Line2D([], [], color=c_mean, marker='s', ms=5.5, lw=1.3, label=labs[1]),
         Line2D([], [], color=c_oc, marker='o', ms=5.5, lw=1.5, label=labs[2])]
    ax.legend(handles=h, loc='lower center', bbox_to_anchor=(0.5, 1.0), ncol=3, frameon=True, edgecolor='black',
              fancybox=False, fontsize=12, handlelength=1.2, columnspacing=0.5, handletextpad=0.3, borderpad=0.3,
              borderaxespad=0.2)                                     # legend above each panel, one row
    ax.text(0.03, 0.95, '(a)' if col == 'P_loss' else '(b)', transform=ax.transAxes, ha='left', va='top')
axs[-1].set_xticks(x, [f'{w:.1f}' for w in omegas]); axs[-1].set_xlim(0.4, len(omegas) + 0.6)
axs[-1].set_xlabel(r'$\omega$ [rad/s]')
fig.savefig(out + '.pdf'); fig.savefig(out + '.png', dpi=220)
