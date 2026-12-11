import sys, numpy as np, scipy.io as sio, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import os
R = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(R, '..', '..'))
BEMDIR = f'{ROOT}/numerical/bem_capytaine/EcoData/St3_RAO_Power_Bench/Exp_001'   # output of St3_RAO_Power_Bench.py
WSDIR = f'{ROOT}/numerical/wecsim'                                                # outputs of Import_OC.m / Import_R1.m
EXPDIR, FIGDIR = f'{ROOT}/experimental/tank', f'{ROOT}/figures/generated'
os.makedirs(FIGDIR, exist_ok=True)
plt.rcParams.update({'font.family': 'serif', 'font.serif': ['Liberation Serif'], 'mathtext.fontset': 'stix',
                     'font.size': 10, 'pdf.fonttype': 42, 'axes.linewidth': 0.8,
                     'xtick.direction': 'out', 'ytick.direction': 'out'})
B = sio.loadmat(f'{BEMDIR}/Exp_001_RAO_Power_Bench_summary.mat')
WS = {k: sio.loadmat(f'{WSDIR}/WECSim_{k}/WECSIM_values_{k}.mat') for k in ['OC', 'R1']}
f = lambda d, k: np.ravel(d[k]).astype(float)
w = f(B, 'frequencies')
# Experimental mean and standard deviation of the three repetitions (Tables B.7 and B.8 of the paper)
import pandas as pd
TAB = {}
for k in ['OC', 'R1']:
    d = pd.read_csv(f'{EXPDIR}/tank_results_{k}.csv')
    TAB[k] = dict(H=d.H_mean_cm, sH=d.H_std_cm, RAO=d.RAO_rel_mean_m_m, sRAO=d.RAO_rel_std_m_m,
                  Pl=d.P_load_mean_W, sPl=d.P_load_std_W)
def rexp(k):
    T = {q: np.array(v) for q, v in TAB[k].items()}
    z = T['H'] / 200                                           # wave amplitude [m]
    Pn = T['Pl'] / z**2                                        # P_load / zeta^2 [W/m^2]
    sPn = Pn * np.sqrt((T['sPl'] / np.where(T['Pl'] > 0, T['Pl'], 1))**2 + (2 * T['sH'] / T['H'])**2)  # first-order propagation
    return dict(w=np.array([2.4, 2.8, 3.2, 3.6, 4.0]), RAO=T['RAO'], sRAO=T['sRAO'], Pl=Pn, sPl=sPn)
CM, CE = (0.18, 0.36, 0.70), (0.80, 0.22, 0.15)
dk = lambda c: tuple(0.65 * np.array(c))
YL = {'OC': (0, 300, 50), 'R1': (0, 500, 100)}
cm = 1 / 2.54
def style(a, yl, yt, lab):
    a.set_xlim(2, 4.5); a.set_xticks(np.arange(2, 4.51, .5)); a.set_ylim(*yl); a.set_yticks(yt)
    a.xaxis.set_major_formatter('{x:.1f}')
    a.grid(color='0.8', lw=0.6); a.set_axisbelow(True)
    if lab: a.text(0.035, 0.95, lab, transform=a.transAxes, va='top', fontsize=11,
           bbox=dict(fc='w', ec='none', pad=1))
    a.set_xlabel(r'$\omega$ [rad/s]')
def legend(fig, ncol=3):
    h = [Line2D([], [], color=CM, lw=1.4), Line2D([], [], ls='', marker='s', color=CM, mfc='w', ms=6, mew=1.1),
         Line2D([], [], color=dk(CM), marker='o', ls='', ms=5.5)]
    lg = fig.legend(h, ['BEM', 'WEC-Sim', 'Experiment'], loc='upper center', ncol=ncol, frameon=True, fancybox=False,
                    edgecolor='0.2', borderpad=0.4, handlelength=1.8, columnspacing=1.2)
    lg.get_frame().set_linewidth(0.8)
def rao(a, k, lab):
    W = WS[k]; E = rexp(k)
    a.plot(w, f(B, f'{k}_RAO_relative_abs'), '-', color=CM, lw=1.4)
    a.plot(f(W, 'w'), f(W, f'{k}_pos_norm'), 's', color=CM, mfc='w', ms=6, mew=1.1)
    a.errorbar(E['w'], E['RAO'], yerr=E['sRAO'], fmt='o', color=dk(CM), ms=5.5, capsize=3, elinewidth=1)
    style(a, (0, 1.2), np.arange(0, 1.21, .2), lab); a.set_ylabel(r'$|\xi_{\mathrm{rel}}|/\zeta$ [m/m]')
# Open circuit: relative motion RAO only (single panel, 8.5 cm wide)
fig, a = plt.subplots(figsize=(8.5 * cm, 7.5 * cm))
rao(a, 'OC', '')
legend(fig)
fig.tight_layout(rect=(0, 0, 1, 0.88))
fig.savefig(f'{FIGDIR}/fig_tank_open_circuit.pdf'); fig.savefig(f'{FIGDIR}/fig_tank_open_circuit.png', dpi=300)
# R = 1 ohm: (a) relative motion RAO, (b) normalized power delivered to the load
fig, ax = plt.subplots(1, 2, figsize=(17 * cm, 7.5 * cm))
rao(ax[0], 'R1', '(a)')
a = ax[1]; W = WS['R1']; E = rexp('R1')
a.plot(w, f(B, 'R1_P_load'), '-', color=CM, lw=1.4)
a.plot(f(W, 'w'), f(W, 'R1_Pload_norm'), 's', color=CM, mfc='w', ms=6, mew=1.1)
a.errorbar(E['w'], E['Pl'], yerr=E['sPl'], fmt='o', color=dk(CM), ms=5.5, capsize=3, elinewidth=1)
style(a, (0, 100), np.arange(0, 101, 20), '(b)'); a.set_ylabel(r'$P_{\mathrm{load}}/\zeta^2$ [W/m$^2$]')
legend(fig)
fig.tight_layout(rect=(0, 0, 1, 0.88), w_pad=1.5)
fig.savefig(f'{FIGDIR}/fig_tank_load.pdf'); fig.savefig(f'{FIGDIR}/fig_tank_load.png', dpi=300)
