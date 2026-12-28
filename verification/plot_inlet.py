#!/usr/bin/env python3
"""Figure of docs/12. (a) requested and built incidence over the leading edge; (b) both sides of the HYPOTHETICAL
meridional form of Aungier (1995) Eq. (12), which is not the printed equation. JetCat mode 1, 14 blades, D1-D4 + D6.
Usage: python3 plot_inlet.py inlet_reference.json ../docs/figures/12_inlet_angles.png"""
import json, math, sys
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
d = json.load(open(sys.argv[1]))
plt.rcParams.update({'font.size': 9, 'axes.titlesize': 9, 'axes.titlelocation': 'left', 'axes.labelsize': 9, 'xtick.labelsize': 7, 'ytick.labelsize': 7,
                     'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False, 'savefig.dpi': 400, 'savefig.bbox': 'tight'})
REQ, GEN, BND = '#0072B2', '#D55E00', '#4D4D4D'

def lines(c):
    """incidence over the leading-edge radius: Schiff (3.54), and the closed form for a blade of straight lines"""
    om = 2*math.pi*c['N']/60; Cm = om*c['r1m']/math.tan(math.radians(c['alpha1p']))
    r = np.linspace(c['r1h'], c['r1s'], 200); f = (r-c['r1h'])/(c['r1s']-c['r1h']); flow = -np.degrees(np.arctan(om*r/Cm))
    req = np.degrees(c['beta1h']+f*(c['beta1s']-c['beta1h'])); q = c['slope']
    gen = np.degrees(np.arctan(((1-f)*math.tan(c['beta1h'])+f*q*math.tan(c['beta1s']))/((1-f)+f*q)))
    return 1e3*r, req-flow, gen-flow

fig, (a, b) = plt.subplots(1, 2, figsize=(7.0, 3.2), layout='constrained')
for c in (d['H'], d['A']):
    r, i, g = lines(c); m = 1e3*c['r1m']
    a.plot(r, i, color=REQ, lw=1.6); a.plot(r, g, color=GEN, lw=1.6, ls=(0, (4, 2)))
    a.plot(m, c['i_req'], 'o', color=REQ, ms=5); a.plot(m, c['i_gen'], 's', color=GEN, ms=5)
a.text(28.5, 8.6, 'D7 on (hypothesis), +5.83° requested', fontsize=8, ha='center', va='center')
a.text(29, -5.4, 'D7 off, 0° requested', fontsize=8, ha='center', va='center')
a.set(xlabel='leading-edge radius (mm)', ylabel='incidence (°)', xlim=(11, 47), ylim=(-12, 10), yticks=[-10, -5, 0, 5, 10])
a.set_title('Requested and built incidence')
s = np.array(d['sweep'])                                                                    # manual incidence, D7 off
b.plot(s[:, 0], s[:, 2], '-o', color=REQ, ms=3.5, lw=1.4, label='requested angle')
b.plot(s[:, 0], s[:, 3], ls=(0, (4, 2)), marker='s', color=GEN, ms=3.5, lw=1.4, label='built blade')
b.plot(s[:, 0], s[:, 4], color=BND, lw=1.4, ls=':', label=r'right side with $C_{m1}$ (hypothesis)')


def crossing(y):
    """requested incidence at which a left side meets the right side of the same manual run: cubic through the 13 runs"""
    c = np.polynomial.Polynomial.fit(s[:, 0], y-s[:, 4], 3); x = [z.real for z in c.roots() if abs(z.imag) < 1e-9 and 0 < z.real < 12]
    return x[0], np.interp(x[0], s[:, 0], s[:, 4])


for y, ref, ha in ((s[:, 2], d['H']['i_req'], 'right'), (s[:, 3], d['U']['i_req'], 'left')):
    x, v = crossing(y); print(f'crossing at {x:.4f} deg requested, right side {v:.5f}; solved design {ref:.4f} deg'); assert abs(x-ref) < .01
    b.plot([x, x], [.455, v], color='#999999', lw=.8, zorder=0); b.plot(x, v, 'o', mfc='white', mec='black', ms=7, mew=1.2, zorder=5)
    b.text(x+(-.2 if ha == 'right' else .2), .458, f'{x:.2f}°', fontsize=8, ha=ha, va='bottom')
b.set(xlabel='requested mean incidence, manual input (°)', ylabel=r'$\cos\beta_1$ and $1.2\,C_{m1}/a_1^{*\prime}$ (dimensionless)', xlim=(-.5, 12.5), ylim=(.455, .70), xticks=[0, 3, 6, 9, 12])
b.set_title('Hypothetical meridional form of Eq. (12)')
fig.legend(*b.get_legend_handles_labels(), loc='outside lower center', ncols=3, fontsize=8)
a.text(-.15, 1.02, 'a', transform=a.transAxes, weight='bold', size=10); b.text(-.2, 1.02, 'b', transform=b.transAxes, weight='bold', size=10)
fig.savefig(sys.argv[2])
