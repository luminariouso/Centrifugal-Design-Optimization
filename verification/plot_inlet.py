#!/usr/bin/env python3
"""Figure of docs/12: requested against generated incidence, and both sides of Aungier (1995) Eq. (12).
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
a.text(28.5, 8.6, 'with D7 on the requested angle', fontsize=8, ha='center', va='center')
a.text(29, -5.2, 'D7 off, 0° requested', fontsize=8, ha='center', va='center')
a.set(xlabel='leading-edge radius (mm)', ylabel='incidence (°)', xlim=(11, 47), ylim=(-12, 10), yticks=[-10, -5, 0, 5, 10])
a.set_title('The built blade has less incidence')
s = np.array(d['sweep'])
b.plot(s[:, 0], s[:, 2], '-o', color=REQ, ms=3.5, lw=1.4, label='requested angle, Schiff (3.54)')
b.plot(s[:, 0], s[:, 3], ls=(0, (4, 2)), marker='s', color=GEN, ms=3.5, lw=1.4, label='generated blade')
b.plot(s[:, 0], s[:, 4], color=BND, lw=1.4, ls=':', label='right side with $C_{m1}$ (HYPOTHESIS)')
for x in (d['H']['i_req'], d['U']['i_req']): b.plot([x, x], [.455, .584], color='#999999', lw=.8, zorder=0)
b.text(d['H']['i_req']-.15, .458, '5.8°', fontsize=8, ha='right', va='bottom'); b.text(d['U']['i_req']+.15, .458, '8.9°', fontsize=8, ha='left', va='bottom')
b.set(xlabel='requested mean incidence (°)', ylabel='sides of Aungier (1995) Eq. (12)', xlim=(-.5, 12.5), ylim=(.455, .70), xticks=[0, 3, 6, 9, 12])
b.set_title('It meets the hypothetical bound 3° later')
fig.legend(*b.get_legend_handles_labels(), loc='outside lower center', ncols=3, fontsize=8)
a.text(-.15, 1.02, 'a', transform=a.transAxes, weight='bold', size=10); b.text(-.2, 1.02, 'b', transform=b.transAxes, weight='bold', size=10)
fig.savefig(sys.argv[2])
