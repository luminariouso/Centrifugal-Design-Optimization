#!/usr/bin/env python3
"""The figures of docs/23. python3 investigation/figures_exit.py stage.csv docs/figures
Plain matplotlib. Every number comes from stage.csv, verification/stage_analysis_check.py and exit_system.py."""
import math
import os
import sys

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Polygon

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import exit_system as X                                                                                                # noqa: E402
S = X.S; DEG = X.DEG
VANE, WHEEL, PATH, LIMIT, SECOND, GREY = '#1F5F99', '#C9C9C9', '#E8EEF4', '#B3421B', '#C98A00', '#6B6B6B'
STYLE = {'font.size': 9, 'axes.labelsize': 9, 'axes.titlesize': 9, 'legend.fontsize': 8, 'xtick.labelsize': 7, 'ytick.labelsize': 7, 'axes.spines.top': False, 'axes.spines.right': False,
         'legend.frameon': False, 'axes.titlelocation': 'left', 'savefig.dpi': 400, 'savefig.bbox': 'tight', 'lines.linewidth': 1.6, 'hatch.linewidth': 0.6}


def letter(ax, s, dx, dy=1.02): ax.text(dx, dy, s, transform=ax.transAxes, fontsize=10, fontweight='bold', va='bottom', ha='left')


def meridional(F, case='64/8', D=0.175, vanes=18, swirl=20.):
    """Meridional sections to scale: the system as sized now, and a crossover estimate inside D."""
    x = F[case]; d, gas, st, g, v, rows = S.load(x); mm = 1e3; b, zh, r2 = d['b2']*mm, d['zHub']*mm, d['r2']*mm; C = {n: np.array([x['geo.%s.%d' % (n, i)] for i in range(1, 42)])*mm for n in ('hub_z', 'hub_r', 'shr_z', 'shr_r')}
    ring = lambda zc, rc, a, t0, t1: [(zc - a*math.cos(t), rc + a*math.sin(t)) for t in np.linspace(t0, t1, 60)]; box = lambda z0, z1, r0, r1: [(z0, r0), (z1, r0), (z1, r1), (z0, r1)]
    fig, ax = plt.subplots(1, 2, figsize=(6.9, 4.55), sharey=True, layout='constrained', gridspec_kw=dict(width_ratios=[72, 96]))
    for a in ax:
        a.add_patch(Polygon(list(zip(C['hub_z'], C['hub_r'])) + list(zip(C['shr_z'], C['shr_r']))[::-1], fc=WHEEL, ec=GREY, lw=0.6)); a.axhline(0, color=GREY, lw=0.8, ls=(0, (8, 3, 2, 3)))
        a.axhline(500*D, color=LIMIT, lw=1.2, ls=(0, (4, 2))); a.set_aspect('equal'); a.set_xlabel('Axial position (mm)'); a.text(15, 31, 'impeller', ha='center', va='center')
    a = ax[0]; r3, r4 = g['r3']*mm, g['r4']*mm; zc = zh + g['Rch']*mm; Rc = g['Rch']*mm                         # bend centre at the hub wall, inner radius Rch
    a.add_patch(Polygon(box(zh - b, zh, r2, r3), fc=PATH, ec=GREY, lw=0.6)); a.add_patch(Polygon(box(zh - b, zh, r3, r4), fc=VANE, ec=GREY, lw=0.6)); a.add_patch(Polygon(ring(zc, r4, Rc + b, 0, math.pi/2) + ring(zc, r4, Rc, math.pi/2, 0), fc=PATH, ec=GREY, lw=0.6))
    z = zc; r0 = r4 + Rc
    for w in rows:
        q = w['chord']*mm*math.cos((w['bladeIn'] + w['bladeOut'])/2); a.add_patch(Polygon(box(z, z + 2, r0, r0 + b), fc=PATH, ec=GREY, lw=0.6)); a.add_patch(Polygon(box(z + 2, z + 2 + q, r0, r0 + b), fc=SECOND, ec=GREY, lw=0.6)); z += 2 + q
    a.add_patch(Polygon(box(z, z + 3, r0, r0 + b), fc=PATH, ec=GREY, lw=0.6)); a.set_xlim(-4, 72); a.set_ylim(-4, 118)
    a.annotate('radial vanes', (zh - b, r3 + 7), xytext=(-3, 0), textcoords='offset points', ha='right', va='center', color=VANE); a.annotate('two axial rows', (z - 5, r0), xytext=(0, -5), textcoords='offset points', ha='center', va='top', color='#8A5F00')
    a.text(-2, 500*D + 1.5, '175 mm\nengine diameter', color=LIMIT, ha='left', va='bottom', fontsize=8); a.set_ylabel('Radius (mm)'); a.set_title('As sized now: %.0f mm' % (2*(r0 + b)))
    a = ax[1]; s = st['entropy']; q3, p0, rcu, i = S.vane_inlet(gas, d, s, 1.06); ax_len, rb, Rm = X.crossover_length(gas, d, s, D, 1.0, swirl, vanes); q3 *= mm; rb *= mm; Ri = Rm*mm - b/2; zc = zh + Ri; rt = 500*D
    a.add_patch(Polygon(box(zh - b, zh, r2, q3), fc=PATH, ec=GREY, lw=0.6)); L = ax_len*mm
    a.add_patch(Polygon([(zh - b, q3), (zh - b, rb)] + ring(zc, rb, Ri + b, 0, math.pi/2) + [(zc + L, rt), (zc + L, rt - b)] + ring(zc, rb, Ri, math.pi/2, 0) + [(zh, q3)], fc=VANE, ec=GREY, lw=0.6)); a.add_patch(Polygon(box(zc + L, zc + L + 3, rt - b, rt), fc=PATH, ec=GREY, lw=0.6))
    a.annotate('one vane row\nthrough the bend,\n%d vanes, %.0f mm\nof it axial' % (vanes, L), (zc + 6, rt - b), xytext=(0, -5), textcoords='offset points', ha='left', va='top', color=VANE); a.set_xlim(-4, 96); a.set_title('Crossover, first estimate: %.0f mm' % (1e3*D))
    letter(ax[0], 'a', -0.2); letter(ax[1], 'b', -0.06); return fig


def criteria(F):
    """a: incidence between choke and stall. b: smallest outer diameter against area ratio."""
    fig, (a, c) = plt.subplots(1, 2, figsize=(6.9, 3.5), layout='constrained', gridspec_kw=dict(width_ratios=[1, 1.05])); R = [q for q in X.window_rows(F) if q['reading'] == 'entropy' or q['case'] == '62/8'][::-1]
    for y, q in enumerate(R):
        k, e, t = q['choke'], q['loss'], q['stall']; a.barh(y, min(e, t) - k, left=k, height=0.46, color='#D9D9D9', edgecolor=GREY, lw=0.5)
        if t > e: a.barh(y, t - e, left=e, height=0.46, color=VANE, edgecolor=GREY, lw=0.5)
        a.plot(q['sized'], y, marker='D', ms=5.5, color=LIMIT, mec='k', mew=0.5, ls='none', zorder=4)
    names = {'62/8': '62°/8°\nsensitivity reading', '64/8 vaned': '64°/8°\nwheel for vanes'}; a.set_yticks(range(len(R))); a.set_yticklabels([names.get(q['case'], q['case'].replace('/', '°/') + '°') for q in R])
    a.set_xlabel('Incidence on the vanes (°)'); a.set_xlim(-4.3, 4); a.set_ylim(-0.55, len(R) + 0.1); n = len(R) - 2; t = len(R) - 0.62
    a.text(-2.2, t, 'choking loss', fontsize=8, color=GREY, va='bottom', ha='center'); a.text(1.9, t, 'stalled', fontsize=8, va='bottom', ha='center'); a.annotate('as sized', (R[n]['sized'], n), xytext=(7, 0), textcoords='offset points', va='center', fontsize=8, color=LIMIT)
    a.annotate('free of both', ((R[0]['loss'] + R[0]['stall'])/2, 0.23), xytext=(0, 3), textcoords='offset points', ha='center', fontsize=8, color=VANE)
    for n, col in (('64/8', GREY), ('64/8 vaned', VANE)):
        d, gas, st, g, v, rows = S.load(F[n])
        for rule, ls in ((X.RULES[0], '-'), (X.RULES[2], (0, (4, 2)))): c.plot(np.array(X.smallest(gas, d, st['entropy'], rule)[1])*1e3, X.AREAS, color=col, ls=ls, marker='o', ms=3)
        AR = g['r4']*math.sin(g['beta4'])/(g['r3']*math.sin(g['beta3'])); c.plot(1e3*F[n]['out.g.diameter'], AR, marker='D', ms=5.5, color=LIMIT, mec='k', mew=0.5, ls='none', zorder=4)
    c.axvline(175, color=LIMIT, lw=1.2, ls=(0, (1, 1.5))); c.text(176.5, 2.44, '175 mm\nengine', color=LIMIT, fontsize=8, va='top'); c.set_xlim(171, 274); c.set_ylim(1.14, 2.48); c.set_xlabel('Smallest outer gas-path diameter (mm)'); c.set_ylabel('Area ratio of the vanes')
    c.text(234, 2.07, 'wheel for vanes', color=VANE, fontsize=8); c.text(240, 1.33, 'wheel for a\nvaneless diffuser', color=GREY, fontsize=8, va='center'); c.annotate('as sized', (1e3*F['64/8 vaned']['out.g.diameter'], 1.6), xytext=(6, 5), textcoords='offset points', fontsize=8, color=LIMIT)
    fig.legend(handles=[plt.Line2D([], [], color='k', ls='-', label='limits of Aungier (2000)'), plt.Line2D([], [], color='k', ls=(0, (4, 2)), label='most compact values of Casey and Robinson (2021)')], loc='outside lower center', ncols=2)
    letter(a, 'a', -0.33); letter(c, 'b', -0.14); return fig, a, c


if __name__ == '__main__':
    matplotlib.use('Agg'); plt.rcParams.update(STYLE); F = S.read(sys.argv[1]); out = sys.argv[2]
    meridional(F).savefig(os.path.join(out, '23_meridional.png')); criteria(F)[0].savefig(os.path.join(out, '23_criteria.png'))
