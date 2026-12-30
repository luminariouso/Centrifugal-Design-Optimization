#!/usr/bin/env python3
"""The figures of docs/14 and docs/15. python3 figures.py designs1.json map.json map_D6.json ../docs/figures
Plain matplotlib; every number comes from impeller1d.py and investigate.py."""
import copy
import json
import math
import os
import sys
import numpy as np
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import impeller1d as I
from investigate import span

deg = I.DEG
A, B, C, GREY, GOLD = '#B3421B', '#5A8F3C', '#1F5F99', '#6B6B6B', '#C98A00'
STYLE = {'font.size': 9, 'axes.labelsize': 9, 'axes.titlesize': 9, 'legend.fontsize': 8, 'xtick.labelsize': 7, 'ytick.labelsize': 7, 'axes.spines.top': False,
         'axes.spines.right': False, 'legend.frameon': False, 'axes.titlelocation': 'left', 'savefig.dpi': 400, 'savefig.bbox': 'tight', 'lines.linewidth': 1.6}


def letter(ax, s, dx): ax.text(dx, 1.02, s, transform=ax.transAxes, fontsize=10, fontweight='bold', va='bottom', ha='left')


def quarters(a): a.set_xticks([0, .25, .5, .75, 1]); a.set_xticklabels(['0', '0.25', '0.5', '0.75', '1'])


def incidence(D):
    P = {k: I.Impeller(D['M1_' + k]) for k in 'ABC'}; U = {k: P[k].upstream() for k in 'ABC'}; f = np.linspace(0, 1, 161)
    bl = lambda p: np.array([float(p.beta_le(p.rh + x*(p.rs - p.rh))) for x in f])/deg
    fl = lambda p: p.flow(p.rh + f*(p.rs - p.rh))['alpha']/deg
    S = lambda q, m: float(q.stanitz(q.rrms, float(q.beta_le(q.rrms)), m))
    names = ['Aungier 2000 (5-27), with metal term\nvelocities between the blades', 'Aungier, as Kovář (14)–(17)\nvelocities between the blades', 'Aungier, as Kovář (14)–(17)\nvelocities ahead of the blades', 'Aungier 2000 (5-27), with metal term\nvelocities ahead of the blades',
             'Stanitz, compressible\n(package velocities, no blockage term)', 'Stanitz, incompressible, Galvas (B40)\nvelocities ahead of the blades']
    L = {k: [P[k].aungier_total(metal=True)[0], P[k].aungier_total()[0], U[k].aungier_total()[0], U[k].aungier_total(metal=True)[0], S(P[k], 'none'), S(U[k], 'tangential')] for k in 'ABC'}
    fig = plt.figure(figsize=(6.95, 7.1), layout='constrained'); gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.35], wspace=0.1); a1, a2, a3 = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, :])
    a1.plot(f, -bl(P['A']), color=A, lw=1.8, label='blade, case A'); a1.plot(f, -bl(P['C']), color=C, lw=1.8, ls='--', label='blade, case C')
    a1.plot(f, -fl(P['A']), color='k', lw=1.1, label='flow between'); a1.plot(f, -fl(U['A']), color='k', lw=1.1, ls=':', label='flow ahead')
    a1.set_ylabel('Angle from meridional (°)'); a1.margins(0.04)
    for k, c, s in (('A', A, '-'), ('C', C, '--')): a2.plot(f, bl(P[k]) - fl(P[k]), color=c, lw=1.8, ls=s); a2.plot(f, bl(P[k]) - fl(U[k]), color=c, lw=0.9, ls=s)
    x = float(P['A'].span(P['A'].rrms)); a2.axhline(0, color=GREY, lw=0.7); a2.axvline(x, ymax=0.86, color=GREY, lw=0.7, ls=(0, (2, 2))); a2.text(x, 8.1, 'RMS radius', ha='center', va='center', fontsize=8, color=GREY)
    a2.set_ylim(-12.2, 9.8); a2.set_xlim(-0.03, 1.03); a2.set_yticks([-10, -5, 0, 5]); a2.set_yticklabels(['−10', '−5', '0', '+5']); a2.set_ylabel('Generated incidence (°)')
    h2 = [Line2D([], [], color=A, lw=1.8, label='case A'), Line2D([], [], color=C, lw=1.8, ls='--', label='case C'), Line2D([], [], color=GREY, lw=1.8, label='flow between'), Line2D([], [], color=GREY, lw=0.9, label='flow ahead')]
    for a, h in ((a1, a1.get_legend_handles_labels()[0]), (a2, h2)): quarters(a); a.set_xlabel('Fraction of the span, hub to shroud'); a.legend(handles=h, loc='upper center', bbox_to_anchor=(0.5, -0.24), ncol=2, columnspacing=1.2, handlelength=1.8)
    y = np.arange(len(names))[::-1]
    for k, m, c, dy in (('A', 'o', A, .3), ('B', 's', B, 0), ('C', 'D', C, -.3)):
        v = np.array(L[k]); vv = np.where(v < 0.5, 0.5, v); a3.scatter(vv, y + dy, marker=m, s=24, color=c, label=f'case {k}', zorder=3)
        for p, q, t in zip(vv, y + dy, v): a3.annotate('< 0.1' if t < 0.1 else (f'{t:.1f}' if t < 100 else f'{t:.0f}'), (p, q), xytext=(6, 0), textcoords='offset points', va='center', fontsize=7)
    a3.set_xscale('log'); a3.set_xlim(0.35, 9000); a3.set_xticks([1, 10, 100, 1000]); a3.set_xticklabels(['1', '10', '100', '1000']); a3.minorticks_off(); a3.set_ylim(-0.6, len(names) - 0.4)
    for q in y[:-1]: a3.axhline(q - 0.5, color='#EEEEEE', lw=0.6, zorder=0)
    a3.set_yticks(y); a3.set_yticklabels(names, fontsize=8); a3.set_xlabel('Incidence loss (J/kg, log scale)'); a3.grid(axis='x', lw=0.4, color='#DDDDDD'); a3.set_axisbelow(True); a3.legend(loc='upper center', bbox_to_anchor=(0.5, 1.12), ncol=3)
    letter(a1, 'a', -0.14); letter(a2, 'b', -0.14); letter(a3, 'c', -0.06)
    return fig


def passage(D):
    d = D['M1_A']; p = I.Impeller(d); z = p.zeta; fig, ax = plt.subplots(1, 3, figsize=(7.05, 3.3), layout='constrained', gridspec_kw=dict(width_ratios=[1, 1, 0.9])); top = 0
    for t, how, c, s, l in (('as generated', 0, A, '-', 1.8), ('thickness held at its leading-edge value', 1, GOLD, '--', 1.4), ('no blade metal', 2, B, ':', 1.6)):
        v = copy.copy(p)
        if how == 1: v.tH, v.tS = np.full_like(p.tH, p.tH[0]), np.full_like(p.tS, p.tS[0])
        if how == 2: v.tH, v.tS = 0*p.tH, 0*p.tS
        q = I.Passage(v); cap = q.capacity()[:, 0]/p.m; top = max(top, cap.max())
        ax[0].plot(z, 1e6*q.areas()[2], color=c, ls=s, lw=l, label='case A, ' + t); ax[1].plot(z, cap, color=c, ls=s, lw=l)
    pc = I.Impeller(D['M1_C']); ax[1].plot(z, I.Passage(pc).capacity()[:, 0]/pc.m, color=C, lw=1.2, label='case C, as generated')
    ax[1].axhline(1, color='k', lw=0.8); ax[1].text(0.98, 0.985, 'duty, 0.90 kg/s', ha='right', va='top', fontsize=8); ax[0].set_ylim(1500, 3950); ax[1].set_ylim(0.7, 1.05*top)
    ax[0].set_ylabel('Area normal to relative flow (mm²)'); ax[1].set_ylabel('Largest flow of the section / duty')
    for a in ax[:2]: a.set_xlabel('Fraction of blade length'); a.margins(0.04); quarters(a)
    g = d['geom']; zh, rh, zs, rs = (1e3*np.ravel(g[k]) for k in ('hub_z', 'hub_r', 'shr_z', 'shr_r')); k = int(rs.argmin())
    ax[2].plot(zh, rh, color='k', lw=1.4); ax[2].plot(zs, rs, color=A, lw=1.8); ax[2].axhline(rs[0], color=GREY, lw=0.7, ls=(0, (3, 2)))
    ax[2].annotate(f'{rs[0] - rs[k]:.1f} mm below\ninlet radius', (zs[k], rs[k]), xytext=(zs[k] + 1, rs[k] - 9), ha='center', va='top', fontsize=8, arrowprops=dict(arrowstyle='-', lw=0.6))
    ax[2].text(zh[45] + 1, rh[45] - 1, 'hub', fontsize=8, va='top'); ax[2].text(zs[0] + 0.5, rs[0] + 1.2, 'shroud', fontsize=8, color=A); ax[2].set_aspect('equal'); ax[2].margins(0.05); ax[2].set_xlabel('Axial position (mm)'); ax[2].set_ylabel('Radius (mm)')
    fig.legend(*[x + y for x, y in zip(ax[0].get_legend_handles_labels(), ax[1].get_legend_handles_labels())], loc='outside lower center', ncols=2, columnspacing=1.5)
    for a, s in zip(ax, 'abc'): letter(a, s, -0.24)
    return fig


def local(D):
    p = I.Impeller(D['M1_A']); q = I.Passage(p); cap = q.capacity(); s = q.solve(.98*cap[:, 0].min(), cap); m = int(np.argmin(abs(q.f - float(p.span(p.rrms)))))
    fig, ax = plt.subplots(1, 3, figsize=(7.05, 2.9), layout='constrained')
    for i, t, c, l in ((0, 'hub', 'k', ':'), (m, 'RMS radius', C, '--'), (-1, 'shroud', A, '-')):
        for a, y in zip(ax, (-q.beta[i]/deg, s['M'][i], s['dW'][i]/s['W'][i])): a.plot(p.zeta, y, color=c, ls=l, lw=1.6, label=t)
    ax[1].axhline(1, color=GREY, lw=0.7); ax[2].axhline(0, color=GREY, lw=0.7)
    for a, t, k in zip(ax, ('Blade angle from meridional (°)', 'Relative Mach number', 'Blade loading ΔW / W'), 'abc'): a.set_ylabel(t); a.set_xlabel('Fraction of blade length'); a.margins(0.04); quarters(a); letter(a, k, -0.2)
    fig.legend(*ax[0].get_legend_handles_labels(), loc='outside lower center', ncols=3)
    return fig


def transonic(D):
    p = I.Impeller(D['M1_A']); u = p.upstream(); f = np.linspace(0, 1, 201); r = p.rh + f*(p.rs - p.rh); fig, ax = plt.subplots(1, 2, figsize=(7.05, 3.7), layout='constrained')
    for q, l, t, o in ((p, '-', 'between the blades (package)', (-10, 3)), (u, ':', 'ahead of the blades', (4, -21))):
        ax[0].plot(f, q.flow(r)['M'], color='k', lw=1.4, ls=l, label=t); v = float(q.flow(p.rs)['M']); ax[0].annotate(f'{v:.2f}', (1, v), xytext=o, textcoords='offset points', ha='right', fontsize=8)
    ax[0].axhline(1, color=GREY, lw=0.7); ax[0].set_ylabel('Relative Mach number at the inlet')
    s = span(p, u, np.ravel(D['M1_A']['throat']['width'])); p6 = I.Impeller(D['M1_A_D6']); s6 = span(p6, p6.upstream(), np.ravel(D['M1_A_D6']['throat']['width'])); k = np.isfinite(s['K'])
    ax[1].plot(s['f'], s['con'], color=A, lw=1.8, marker='o', ms=3.2, label='case A: throat width / stream width'); ax[1].plot(s6['f'], s6['con'], color=GOLD, lw=1.4, ls='--', marker='s', ms=3, label='the same with the D6 blade (sensitivity case)')
    ax[1].plot(s['f'], s['crit'], color='k', lw=1.4, label='smallest that passes the flow, no loss'); ax[1].plot(s['f'][k], s['K'][k], color=C, lw=1.6, ls='-.', label='smallest that can swallow the shock')
    ax[1].set_ylabel('Width ratio'); ax[1].set_ylim(0.58, 1.02)
    for a, t in zip(ax, 'ab'): a.set_xlabel('Fraction of the span, hub to shroud'); a.margins(x=0.04); quarters(a); a.legend(loc='upper center', bbox_to_anchor=(0.45, -0.18)); letter(a, t, -0.14)
    return fig


def feasibility(M1, M6):
    aa, ii = sorted({q['alpha1p'] for q in M1}), sorted({q['i_req'] for q in M1}); N = lambda x: np.nan if x is None else x
    G = lambda M, k: np.array([[N(next(q for q in M if q['alpha1p'] == a and q['i_req'] == i)[k]) for a in aa] for i in ii], float)
    fig, ax = plt.subplots(1, 2, figsize=(7.05, 4.0), layout='constrained', sharey=True)
    for a, M, t, s in ((ax[0], M1, 'Blade thickness of the package', 'a'), (ax[1], M6, 'Thinner D6 blade, sensitivity case', 'b')):
        m, g, z, w = 100*G(M, 'margin'), G(M, 'ratioGen'), G(M, 'ratioSiz'), G(M, 'stall_gen'); im = a.contourf(aa, ii, m, levels=np.arange(-16, 25, 2), cmap='PuOr', norm=TwoSlopeNorm(vmin=-16, vcenter=0, vmax=24), extend='both')
        a.contour(aa, ii, m, levels=[0], colors='k', linewidths=1.8); a.contour(aa, ii, g, levels=[1.0], colors='k', linewidths=1.2, linestyles='--'); a.contour(aa, ii, z, levels=[1.0], colors=GREY, linewidths=1.2, linestyles=[(0, (1, 1.5))])
        a.contour(aa, ii, g, levels=[1.1], colors=C, linewidths=1.6, linestyles='-.')
        if np.nanmax(w) > 1.75: a.contour(aa, ii, np.where(np.isfinite(w), w, 1.0), levels=[1.75], colors=A, linewidths=1.6, linestyles='-')
        a.plot([54.23], [0], marker='D', color='white', mec='k', ms=6, ls='none', clip_on=False, zorder=5)
        a.set_title(t); a.set_xlabel('Inlet flow angle at the mean radius (°)'); a.set_xticks(aa[::2]); a.set_xticklabels([f'{x:g}' for x in aa[::2]]); letter(a, s, -0.13)
    ax[0].plot([62, 62, 64, 62, 64], [6, 8, 8, 10, 14], marker='o', color='k', ms=4, ls='none', clip_on=False, zorder=5); ax[0].set_ylabel('Requested mean incidence (°)'); ax[0].set_yticks(ii); ax[0].set_yticklabels([f'{x:g}' for x in ii])
    fig.colorbar(im, ax=ax, shrink=0.95, ticks=[-16, -8, 0, 8, 16, 24]).set_label('Geometric throat margin (%)')
    L = lambda t, **k: Line2D([], [], label=t, **k)
    fig.legend(handles=[L('geometric margin 0', color='k', lw=1.8), L('generated contraction ratio 1.0', color='k', lw=1.2, ls='--'), L('sizing contraction ratio 1.0', color=GREY, lw=1.2, ls=(0, (1, 1.5))),
                        L('generated ratio 1.1, no choking loss', color=C, lw=1.6, ls='-.'), L('inducer stall, W1s/Wth = 1.75 (generated)', color=A, lw=1.6), L('reference design, mode 3', marker='D', color='white', mec='k', ls='none', ms=6), L('points studied in detail', marker='o', color='k', ls='none', ms=4)], loc='outside lower center', ncols=2, columnspacing=1.5)
    return fig


def throatAreas(M1):
    """docs/15: the three throat capacities and the stall ratio that belongs to each, against the requested incidence."""
    fig, ax = plt.subplots(2, 2, figsize=(7.05, 5.2), layout='constrained', sharex=True, sharey='row'); N = lambda x: np.nan if x is None else x
    for j, al in enumerate((62, 64)):
        Q = sorted((q for q in M1 if q['alpha1p'] == al), key=lambda q: q['i_req']); x = [q['i_req'] for q in Q]
        for k, t, c, m, l in (('Geo', 'geometric, no contraction', GREY, '^', ':'), ('Gen', 'generated blade angle', A, 'o', '-'), ('Siz', 'sizing blade angle', C, 's', '--')):
            ax[0, j].plot(x, [q['ratio' + k] for q in Q], color=c, marker=m, ms=4, ls=l, label=t); ax[1, j].plot(x, [N(q['stall_' + k.lower()]) for q in Q], color=c, marker=m, ms=4, ls=l)
        for y, w in ((1.0, 'chokes below 1'), (1.1, 'no choking loss from 1.1')): ax[0, j].axhline(y, color='k', lw=0.8); ax[0, j].text(0 if y > 1 else 14, y + 0.006 if y > 1 else y - 0.008, w, ha='left' if y > 1 else 'right', va='bottom' if y > 1 else 'top', fontsize=8)
        ax[1, j].axhline(1.75, color='k', lw=0.8); ax[1, j].text(0, 1.765, 'inducer stall from 1.75', fontsize=8, va='bottom'); ax[0, j].set_title(f'Inlet flow angle {al}°'); ax[1, j].set_xlabel('Requested mean incidence (°)'); ax[1, j].set_xticks(x); ax[1, j].set_xticklabels([f'{v:g}' for v in x])
    ax[0, 0].set_ylabel('Throat capacity / flow needed'); ax[1, 0].set_ylabel('$W_{1s}/W_{th}$'); ax[0, 0].margins(0.05); ax[1, 0].set_ylim(1.2, 1.9)
    for a, t in zip(ax.flat, 'abcd'): letter(a, t, -0.13)
    fig.legend(handles=ax[0, 0].get_legend_handles_labels()[0], loc='outside lower center', ncols=3)
    return fig

if __name__ == '__main__':
    plt.rcParams.update(STYLE); D = I.load(sys.argv[1]); M = [json.load(open(x)) for x in sys.argv[2:4]]; out = sys.argv[4]
    for n, fig in (('14_incidence', incidence(D)), ('14_passage', passage(D)), ('14_local', local(D)), ('14_transonic', transonic(D)), ('14_feasibility', feasibility(*M)), ('15_throat_areas', throatAreas(M[0]))):
        fig.savefig(os.path.join(out, n + '.png')); plt.close(fig); print(n)
