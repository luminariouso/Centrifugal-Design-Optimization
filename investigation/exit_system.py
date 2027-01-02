#!/usr/bin/env python3
"""Numbers of docs/23: why the vane angles are high, what the model terms are worth, which criteria set the diameter, what a crossover needs.

    octave-cli --eval "addpath('verification'); dumpStageAnalysis('stage.csv');"
    python3 investigation/exit_system.py stage.csv [part ...]        parts: angle window incidence terms packaging crossover vaneless

Diagnosis only. Nothing is selected, resized or fed back into the package. The flow functions come from verification/stage_analysis_check.py, which
is checked against the MATLAB files. Equation numbers and pages: Aungier (2000), unless C&R (Casey and Robinson 2021) is named. Angles from the
tangent, as in his chapters 5, 6 and 9."""
import math
import os
import sys

import numpy as np
from scipy.optimize import brentq

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'verification'))
import stage_analysis_check as S                                                                                       # noqa: E402

DEG = 180/math.pi


def wheels(F):
    for n, x in F.items():
        d, gas, st, g, v, rows = S.load(x); yield n, x, d, gas, st, g, v, rows


def built(d, r3, r4, Z, beta3, beta4): return S.Vane(r3, r4, d['b2'], d['b2'], Z, beta3, beta4, 0.01*d['r2'], 0.02*d['r2'])


# ------------------------------------------------------------------------------------------------ 1
def angle(F):
    print('\n1. WHERE THE VANE ANGLE beta3 COMES FROM. Degrees from the tangent. Primary reading (62/8: sensitivity reading, the primary has no exit state)')
    R = {}
    for n, x, d, gas, st, g, v, rows in wheels(F):
        s = st.get('entropy') or st['actual']; f = d['phi']; m, T0 = d['m'], s['T02']; r3, p0, rcu, i = S.vane_inlet(gas, d, s); Z = int(v.Z)
        pk = 90 - x['in.package.alpha2']*DEG; a2 = S.state(gas, m, T0, s['P02'], 2*math.pi*d['r2']*d['b2'], s['Cu2'])['a']*DEG
        rec = 18 + 0.5*math.log(f) + 585*f*f; est = math.degrees(math.atan(0.26 + 3*f)); con = None; Ast = S.Astar(gas, m, T0, p0)
        for inc in np.arange(-0.5, 4.01, 0.25):                                                       # the package's rule, but with the throat of the constructed vane
            b3 = i['a'] + inc/DEG; t = S.discharge(gas, d, T0, p0, rcu, i, r3, b3, Z)
            if t is None: continue
            w = built(d, r3, t['r4'], Z, b3, t['beta4']); A3 = d['b2']*(2*math.pi*r3 - Z*w.tLE/math.sin(b3)); Ath = Z*w.throat*d['b2']
            if math.sqrt(A3*math.sin(b3)/Ath)*Ath/Ast >= 1.1: con = inc; break
        b = g['beta3']*DEG; R[n] = [f, rec, pk, a2, i['a']*DEG, b, b - i['a']*DEG, con, est]
    c = list(R); print('   %-66s' % 'wheel' + ''.join('%13s' % q for q in c))
    for k, t in enumerate(('flow coefficient', 'alpha2 he recommends ahead of vanes, (6-13)', 'alpha2 of the sizing ((6-10) vaneless, (6-13) vaned)', 'alpha2 of the analysed exit state, full annulus',
                           'alpha3 at r3, full annulus, b3 = b2', 'beta3 of the existing sizing', 'incidence chosen by the sizing (throat estimated as W3 - t)', 'incidence by the same rule with the constructed throat')):
        print('   %-66s' % t + ''.join('%13.3f' % R[q][k] if R[q][k] is not None else '%13s' % '-' for q in c))
    print('   shares of beta3 - 22')
    for t, fn in (('flow coefficient: (6-13) against the upper end of 16 to 22', lambda r: r[1] - 22), ('wheel made for a vaneless diffuser', lambda r: r[2] - r[1]), ('analysed exit state instead of the sizing state', lambda r: r[3] - r[2]),
                  ('vaneless gap', lambda r: r[4] - r[3]), ('incidence that the 10 % choke margin needs', lambda r: r[7]), ('incidence added by the throat estimate', lambda r: r[6] - r[7]), ('sum', lambda r: r[5] - 22)):
        print('   %-66s' % t + ''.join('%+13.2f' % fn(R[q]) for q in c))
    print('   flow coefficient at which (6-13) gives 22 deg: %.4f. At the same mass flow and tip speed this is a wheel of %.0f mm instead of %.0f mm.' % (
        (lambda p: (p, 2e3*list(wheels(F))[1][2]['r2']*math.sqrt(R[c[1]][0]/p), 2e3*list(wheels(F))[1][2]['r2']))(brentq(lambda p: 18 + 0.5*math.log(p) + 585*p*p - 22, 0.02, 0.2))))


# ------------------------------------------------------------------------------------------------ 2
def window_rows(F):
    """Incidence against the flow between the vanes at which the throat chokes, the choking loss ends and the vanes stall. Radii, count and discharge angle kept."""
    R = []
    for n, x, d, gas, st, g, v, rows in wheels(F):
        for w, s in st.items():
            T0, m = s['T02'], d['m']; t = S.tip(d, s); p0, rcu = S.vaneless(gas, m, T0, t['p0'], t['rcu'], d['r2'], d['b2'], g['rBlend'], g['b3'], g['r3'], g['b3'], d['alphaC2h'], 0.010)
            at = lambda b: S.vanes(gas, m, T0, p0, rcu, built(d, g['r3'], g['r4'], g['Z'], b, g['beta4'])); lo, hi = g['beta3'] - 9/DEG, min(g['beta3'] + 6/DEG, math.asin(0.98*g['r4']/g['r3']*math.sin(g['beta4'])))
            root = lambda f: at(brentq(f, lo, hi, xtol=1e-8))['incidence']*DEG; o = at(g['beta3'])
            R.append(dict(case=n, reading=w, choke=root(lambda b: at(b)['ratio'] - 1), loss=root(lambda b: at(b)['ratio'] - 1.1), stall=root(lambda b: at(b)['stall'] - 0.39), sized=o['incidence']*DEG, beta3=g['beta3']*DEG, alpha3=o['inlet']['a']*DEG, M3=o['inlet']['M'], K=o['stall'], ratio=o['ratio']))
    return R


def window(F):
    print('\n2. ROOM FOR THE INCIDENCE. Radii, count and discharge angle of the sized vanes kept, beta3 varied. Incidence against the flow between the vanes')
    print('   choke: Cr Ath = A* (5-62); choking loss ends at Cr Ath = 1.1 A* (5-32); stall: K + K0 = 0.39 (5-64) to (5-66)')
    print('   wheel        reading   alpha3 net  M3     choke   loss ends   stall   room between the last two   as sized: beta3  incidence  K + K0  Cr Ath/A*')
    for q in window_rows(F):
        print('   %-12s %-8s  %6.2f     %.3f  %+6.2f   %+6.2f     %+6.2f   %+6.2f deg                     %6.2f          %+5.2f      %.3f   %.3f%s' % (
            q['case'], q['reading'], q['alpha3'], q['M3'], q['choke'], q['loss'], q['stall'], q['stall'] - q['loss'], q['beta3'], q['sized'], q['K'], q['ratio'], '  beyond stall' if q['K'] > 0.39 else ''))
    print('   How firm the stall finding is, as sized. K + K0 with other readings, and the throat width at which the limit 0.39 is met, in parts of the constructed width')
    for n, x, d, gas, st, g, v, rows in wheels(F):
        for w, z in st.items():
            f = lambda **kw: S.chain(gas, d, S.tip(d, z), g, v, rows, **kw)['v']['stall']; e = v.W3 - v.tLE
            print('   %-12s %-8s  as implemented %.3f; A3 as the full annulus %.3f; limit met at %.3f of the throat; throat estimated by the sizing (%.3f of it) %.3f' % (
                n, w, f(), f(full_inlet=True), brentq(lambda q: f(throat=q*v.throat) - 0.39, 0.85, 1.1), e/v.throat, f(throat=e)))


def sized(gas, d, s, inc):
    """Geometry that the existing sizing gives for one fixed incidence inc [deg, against the full annulus]: vane, bend, axial rows."""
    m, b, T0 = d['m'], d['b2'], s['T02']; r3, p0, rcu, i = S.vane_inlet(gas, d, s); Z = d['ZI'] + 1; b3 = i['a'] + inc/DEG; t = S.discharge(gas, d, T0, p0, rcu, i, r3, b3, Z)
    p, c, rm = S.bend(gas, m, T0, t['p04'], t['rcu'], t['r4'], b, b, b, 0.010); a = S.state(gas, m, T0, p, 2*math.pi*rm*b, c/rm); rows = S.deswirl(gas, m, T0, p, math.atan2(a['Cu'], a['Cm']), rm, b)
    W = 2*math.pi*r3*math.sin(b3)/Z - 0.01*d['r2']; x = (W + 0.01*d['r2'])/W; est = min(math.sqrt(x), 1 - (x - 1)**2)*Z*b*W/S.Astar(gas, m, T0, p0)
    return dict(r3=r3, b3=b, rBlend=(d['r2'] + r3)/2, rIn=t['r4'], bOut=b, Rch=b), built(d, r3, t['r4'], Z, b3, t['beta4']), rows, est


def incidence(F, cases=('64/8', '64/8 vaned')):
    print('\n2b. INCIDENCE AND RESULT. Each line is sized by the existing routine for one fixed incidence, then analysed with section 5.5. Primary reading')
    print('   wheel        i3 of the sizing   beta3   against net flow   Cr Ath/A* estimated, constructed   K + K0   vane loss   pressure ratio at 6')
    for n, x, d, gas, st, g, v, rows in wheels(F):
        if n not in cases: continue
        s = st['entropy']
        for inc in (-0.5, 0., 0.5, 1., 1.5, 2., 2.5, 3.25, 4.):
            h, w, r, est = sized(gas, d, s, inc); o = S.chain(gas, d, S.tip(d, s), h, w, r); y = o['v']
            print('   %-12s %+6.2f            %6.2f   %+6.2f             %.3f   %.3f                       %.3f    %s' % (n, inc, w.beta3*DEG, y['incidence']*DEG, est, y['ratio'], y['stall'], '%.4f     %.4f%s' % (y['omega'], o['PR'], '   beyond stall' if y['stall'] > 0.39 else '') if y['ok'] else y['why']))


# ------------------------------------------------------------------------------------------------ 3
def terms(F, case='64/8'):
    print('\n3. WHAT SINGLE TERMS ARE WORTH. Wheel %s, primary reading, one fixed geometry. Stage pressure ratio at the combustor inlet' % case)
    x = F[case]; d, gas, st, g, v, rows = S.load(x); s = st['entropy']; t = S.tip(d, s); base = S.chain(gas, d, t, g, v, rows); P = base['PR']; z = S.size(gas, d, s)
    line = lambda n, p, o='': print('   %-78s %.4f  %+6.2f %%  %s' % (n, p, 100*(p/P - 1), o)); q = base['v']
    line('analysis as implemented', P, 'vanes: loss %.4f, recovery %.3f, K + K0 %.3f' % (q['omega'], q['cp'], q['stall']))
    line('same geometry, rated by the existing sizing (chapter 9, Howell rows)', z['PR'], 'p04/P01 %.4f against %.4f' % (z['p04']/d['P01'], q['exit']['p0']/d['P01']))
    for n, kw in (('vane throat as the sizing estimates it, W3 - t, instead of the constructed one', dict(throat=v.W3 - v.tLE)), ('full annulus for A3 in (5-62) to (5-71)', dict(full_inlet=True)),
                  ('no off-design incidence loss (5-72), (5-73)', dict(drop=('incidence',))), ('no vane friction (5-67)', dict(drop=('friction',))), ('blockage loss with C4 instead of Cm4', dict(form='total')),
                  ('no blockage loss', dict(form='none')), ('0.02 in (5-85) as printed', dict(howell=0.02))):
        o = S.chain(gas, d, t, g, v, rows, **kw); y = o['v']
        line(n, o['PR'], 'vanes: loss %.4f, K + K0 %.3f' % (y['omega'], y['stall'])) if y['ok'] else print('   %-78s %s' % (n, y['why']))
    e = q['exit']; T0, m = t['T0'], d['m']
    def rest(p0, rcu, kappa=1., own=None):
        p0, rcu, rm = S.bend(gas, m, T0, p0, rcu, g['rIn'], v.b4, g['bOut'], g['Rch'], 0.010, kappa)
        if own:
            a = S.state(gas, m, T0, p0, 2*math.pi*rm*g['bOut'], rcu/rm); return S.deswirl(gas, m, T0, p0, math.atan2(a['Cu'], a['Cm']), rm, g['bOut'])[-1]['p0']
        for w in rows: c = S.cascade(gas, m, T0, p0, rcu, w, drop=own is False); p0, rcu = c['p0'], c['rcu']
        return p0
    line('no curvature loss in the bend (5-56)', rest(e['p0'], e['rcu'], 0.)/d['P01']); line('axial rows by Howell as in the sizing instead of (5-21)', rest(e['p0'], e['rcu'], 1., True)/d['P01']); line('axial rows without loss', rest(e['p0'], e['rcu'], 1., False)/d['P01'])
    for k in (0.005, 0.015): line('wall friction constant k = %.3f in gap and bend' % k, S.chain(gas, d, t, g, v, rows, k=k)['PR'])
    c = base['rows']; print('   axial rows: %s' % '; '.join('%d vanes of %.1f mm chord, Reynolds number %.2e, stall margin X = %+.2f (stall at 1)' % (w['Z'], 1e3*w['chord'], y['Re'], y['X']) for w, y in zip(rows, c)))
    km = 1/(g['Rch'] + (v.b4 + g['bOut'])/4); B = (km*g['bOut'])**2/(12 + (km*g['bOut'])**2); print('   blockage behind the bend that he charges to the next vanes, (5-90): %.1f %%. Neither the sizing nor the analysis contains it.' % (100*B))
    print('   friction coefficient at the vane inlet: %.5f by k (1.8e5/Re)^0.2, %.5f by his pipe formula with the full width as diameter' % (
        (lambda i, Re: (0.010*(1.8e5/Re)**0.2, S.pipe_cf(Re, math.pi*1.6e-6/v.b3)))(*(lambda i: (i, i['rho']*i['C']*v.b3/gas.mu(i['T'])))(base['S'][1]))))


# ------------------------------------------------------------------------------------------------ 4
def scan(gas, d, s, r3_r2, counts, incidences, Rs, ARs, choke=1.1, stall=0.39):
    """For every count, incidence, radius ratio R = r4/r3 and area ratio: the criteria of the vanes, each as its own value. Arrays (count, incidence, R, AR)."""
    m, T0, b = d['m'], s['T02'], d['b2']; r3, p0, rcu, i = S.vane_inlet(gas, d, s, r3_r2); tL, tM = 0.01*d['r2'], 0.02*d['r2']; Ast = S.Astar(gas, m, T0, p0); shape = (len(counts), len(incidences), len(Rs), len(ARs))
    o = {k: np.full(shape, np.nan) for k in ('L', 'tt', 'ratio', 'stall', 'E')}; c = np.linspace(1, math.sqrt(2*gas.gam*gas.R*T0/(gas.gam + 1)), 6000); flow = m/(gas.rho(T0, p0, c)*c); R, A = np.meshgrid(Rs, ARs, indexing='ij')
    u = np.linspace(0, 1, 161)[:, None, None]
    for a, Z in enumerate(counts):
        for e, inc in enumerate(incidences):
            b3 = i['a']
            for _ in range(60):
                A3 = b*(2*math.pi*r3 - Z*tL/math.sin(b3)); y = S.state(gas, m, T0, p0, A3, rcu/r3); new = y['a'] + inc/DEG
                if abs(new - b3) < 1e-12: break
                b3 = new
            s3 = math.sin(b3); q = A*s3/R; ok = q < 0.97; q = np.where(ok, q, 0.5); b4 = np.arcsin(q); eta = 1 + (R - 1)*u; c3 = 1/math.tan(b3); D = (1/np.tan(b4) - c3)/(R - 1); cot = c3 + D*(eta - 1)
            th = (c3 - D)*np.log(eta) + D*(eta - 1); f = np.sqrt(1 + cot**2); ds = (f[1:] + f[:-1])/2*np.diff(eta, axis=0)*r3; ln = np.concatenate([np.zeros_like(ds[:1]), np.cumsum(ds, axis=0)]); LB = ln[-1]
            t = tM - (tM - tL)*np.maximum(0, 1 - ln/LB/0.2); ph = 2*math.pi/Z; h = np.hypot(r3*eta*np.cos(th) - r3*math.cos(ph), r3*eta*np.sin(th) - r3*math.sin(ph)) - t/2 - tL/2; j = h.argmin(axis=0); h = h.min(axis=0); ok &= j < len(u) - 1
            C4 = np.interp(-2*math.pi*r3*b*s3*A, -flow, c); L = 2*math.pi*(rcu - r3*R*C4*np.cos(b4))/(Z*LB*(y['C'] - C4)); ok &= C4 < y['C']; Ath = Z*h*b; ok &= Ath < A3; sth = np.where(ok, Ath/A3, 0.5)
            M = (y['M']*s3)**2; o['stall'][a, e] = np.where(ok, r3/h*(math.cos(y['a'])/np.sqrt(1 - sth**2) - 1) + M*math.cos(b3)/(1 - M), np.nan); o['L'][a, e] = np.where(ok, L, np.nan)
            o['tt'][a, e] = np.where(ok, 2*DEG*np.arctan(math.pi*r3*s3*(A - 1)/(Z*LB)), np.nan); o['ratio'][a, e] = np.where(ok, np.sqrt(A3*s3*Ath)/Ast, np.nan); o['E'][a, e] = R**2*(A**2 - 1)/(A**2*(R**2 - 1))
    o.update(r3=r3, alpha=i['a']*DEG, M=i['M'], R=np.asarray(Rs), AR=np.asarray(ARs)); return o


RULES = [('Aungier used up: r3/r2 1.06, Z 10 to 20, bend (6-30)', 1.06, range(10, 21), 2.0), ('same, bend with mean b/R 0.8 (p. 193)', 1.06, range(10, 21), 1.75),
         ('C&R used up: r3/r2 1.05, Z to 23 (p. 437), bend b/R 1 (p. 456)', 1.05, range(10, 24), 1.5), ('40 vanes as NASA HECC, r3/r2 1.077, bend b/R 1', 1.077, (40,), 1.5)]
AREAS = (1.2, 1.3, 1.4, 1.5, 1.6, 1.8, 2.0, 2.2, 2.4)


def smallest(gas, d, s, rule, areas=AREAS):
    """Smallest outer diameter for each area ratio: with loading and divergence alone, and with stall and choke as well. Also the scan at hand."""
    name, q, Zs, bend = rule; Rs = np.arange(1.03, 1.8001, 0.005); o = scan(gas, d, s, q, list(Zs), np.arange(-1, 4.001, 0.125), Rs, areas); D = 2*(o['r3']*Rs + bend*d['b2']); geo = (o['tt'] <= 11) & (o['L'] <= 1/3); al = geo & (o['stall'] <= 0.39) & (o['ratio'] >= 1.1)
    first = lambda mask: [(lambda j: D[j[0]] if len(j) else np.nan)(np.where(mask[..., k].any(axis=(0, 1)))[0]) for k in range(len(areas))]; return first(geo), first(al), D, o


def packaging(F, cases=('64/8', '62/10', '64/14', '64/8 vaned'), target=0.175):
    print('\n4. WHICH CRITERION SETS THE DIAMETER. 2 theta_c <= 11, L <= 1/3 (p. 172), K + K0 <= 0.39 (5-66), Cr Ath/A* >= 1.1 (5-32), b3 = b2 (6-14), vanes constructed')
    print('   Outer gas-path diameter = 2 (r4 + bend). Bend: 2.0 b (6-30), 1.75 b, 1.5 b with b the passage width. Area ratio 1.4 is the smallest value his sizing tries (p. 122)')
    for n, x, d, gas, st, g, v, rows in wheels(F):
        if n not in cases: continue
        s = st['entropy']; r2, b = d['r2'], d['b2']; r = target/2; print('\n   wheel %s, b2 %.2f mm, exit system as sized now: %.1f mm' % (n, 1e3*b, 1e3*x['out.g.diameter']))
        print('   radial room in %.0f mm: %.1f mm outside the wheel; 6 %% gap takes %.1f, the bend (6-30) %.1f, so %.1f mm are left for the vanes. Sized now: %.1f mm' % (1e3*target, 1e3*(r - r2), 60*r2, 2e3*b, 1e3*(r - 1.06*r2 - 2*b), 1e3*(g['r4'] - g['r3'])))
        print('   %-64s smallest diameter in mm for area ratio 1.4 (1.2, 2.0)     at %.0f mm, area ratio 1.2, most vanes allowed, flow along the vanes (6-27)' % ('limits', 1e3*target))
        for rule in RULES:
            geo, al, D, o = smallest(gas, d, s, rule, (1.2, 1.4, 2.0)); f = lambda q: '%4.0f' % (1e3*q) if np.isfinite(q) else ' >%.0f' % (1e3*D[-1]); e = np.where(D <= target + 1e-9)[0]
            if not len(e): u = 'no room'
            else:
                y = e[-1]; i = int(np.argmin(abs(np.arange(-1, 4.001, 0.125) - 1))); q = o['tt'][-1, i, y, 0], o['L'][-1, i, y, 0]
                u = 'r4/r3 %.3f: ' % o['R'][y] + ('the vanes do not overlap, no covered passage' if np.isnan(q[0]) else '2 theta_c %.1f deg, L %.2f' % q)
            print('   %-64s %s (%s, %s); without stall and choke %s (%s, %s)   %s' % (rule[0], f(al[1]), f(al[0]), f(al[2]), f(geo[1]), f(geo[0]), f(geo[2]), u))
        o = scan(gas, d, s, RULES[0][1], list(RULES[0][2]), np.arange(-1, 4.001, 0.125), np.arange(1.03, 1.8001, 0.005), (1.4,)); D = 2*(o['r3']*o['R'] + RULES[0][3]*b); f = lambda q: (lambda j: '%.0f' % (1e3*D[j[0]]) if len(j) else '>%.0f' % (1e3*D[-1]))(np.where(q.any(axis=(0, 1, 3)))[0])
        print('   each limit on its own, Aungier, area ratio 1.4: loading %s mm, divergence %s mm, stall with choke %s mm; all together %s mm' % (f(o['L'] <= 1/3), f(o['tt'] <= 11), f((o['stall'] <= 0.39) & (o['ratio'] >= 1.1)), f((o['L'] <= 1/3) & (o['tt'] <= 11) & (o['stall'] <= 0.39) & (o['ratio'] >= 1.1))))
        print('   inside %.0f mm with the loading limit ignored: highest stage pressure ratio of the analysis. Sized now, %.0f mm: %.3f' % (1e3*target, 1e3*x['out.g.diameter'], x['out.entropy.PR']))
        for rule in RULES[2:]:
            r3, p0, rcu, i = S.vane_inlet(gas, d, s, rule[1]); r4 = r - rule[3]*b; T0, m = s['T02'], d['m']; C = []
            for Z in sorted({15, 19, rule[2][-1]} if len(rule[2]) > 1 else set(rule[2])):
                for AR in np.arange(1.1, 2.01, 0.1):
                    for inc in np.arange(0, 4.1, 0.25):
                        b3 = i['a'] + inc/DEG; q = AR*math.sin(b3)*r3/r4
                        if q > 0.95: continue
                        try:
                            y = S.vanes(gas, m, T0, p0, rcu, built(d, r3, r4, Z, b3, math.asin(q)))
                            if not y['ok']: continue
                            p, c, rm = S.bend(gas, m, T0, y['exit']['p0'], y['exit']['rcu'], r4, b, b, (rule[3] - 1)*b, 0.010); z = S.state(gas, m, T0, p, 2*math.pi*rm*b, c/rm); w = S.deswirl(gas, m, T0, p, math.atan2(z['Cu'], z['Cm']), rm, b)
                        except S.NoState: continue
                        C.append((w[-1]['p0']/d['P01'], Z, AR, y, w, z))
            for t, keep in (('stall ignored too', lambda y: True), ('stall and choke kept', lambda y: y['stall'] <= 0.39 and y['ratio'] >= 1.1)):
                K = [q for q in C if keep(q[3])]
                if not K: print('      %-64s %-22s none' % (rule[0], t)); continue
                p, Z, AR, y, w, z = max(K, key=lambda q: q[0]); print('      %-64s %-22s %.3f: %d vanes, area ratio of the metal %.1f' % (rule[0], t, p, Z, AR))
                print('         flow that results: L %.2f, 2 theta_c %.1f deg, K + K0 %.2f, Cr Ath/A* %.2f; the vanes take out %.0f %% of the angular momentum, recovery %.2f. Ahead of %s axial vanes (diffusion factor %.2f each) Mach %.2f at %.0f deg of swirl, behind them Mach %.2f' % (
                    y['exit']['L'], y['twoTheta'], y['stall'], y['ratio'], 100*(1 - y['exit']['rcu']/rcu), y['cp'], ' + '.join('%d' % q['Z'] for q in w), w[0]['DF'], z['M'], 90 - z['a']*DEG, w[-1]['M']))


# ------------------------------------------------------------------------------------------------ 5
def crossover_row(gas, d, s, D, wide, swirl, Z, ax):
    """One vane row from r3 = 1.06 r2 through a 90 degree bend (mean b/R 0.8) and ax metres of axial annulus inside the outer diameter D. Flow angle linear in the
    meridional length. Returns path length, loading (5-75), (5-76), divergence (5-74), area ratio, discharge Mach number, start and mean radius of the bend."""
    m, T0, b = d['m'], s['T02'], d['b2']; r3, p0, rcu, i = S.vane_inlet(gas, d, s, 1.06); a3, a5 = i['a'], (90 - swirl)/DEG; bo = wide*b; rm = D/2 - bo/2; Rm = 1.25*(b + bo)/2; rb = rm - Rm
    if rb < r3: raise S.NoState('the bend would have to start inside r3')
    A = 2*math.pi*rm*bo*math.sin(a5); C5 = gas.along(m, T0, p0, A); M = (rb - r3) + math.pi/2*Rm + ax; z = np.linspace(0, 1, 401); f = 1/np.sin(a3 + (a5 - a3)*z); LB = M*float(np.sum((f[1:] + f[:-1])/2*np.diff(z)))
    w3, w5 = 2*math.pi*r3*math.sin(a3)/Z, 2*math.pi*rm*math.sin(a5)/Z
    return M, 2*math.pi*(rcu - rm*C5*math.cos(a5))/(Z*LB*(i['C'] - C5)), 2*DEG*math.atan((w5*bo/b - w3)/(2*LB)), A/(2*math.pi*r3*b*math.sin(a3)), gas.M(T0, C5), rb, Rm


def crossover_length(gas, d, s, D, wide, swirl, Z):
    """Shortest axial part for which L <= 1/3 and 2 theta_c <= 11 deg, start radius of the bend, its mean radius."""
    row = lambda ax: crossover_row(gas, d, s, D, wide, swirl, Z, ax); f = lambda ax: max(row(ax)[1]*3, row(ax)[2]/11) - 1; return (0. if f(0.) <= 0 else brentq(f, 0, 1.0)), *row(0.)[5:]


def crossover(F, cases=('64/8', '62/10', '64/14', '64/8 vaned'), D=0.175):
    """Vane row that continues through the 90 degree bend, sized with the limits of radial vanes."""
    print('\n5. CROSSOVER, FIRST ESTIMATE. Vanes from r3 = 1.06 r2 through the bend (mean b/R 0.8) into the axial annulus, outer diameter %.0f mm. Discharge angle from the axial direction: 30 deg (Burger et al. 2019)' % (1e3*D))
    print('   and 20 deg (limit of C&R p. 17). Limits L <= 1/3 and 2 theta_c <= 11 deg come from radial vanes; their use here is an assumption. Isentropic velocities, no performance')
    print('   wheel         exit width   swirl   area ratio   Mach behind    shortest vane path, of it axial, in mm, for 12, 15, 18, 20 vanes')
    for n, x, d, gas, st, g, v, rows in wheels(F):
        if n not in cases: continue
        for wide, swirl in ((1.0, 30.), (1.0, 20.), (1.25, 20.)):
            q = [(Z, crossover_length(gas, d, st['entropy'], D, wide, swirl, Z)[0]) for Z in (12, 15, 18, 20)]; r = crossover_row(gas, d, st['entropy'], D, wide, swirl, 18, 0.)
            print('   %-12s  %.2f b2      %3.0f     %.2f          %.3f          %s' % (n, wide, swirl, r[3], r[4], '   '.join('%.0f (%.0f)' % (1e3*(r[0] + ax), 1e3*ax) for Z, ax in q)))


# ------------------------------------------------------------------------------------------------ 6
def vaneless(F, case='64/8'):
    print('\n6. TERMS OF SECTION 5.4 THAT THE EXISTING VANELESS DIFFUSER DOES NOT HAVE, evaluated on its own solution. Wheel %s, primary reading. An estimate, not his model' % case)
    x = F[case]; d, gas, st, g, v, rows = S.load(x); s = st['entropy']; m, T0, r2, b2 = d['m'], s['T02'], d['r2'], d['b2']; n = {k: x['in.vaneless.' + k] for k in ('r3_r2', 'b3_b2', 'r5_r2', 'b5_b3', 'k')}; rb, re, bb = n['r3_r2']*r2, n['r5_r2']*r2, n['b3_b2']*b2
    r = np.concatenate([np.linspace(r2, rb, 41), np.linspace(rb, re, 161)[1:]]); b = np.where(r < rb, bb + (b2 - bb)*((rb - r)/(rb - r2))**2, bb); q = []
    for y in r:
        if y == r2: p0, rc = s['P02'], r2*s['Cu2']
        elif y <= rb + 1e-12: p0, rc = part(gas, d, s, rb, bb, y)
        else: p0, rc = S.vaneless(gas, m, T0, s['P02'], r2*s['Cu2'], r2, b2, rb, bb, y, bb, d['alphaC2h'], n['k'])
        q.append((p0, rc))
    a = [S.state(gas, m, T0, p, 2*math.pi*y*w, c/y) for (p, c), y, w in zip(q, r, b)]; C = np.array([z['C'] for z in a]); al = np.array([z['a'] for z in a]); rho = np.array([z['rho'] for z in a]); dp = np.array([z['p0'] - z['p'] for z in a])
    dC = np.gradient(C, r); L = re - r2; Dv = -b/C*dC; Dm = 0.4*(b2/L)**0.35*np.sin(al); E = np.where(Dv <= 0, 1, np.where(Dv < Dm, 1 - 0.2*(Dv/Dm)**2, 0.8*np.sqrt(Dm/np.maximum(Dv, 1e-12))))
    dI = -2*dp*(1 - E)/(rho*C)*dC; T = np.array([z['T'] for z in a]); y = dI/(gas.R*T); lnp = float(np.sum((y[1:] + y[:-1])/2*np.diff(r))); loss = math.log(s['P02']/q[-1][0]); dyn = lambda l: s['P02']*(1 - math.exp(-l))/(s['P02'] - a[0]['p'])
    print('   divergence parameter D/Dm, (5-50), (5-51): %.2f to %.2f, above 1 on %.0f %% of the length. Diffusion loss (5-52), (5-53): coefficient %.3f, against %.3f for the friction of the march' % (
        (Dv/Dm)[1:-1].min(), (Dv/Dm)[1:-1].max(), 100*np.mean(Dv/Dm > 1), dyn(lnp + loss) - dyn(loss), dyn(loss)))
    print('   stage pressure ratio at station 5: %.4f as marched, about %.4f with this term' % (q[-1][0]/d['P01'], q[-1][0]/d['P01']*math.exp(-lnp)))
    E5 = [S.vaneless(gas, m, T0, s['P02'], r2*s['Cu2'], r2, b2, rb, bb, re, bb, d['alphaC2h'], n['k'], cf=c)[0]/d['P01'] for c in (0.0045, 0.0060)]
    print('   with the friction coefficient of his pipe formula (0.0045 to 0.0060, below) instead of the package: %.4f to %.4f without, about %.4f to %.4f with the diffusion term' % (E5[0], E5[1], E5[0]*math.exp(-lnp), E5[1]*math.exp(-lnp)))
    print('   area limit (5-54): largest (rb)/(rb)m %.2f. Never above 1, so (5-55) adds nothing' % np.max(r*b/(r2*b2*(1 + 0.16*(r - r2)/b2))))
    Re = lambda z, w: z['rho']*z['C']*w/gas.mu(z['T'])
    for t, j in (('tip', 0), ('exit', -1)):
        k = n['k']*(1.8e5/Re(a[j], b[j]))**0.2; f = [S.pipe_cf(Re(a[j], b[j])*w, math.pi*1.6e-6/(b[j]*w)) for w in (1, 1 - (b2/r2)**0.15)]
        print('   wall friction coefficient, %s: %.5f in the package (k = %.3f); his pipe formula %.5f with 2 delta = b, %.5f with the starting value (5-61), 2 delta/b = %.2f' % (t, k, n['k'], f[0], f[1], 1 - (b2/r2)**0.15))
    print('   blockage B = 2 delta/(8 b), (5-58): at most 0.125; starting value %.3f' % ((1 - (b2/r2)**0.15)/8))


def part(gas, d, s, rb, bb, y):
    """March to a radius y inside the pinch, on the walls of the whole pinch."""
    f = (d['b2'] - bb)/(rb - d['r2'])**2; c = math.cos(d['alphaC2h'])/math.sin(d['alphaC2h']); b = lambda r: bb + f*(r - rb)**2; h = lambda r: (c*(r - rb)/(d['r2'] - rb)) - f*(r - rb)
    def rhs(r, q):
        cu = q[0]/r; p = s['P02']*math.exp(q[1]); cm = gas.cm(d['m'], s['T02'], p, 2*math.pi*r*b(r), cu); C = math.hypot(cm, cu); T = gas.T(s['T02'], C); k = 0.010*(1.8e5/(gas.rho(s['T02'], p, C)*C*b(r)/gas.mu(T)))**0.2; w = math.hypot(1, h(r))
        return [-q[0]*k*C/(b(r)*cm)*w, -k*C**3/(b(r)*cm*gas.R*T)*w]
    z = S.solve_ivp(rhs, (d['r2'], y), [d['r2']*s['Cu2'], 0.], method='DOP853', rtol=1e-12, atol=1e-13).y[:, -1]; return s['P02']*math.exp(z[1]), z[0]


if __name__ == '__main__':
    F = S.read(sys.argv[1]); P = sys.argv[2:] or ['angle', 'window', 'incidence', 'terms', 'packaging', 'crossover', 'vaneless']
    for q in P: globals()[q](F)
