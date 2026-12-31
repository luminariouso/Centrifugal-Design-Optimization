#!/usr/bin/env python3
"""Aungier (2000) read on the page: worked answers of the book, the effect of each corrected reading, and his impeller analysis closed
for a FIXED blade (flow chart figure 5-6, p. 81; text p. 85).

    python3 closedImpeller.py check.json designs1.json > results/closed_impeller.txt        (names: dumpDesigns.m)

READ ONLY investigation, docs/20. The package does not use it, no constant is fitted, nothing is compared with a measurement.
Earlier scripts evaluated the losses on a finished design. Here the blade is fixed and the exit state follows from the equations:
    unknowns    Cm2, and with it Cu2, W2, T2, p2, rho2, lambda, sum of the coefficients
    relations   I_B (4-5), sigma (4-7) to (4-10), lambda (4-4) with (4-12), (4-13), losses (5-27) to (5-42) without or with (5-32),
                entropy (5-24), (5-25) with the ideal state, rothalpy (5-23), continuity rho2 Cm2 A2 = m, p. 85
    tests       mass, rothalpy, Euler work against the energy balance, sum of the entropy steps, zero-loss limit, a second solver
Angles from meridional, negative against rotation: his cot(beta2) is -tan(beta2) here."""
import copy
import math
import os
import sys
import numpy as np
from scipy import optimize
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from impeller1d import Impeller, Throat, load, lossBudget, skinFriction, viscosity
from inletStations import generatedState

DEG = math.pi/180


# ------------------------------------------------------------------------------------------------ relations of chapter 4
def slip(beta2, alphaC2, Z, eps):
    """(4-7), (4-9), (4-10), p. 55-56. beta2 from the TANGENT in his equations; degrees inside sin(19 + 0.2 beta2) and sqrt(beta2/10)."""
    b = 90 - abs(beta2)/DEG; s = 1 - math.sqrt(math.sin(b*DEG))*math.sin(alphaC2)/Z**0.7
    star = math.sin((19 + 0.2*b)*DEG); lim = (s - star)/(1 - star)
    return s*(1 - ((eps - lim)/(1 - lim))**math.sqrt(b/10)) if eps > lim else s


def torque(sr, Re):
    """(4-22) to (4-25), p. 60: the four regimes of Daily and Nece, smooth disk; the largest one holds."""
    return 2*math.pi/(sr*Re), 3.7*sr**0.1/math.sqrt(Re), 0.08/(sr**(1/6)*Re**0.25), 0.102*sr**0.1/Re**0.2


def tipBlockage(p, b, T, angle='suction', f=None):
    """(4-12), (4-13), p. 58. The three terms apart. A1: net annulus of the generated blade, A2: exit area inside the blades."""
    o, g = p.d['outer'], p.d['geom']; bt = T.throatAngle(float(p.span(p.rm)) if f is None else f, angle)
    A1 = p.m/(p.rho1*p.Cm1); b2, LB, W1, W2 = g['b2geo'], b['LB'], b['W1'], b['W2']; AR = o['A2']*math.cos(o['beta2'])/(A1*math.cos(bt))
    pv2 = b['p02'] - b['p02']*(1 - W2**2/(2*p.cp*b['T02r']))**p.k           # velocity pressure p_t' - p at the exit
    return (b['w']['skin friction']*(b['p01r'] - b['state'].p1)/pv2*math.sqrt(W1*b['dH']/(W2*b2)),
            (0.3 + (b2/LB)**2)*AR**2*o['rho2']*b2/(b['state'].rho1*LB), p.d['duty']['clearance']/(2*b2)), AR, bt


def budget(p, T, **kw):
    """lossBudget with the discharge total pressure added; one throat for all calls."""
    p._throat = T; b = lossBudget(p, **kw); b['p02'] = b['p02i']*math.exp(-b['total']); return b


# ------------------------------------------------------------------------------------------------ the closed analysis
def withExit(p, Cm2, Cu2, rho2, T2, lam, IB):
    q = copy.copy(p); q.d = dict(p.d); q.d['outer'] = dict(p.d['outer']); q.d['coeff'] = dict(p.d['coeff'], I_B=IB)
    q.d['outer'].update(Cm2=Cm2, Cu2=Cu2, W2=math.hypot(Cm2, p.U2 - Cu2), rho2=rho2, T2=T2, **{'lambda': lam}); return q


def exitState(p, T, sig, Cm2, choking, lossFree=False, lamFixed=None):
    """Everything that follows from one Cm2: lambda, work, losses and density by substitution. Returns state and mass-flow residual."""
    o = p.d['outer']; lam, rho2, T2 = o['lambda'], o['rho2'], o['T2']; U1 = p.om*p.rm
    for it in range(200):
        IB = sig*(1 + lam*Cm2/p.U2*math.tan(o['beta2'])) - U1*p.Cu1/p.U2**2                                      # (4-5)
        Cu2 = IB*p.U2 + U1*p.Cu1/p.U2                                                                          # (5-43)
        q = withExit(p, Cm2, Cu2, rho2, T2, lam, IB); b = budget(q, T); ds = 0. if lossFree else b['total'] + (b['dsChoking'] if choking else 0)
        b['p02'] = b['p02i']*math.exp(-ds); W2 = b['W2']; T2n = b['T02r'] - W2**2/(2*p.cp); p2 = b['p02']*(T2n/b['T02r'])**p.k; rhon = p2/(p.R*T2n)
        B2 = sum(tipBlockage(q, b, T)[0]); ln = lamFixed if lamFixed else 1/(1 - B2)                            # (4-4), (4-12)
        e = max(abs(rhon/rho2 - 1), abs(T2n/T2 - 1), abs(ln/lam - 1)); rho2, T2, lam = rhon, T2n, ln
        if e < 1e-13:
            break
    else:
        raise RuntimeError('exit state not converged')
    return dict(Cm2=Cm2, Cu2=Cu2, W2=W2, T2=T2, p2=p2, rho2=rho2, lam=lam, IB=IB, ds=ds, b=b, q=q, it=it, mass=rho2*Cm2*o['A2']/p.m - 1)


def closed(p, T, choking=True, **kw):
    """Subsonic root of rho2 Cm2 A2 = m."""
    sig = slip(p.d['outer']['beta2'], math.pi/2, p.Z, p.rm/p.r2); c0 = p.d['outer']['Cm2']; f = lambda c: exitState(p, T, sig, c, choking, **kw)['mass']
    lo = 0.6*c0; hi = lo
    while f(hi) < 0:
        hi *= 1.03
        if hi > 3*c0:
            return None
    x = optimize.brentq(f, hi/1.03, hi, xtol=1e-12, rtol=1e-14); r = exitState(p, T, sig, x, choking, **kw); r['sigma'] = sig; return r


def parasitic(p, r, sr):
    """(4-40) leakage of the open impeller, (4-43) recirculation, (4-32) with (4-31) windage of the disk side only; smooth disk, no
    leakage behind it. sr = gap over radius behind the disk: NOT part of the design data."""
    b, o = r['b'], r['q'].d['outer']; IR = max((b['Deq']/2 - 1)*((p.U2 - r['Cu2'])/r['Cm2'] - 2*abs(math.tan(o['beta2']))), 0) if b['Deq'] > 2 else 0.
    Re = r['rho2']*p.om*p.r2**2/viscosity(r['T2']); return b['IL'], IR, 0.75*max(torque(sr, Re))*r['rho2']*p.U2*p.r2**2/(2*p.m)


def outside(p, r, Ipar):
    """p. 80-81 and (5-43), p. 85: static pressure of the passage, parasitic work added as enthalpy, isentropic to the total state."""
    T02 = p.T01 + (r['IB'] + Ipar)*p.U2**2/p.cp; C2 = math.hypot(r['Cm2'], r['Cu2']); Ts = T02 - C2**2/(2*p.cp); P02 = r['p2']*(T02/Ts)**p.k
    return T02, P02, math.log(P02/p.P01)/(p.k*math.log(T02/p.T01))


# ------------------------------------------------------------------------------------------------ output
def answers():
    print('1 THE RELATIONS AGAINST THE WORKED ANSWERS OF THE BOOK, p. 293-296')
    # the exercise on p. 67 prints Re = 2,000,000; the answers, and the remark in 4.4 that Re lies below 204 600, belong to 200 000
    for Re in (2e5, 2e6): print('  4.3 torque coefficients, s/r 0.02, Re %6.0f: %.5f %.5f %.5f %.5f; book 0.00157 0.00559 0.00726 0.00600' % (Re, *torque(0.02, Re)))
    print('  4.4 Re_s from (4-27), e/r 0.001: %.0f; book 204 600' % (1100*0.001**-0.4/math.sqrt(0.00726)))
    print('  4.5 blade angle for mu 0.52, eta 0.85, parasitic 0.02, lambda 1.1, phi2 0.3, sigma 0.88: %.1f deg; book 45.2' % (math.atan(1.1*0.3/(1 - (0.52/0.85 - 0.02)/0.88))/DEG))
    f = lambda b, x: 0.88*(1 - 1.1*x/math.tan(b*DEG)); v = [f(50, x) for x in (0.2, 0.25, 0.3)]; print('  4.6, 4.7 blade work at 50 deg, phi2 0.20, 0.25, 0.30: %.4f %.4f %.4f; book 0.7176 0.6769 0.6363' % tuple(v))
    T4 = 300*(189.5/197)**(2/7); print('  2.2 diffuser, (2-53) and total pressure loss: T4 %.1f K; book 296.7' % T4)
    print('  2.4 loss coefficient (100 - 99)/(100 - 85) = %.4f; book 0.0667' % (1/15))


def readings(D, G):
    pts = lambda x, p: 100*x/(p.k*math.log(p.d['stage']['tau']))
    print('\n2 WHAT EACH CORRECTED READING CHANGES, on the finished designs, points of stage polytropic efficiency. * = throat too small, diagnostic')
    print('  %-14s %7s | %10s %9s %7s | %8s %8s %8s %7s | %8s | %9s %9s' % ('design', 'L_B/L', 'clear. L_B', 'clear. L', 'diff', 'Re_e', 'smooth', 'rough', 'diff', '(5-30)', 'sum before', 'sum now'))
    for n, p in D.items():
        T = G[n]; a, e, b = budget(p, T, gapLength='camber', wall='smooth'), budget(p, T, wall='smooth'), budget(p, T); s = b['W1sWth'] if not b['choked'] else float('nan')
        print('  %-14s %7.4f | %10.3f %9.3f %+7.3f | %8.1f %8.3f %8.3f %+7.3f | %8s | %9.3f %9.3f' % (n + (' *' if b['choked'] else ''), b['LB']/b['L'], pts(a['ds']['clearance'], p), pts(e['ds']['clearance'], p), pts(e['total'] - a['total'], p),
              b['Ree'], pts(e['ds']['skin friction'], p), pts(b['ds']['skin friction'], p), pts(b['total'] - e['total'], p), 'inactive' if not s >= 1.75 else 'active', pts(a['total'], p), pts(b['total'], p)))
        assert abs(a['IL']/b['IL'] - 1) < 1e-12                             # the leakage work does not depend on that length
    p = next(iter(D.values())); b = budget(p, G[next(iter(D))]); print('  roughness: Ra %.1f um of the design data, e = pi Ra = %.2f um; hydraulic diameter of case A %.2f mm, Re_d %.0f, c_f %.5f. It counts from Re_e = 60 on, (5-4)' % (1e6*p.d['duty']['Ra'], 1e6*math.pi*p.d['duty']['Ra'], 1e3*b['dH'], b['Re'], b['cf']))
    print('  leakage work (4-40): the length cancels. (5-30) acts only from W1s/Wth = 1.75 on')
    print('  figure 5-1, p. 75, log10(400 c_f): d/e 250 at Re 1e5 %.2f, smooth %.2f' % tuple(math.log10(400*skinFriction(1e5, x)) for x in (1/250, 0.)))
    print('\n  tip blockage (4-12) and the distortion loss (5-36), which refers to (4-12) for lambda, p. 84')
    print('  %-14s %8s %8s | %8s %8s %8s | %8s %8s %8s | %8s %8s' % ('design', 'b_th cam', 'suction', 'friction', 'diffus.', 'clear.', 'B2 cam', 'B2 suct.', 'package', 'dist pkg', 'dist 4-12'))
    for n, p in D.items():
        T = G[n]; b = budget(p, T); (x, y, z), AR, bt = tipBlockage(p, b, T); u, _, bc = tipBlockage(p, b, T, 'camber'); lam = 1/(1 - x - y - z)
        c = budget(withExit(p, p.d['outer']['Cm2'], p.d['outer']['Cu2'], p.d['outer']['rho2'], p.d['outer']['T2'], lam, p.d['coeff']['I_B']), T)
        print('  %-14s %8.2f %8.2f | %8.4f %8.4f %8.4f | %8.4f %8.4f %8.4f | %8.3f %8.3f   sum %.3f -> %.3f' % (n + (' *' if b['choked'] else ''), bc/DEG, bt/DEG, x, y, z, sum(u), x + y + z,
              1 - 1/p.d['outer']['lambda'], pts(b['ds']['distortion'], p), pts(c['ds']['distortion'], p), pts(b['total'], p), pts(c['total'], p)))
    print('\n  ideal or actual discharge state in (5-25): sum of the losses, points')
    for n, p in D.items():
        a, b = budget(p, G[n]), budget(p, G[n], fcState='actual'); print('  %-14s %8.3f %8.3f %+8.3f' % (n + (' *' if a['choked'] else ''), pts(a['total'], p), pts(b['total'], p), pts(b['total'] - a['total'], p)))


def closedTable(D, G):
    print('\n3 THE IMPELLER ANALYSIS CLOSED FOR THE FIXED BLADE (figure 5-6). Inlet velocity of the generated blade. Only designs whose throat passes the flow')
    print('  P02/P01: total pressure ratio at the impeller exit with the parasitic work of the package, (6-8). eta: impeller polytropic, total to total, on the total work')
    for n, p in D.items():
        T = G[n]; o = p.d['outer']; Ip = p.d['coeff']['I_par']; t = p.d['tip']
        if T.capacity('generated')['ratio'] < 1:
            print('  %s: capacity over need %.5f, no operating point at this flow' % (n, T.capacity('generated')['ratio'])); continue
        print('  %s: capacity over need %.5f, slip %.5f (package %.5f)' % (n, T.capacity('generated')['ratio'], slip(o['beta2'], math.pi/2, p.Z, p.rm/p.r2), o['sigma']))
        print('    %-44s %8s %8s %8s %8s %8s %8s | %8s %8s %8s' % ('', 'lambda', 'Cm2', 'Cu2', 'W2', 'I_B', 'I', 'P02/P01', 'T02/T01', 'eta'))
        print('    %-44s %8.4f %8.2f %8.2f %8.2f %8.4f %8.4f | %8.4f %8.4f %8.4f' % ('package: design, eta_I, size terms, D5', o['lambda'], o['Cm2'], o['Cu2'], o['W2'], p.d['coeff']['I_B'], p.d['coeff']['I'],
              t['P02']/p.P01, t['T02']/p.T01, math.log(t['P02']/p.P01)/(p.k*math.log(t['T02']/p.T01))))
        for nm, ch, lf in (('explicit losses, lambda of the package', False, o['lambda']), ('explicit losses, lambda (4-12)', False, None), ('the same with the choking loss (5-32)', True, None)):
            r = closed(p, T, ch, lamFixed=lf)
            if r is None:
                sig = slip(o['beta2'], math.pi/2, p.Z, p.rm/p.r2); g = optimize.minimize_scalar(lambda c: -exitState(p, T, sig, c, ch, lamFixed=lf)['mass'], bounds=(0.6*o['Cm2'], 2*o['Cm2']), method='bounded', options=dict(xatol=1e-4))
                print('    %-44s no solution: the exit passes at most %.2f %% of the flow, at Cm2 %.1f m/s' % (nm, 100*(1 - g.fun), g.x)); continue
            T02, P02, eta = outside(p, r, Ip); pt = 100/(p.k*math.log(T02/p.T01))
            print('    %-44s %8.4f %8.2f %8.2f %8.2f %8.4f %8.4f | %8.4f %8.4f %8.4f   losses %.3f points, sum of coefficients %.4f' % (nm, r['lam'], r['Cm2'], r['Cu2'], r['W2'], r['IB'], r['IB'] + Ip, P02/p.P01, T02/p.T01, eta, r['ds']*pt,
                  sum(r['b']['w'].values()) + (r['b']['choking'] if ch else 0)))
        r = closed(p, T, False); u = outside(p, closed(p, T, False, lamFixed=o['lambda']), Ip); v = outside(p, r, Ip); e0 = math.log(t['P02']/p.P01)/(p.k*math.log(t['T02']/p.T01))
        print('    against the package, without choking: P02 %+.2f %% (losses alone %+.2f %%), work I %+.2f %%, eta %+.2f points' % (100*(v[1]/t['P02'] - 1), 100*(u[1]/t['P02'] - 1), 100*((r['IB'] + Ip)/p.d['coeff']['I'] - 1), 100*(v[2] - e0)))
        w = outside(p, r, sum(parasitic(p, r, 0.05))); print('    with the parasitic work of chapter 4 (gap 0.05 r2) instead of (6-8): P02/P01 %.4f, eta %.4f' % (w[1]/p.P01, w[2]))
        L = {a: 100*v/(p.k*math.log(1 + (r['IB'] + Ip)*p.U2**2/p.cp/p.T01)) for a, v in r['b']['ds'].items()}
        print('    losses without choking, points: ' + ', '.join('%s %.3f' % q for q in L.items()))
        print('    D_eq %.3f, W2/W1 %.3f, W1s/Wth %.3f' % (r['b']['Deq'], r['W2']/r['b']['W1'], r['b']['W1sWth']))
        for sr in (0.02, 0.05, 0.10):
            a = parasitic(p, r, sr); print('    parasitic work with a gap of %.2f r2 behind the disk: leakage %.5f, recirculation %.5f, windage %.5f, sum %.5f; (6-8) %.5f' % (sr, *a, sum(a), Ip))
        verify(p, T, r)


def verify(p, T, r):
    """Conservation, the zero-loss limit, and the same root by a simultaneous solution."""
    b = r['b']; C2 = math.hypot(r['Cm2'], r['Cu2']); U1 = p.om*p.rm; T1r = b['T01r']
    roth = (p.cp*b['T02r'] - p.U2**2/2)/(p.cp*T1r - U1**2/2) - 1
    euler = (p.cp*r['T2'] + C2**2/2 - p.cp*p.T01)/(p.U2*r['Cu2'] - U1*p.Cu1) - 1
    ent = p.k*math.log(r['T2']/p.T01) - math.log(r['p2']/p.P01) - r['ds']   # s2 - s1 from the end states against the sum of the steps
    z = closed(p, T, False, lossFree=True); s0 = p.k*math.log(z['T2']/p.T01) - math.log(z['p2']/p.P01)
    sig = r['sigma']; o = p.d['outer']; x0 = np.array([o['Cm2'], o['rho2'], o['T2'], o['lambda']])

    def F(x):
        c, rho, T2, lam = x*x0; IB = sig*(1 + lam*c/p.U2*math.tan(o['beta2'])) - U1*p.Cu1/p.U2**2
        q = withExit(p, c, IB*p.U2 + U1*p.Cu1/p.U2, rho, T2, lam, IB); g = budget(q, T); t = g['T02r'] - g['W2']**2/(2*p.cp)
        return [rho*c*o['A2']/p.m - 1, g['p02']*(t/g['T02r'])**p.k/(p.R*t)/rho - 1, t/T2 - 1, lam*(1 - sum(tipBlockage(q, g, T)[0])) - 1]
    y, info, ok, msg = optimize.fsolve(F, np.ones(4), xtol=1e-13, full_output=True); y = y*x0
    print('    checks: mass %.1e, rothalpy %.1e, Euler work %.1e, entropy %.1e, entropy without losses %.1e; simultaneous solution Cm2 %+.1e, lambda %+.1e (relative)' % (r['mass'], roth, euler, ent, s0, y[0]/r['Cm2'] - 1, y[3]/r['lam'] - 1))
    assert max(map(abs, (r['mass'], roth, euler, ent, s0))) < 1e-9 and abs(y[0]/r['Cm2'] - 1) < 1e-8, (r['mass'], roth, euler, ent, s0, y)


def sensitivity(D, G):
    print('\n4 HOW FIRMLY (4-13) FIXES THE ANGLE: B2 on the finished designs with the suction-surface angle at other span positions')
    for n, p in D.items():
        T = G[n]; b = budget(p, T); print('  %-14s ' % n + ', '.join('f %.2f: %.2f deg, B2 %.4f' % (f, tipBlockage(p, b, T, 'suction', f)[2]/DEG, sum(tipBlockage(p, b, T, 'suction', f)[0])) for f in (0.25, 0.5, float(p.span(p.rm)), 0.75)))


def packageRelations(J, name):
    print('\n5 THE IMPELLER RELATIONS OF THE PACKAGE AGAINST THE PRINTED EQUATIONS: largest relative difference, and the area A1 in (6-4)')
    for k, n in name.items():
        d = J[k]; o, c, i = d['outer'], d['coeff'], d['inlet']; s = i['state']; ph = c['phi']; W = o['W1'] + o['W2']; r2 = d['duty']['r2']
        b1 = i['beta1h'] + (i['r1m'] - i['r1h'])/(i['r1s'] - i['r1h'])*(i['beta1s'] - i['beta1h'])
        K = lambda A: 1 + (0.3 + (o['b2']/o['LB'])**2)*o['b2']*(o['A2']*math.cos(o['beta2']))**2/(o['LB']*(A*math.cos(b1))**2)             # (6-4)
        lam = lambda A: 1.02*(K(A) + (0.00175/ph)**2 + 0.0015/ph - 0.022*math.log(ph))                                                  # (6-5), open impeller
        I = 0.68 - (ph/0.37)**3 + 0.002/ph; ev = (0.59 + 0.7*ph - 7.5*ph**2 - 0.00025/ph)/I; Z = int(round(o['ZI_round']))
        q = {'(6-2) I': I/c['I'], '(6-2) eta': (ev - 0.017/(0.04 + 5*ph + ev**3))/c['eta_p_corr'], '(6-5)': lam(s['A1_ann'])/o['lambda'], '(6-8)': 0.002/ph/c['I_par'], '(6-9)': (0.95 - 0.0005/ph)/o['etaI_eq69'],
             '(6-10)': math.tan(math.pi/2 - o['alpha2'])/(0.26 + 3*ph), '(6-20)': o['sigma']*(1 + o['lambda']*o['Cm2']/c['U2']*math.tan(o['beta2']))/c['I_B'],
             '(6-22)': 2*2*math.pi*2*r2*c['U2']*c['I_B']/(Z*o['LB'])/W/o['BL'], '(4-7) to (4-10)': slip(o['beta2'], math.pi/2, Z, i['r1m']/r2)/o['sigma']}
        a, b = lam(s['A1_ann']), lam(s['A1_eff']); w = max(q, key=lambda x: abs(q[x] - 1))
        print('  %-14s largest %.1e in %s | A1: open annulus (package) lambda %.5f, area between the blades %.5f; backsweep at equal work and slip %.3f -> %.3f deg' % (n, abs(q[w] - 1), w, a, b, o['beta2']/DEG, math.atan(math.tan(o['beta2'])*a/b)/DEG))


if __name__ == '__main__':
    J = load(*sys.argv[1:]); name = {'M1_A': 'case A, 80000', 'P_54p2304_0': 'reference', 'P_62_6': '62/6', 'P_62_8': '62/8', 'P_64_8': '64/8', 'P_62_10': '62/10', 'P_64_14': '64/14'}
    D = {v: generatedState(Impeller(J[k])) for k, v in name.items()}; G = {n: Throat(p) for n, p in D.items()}
    print('Designs: %s. Inlet velocity solved on the generated blade.\n' % ', '.join('%s (%d blades)' % (n, p.Z) for n, p in D.items()))
    answers(); readings(D, G); closedTable(D, G); sensitivity(D, G); packageRelations(J, name)
