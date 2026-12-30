#!/usr/bin/env python3
"""Aungier (1995b), J. Turbomach. 117(3), 360-366, against Aungier (2000), sections 4.1 to 5.3, on the generated impellers.

    python3 primarySource.py check.json designs1.json > results/s2a_primary_source.txt        (names: dumpDesigns.m)

READ ONLY. Nothing here is used by the MATLAB package and no constant is fitted. The 1995 equations were read from the printed
page; the 2000 equations from a scanned text layer. set1995() is written from the 1995 paper alone and shares with lossBudget()
only the inputs: velocities, lengths, friction factor and hydraulic diameter. Equation numbers in brackets: 1995 / 2000."""
import math
import os
import sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import impeller1d as I

AREAS = ('geometric', 'sizing', 'generated', 'open')


def set1995(p, b, T):
    """Head losses U2^2 dq [J/kg] of the 1995 paper, eqs (15) to (28). b: result of lossBudget for the same state, T: capacity()."""
    s, d = b['state'], p.d; o, c = d['outer'], d['coeff']
    W1, W2, Wth = b['W1'], b['W2'], b['WthUsed']; b1, b2 = p.rs - p.rh, d['geom']['b2geo']; h = {}
    inc = [0.4*(float(s.flow(r)['W']) - s.Cm1/math.cos(float(p.beta_le(r))))**2 for r in (p.rh, p.rm, p.rs)]        # (16)
    h['incidence'] = p.weigh(*inc)
    h['entrance diffusion'] = max(0.4*(W1 - Wth)**2 - h['incidence'], 0)                                             # (17)
    h['skin friction'] = 2*b['cf']*max((W1**2 + W2**2)/2, (Wth**2 + W2**2)/2)*b['LB']/b['dH']                        # (22)
    dW = 2*math.pi*2*p.r2*p.U2*c['I_B']/(p.Z*b['LB']); h['blade loading'] = dW**2/48                                 # (12), (23)
    h['hub to shroud'] = ((math.pi/2)/b['L']*(b1 + b2)/2*(W1 + W2)/2)**2/12                                          # (23)
    h['distortion'] = 0.5*(o['lambda'] - 1)**2*o['Cm2']**2                                                           # (24)
    dp = p.m*(p.r2*o['Cu2'] - p.rm*p.Cu1)/(p.Z*(p.rm + p.r2)/2*(b1 + b2)/2*b['LB']); u = 0.816*math.sqrt(2*dp/o['rho2'])     # (39), (40)
    h['clearance'] = o['rho2']*p.Z*d['duty']['clearance']*b['LB']*u*dp/(p.m*s.rho1)                                  # (25), (41); density as in 2000
    Wm = (W1 + W2 + dW)/2; D = Wm/W2; Ws = W2 if D <= 2 else W2*D/2                                                  # (11), (26)
    Wo = math.hypot(o['Cm2']*o['A2']/(math.pi*2*p.r2*b2), p.U2 - o['Cu2']); h['wake mixing'] = 0.5*(Ws - Wo)**2      # (26)
    M1 = W1/s.a1; h['supercritical Mach'] = 0.2*((M1 - b['Mcr'])*Wm)**2 if M1 > b['Mcr'] else 0.                     # (27), (28)
    fc = 2*b['T02r']/(b['T01r'] + b['T02r'])*2*(b['p01r'] - s.p1)/(s.rho1*W1**2)                                     # (32)
    q = 1/T['ratio']; x95 = 10*(1.1 - q)                                                                             # (21) as printed
    return h, fc, x95, D


def entropy1995(p, total, fc):
    """ds/R from (33): the head IB U2^2 less fc sum dq U2^2 is the isentropic head of the discharge total pressure."""
    H = p.d['coeff']['I_B']*p.U2**2/(p.cp*p.T01); return p.k*(math.log(1 + H) - math.log(1 + H - fc*total/(p.cp*p.T01)))


def blockage(p, b, T, b95):
    """Tip blockage (7) and (4-12). Blade angle at the throat: generated surface, throat position of the middle layer."""
    o, g = p.d['outer'], p.d['geom']; z = np.ravel(p.d['throat']['zeta']); j = int(np.argmin(abs(p.zeta - z[len(z)//2])))
    X, dX = p.surface(0.5, j); bt = float(p.angle(X, dX)[0]); A1 = p.m/(p.rho1*p.Cm1); b2, LB, W1, W2 = g['b2geo'], b['LB'], b['W1'], b['W2']
    AR = o['A2']*math.cos(o['beta2'])/(A1*math.cos(bt)); rest = (0.3 + (b2/LB)**2)*AR**2*o['rho2']*b2/(p.rho1*LB) + p.d['duty']['clearance']/(2*b2)
    pv1 = b['p01r'] - b['state'].p1; T2 = o['T2']; pv2 = o['P2']*(((T2 + W2**2/(2*p.cp))/T2)**p.k - 1)
    old = (b95['skin friction'] + b95['hub to shroud'])/W2**2 + rest                                                 # (7)
    new = b['w']['skin friction']*pv1/pv2*math.sqrt(W1*b['dH']/(W2*b2)) + rest                                       # (4-12)
    return old, new, 1 - 1/o['lambda'], AR


def curvature(p):
    """kappa_1 = d alpha_c/dm at the leading edge of hub, shroud and mean line, and the change of Cm1 it makes, (15) / (5-26)."""
    g = p.d['geom']; out = []
    for z, r in ((g['hub_z'], g['hub_r']), (g['shr_z'], g['shr_r']), ((np.ravel(g['hub_z']) + np.ravel(g['shr_z']))/2, (np.ravel(g['hub_r']) + np.ravel(g['shr_r']))/2)):
        z, r = np.ravel(z), np.ravel(r); m = np.concatenate([[0], np.cumsum(np.hypot(np.diff(z), np.diff(r)))])
        dz, dr = np.gradient(z, m, edge_order=2), np.gradient(r, m, edge_order=2); out.append(float(np.gradient(np.arctan2(dr, dz), m, edge_order=2)[1]))
    return out


def report(n, d):
    p = I.Impeller(d); T = I.Throat(p); th = d['throat']; pts = 100/(p.k*math.log(d['stage']['tau'])); G = {a: T.capacity(a) for a in AREAS}
    if not T.capacity('generated')['ratio'] >= 1: n = n + '  [THROAT TOO SMALL: every loss below is a diagnostic with sonic throat velocity]'
    print(f"\n==== {n}: Z {p.Z}, stage PR {d['stage']['PR_stage']:.4f}, flow coefficient {d['coeff']['phi']:.4f}, U2/a01 {p.U2/math.sqrt(p.g*p.R*p.T01):.4f}")
    print(f"throat area: independent {1e6*T.A:.3f}, package {1e6*th['A_th']:.3f} mm2 ({100*(T.A/th['A_th'] - 1):+.3f} %)")
    for a in AREAS:
        c = G[a]; b = I.lossBudget(p, area=a)
        print(f"  {a:10s} x {c['x']:.4f} Cr {c['Cr']:.5f} capacity/need {c['ratio']:.5f} Wth {c['Wth']:.2f} W1s/Wth {c['stall']:.4f} | {'CHOKES' if b['choked'] else f"entrance diffusion {b['ds']['entrance diffusion']*pts:.3f}, choking {b['dsChoking']*pts:.3f} points"}, X {b['X']:+.3f}, X as printed in 1995 {10*(1.1 - 1/c['ratio']):+.3f}")
    k = curvature(p); b1 = p.rs - p.rh
    print(f"  curvature at the leading edge, 1/m: hub {k[0]:.2f}, shroud {k[1]:.2f}, mean line {k[2]:.2f}; Cm1 at hub and shroud changes by -/+ {100*k[2]*b1/2:.1f} %")
    q0 = p.weigh(*[float(p.aungier(r, float(p.beta_le(r)))) for r in (p.rh, p.rm, p.rs)]); cv = [1 - k[2]*b1/2, 1, 1 + k[2]*b1/2]
    q1 = p.weigh(*[float(p.aungier(r, float(p.beta_le(r)), Cm=p.Cm1*f)) for r, f in zip((p.rh, p.rm, p.rs), cv)])
    v = [float(p.aungier(r, float(p.beta_le(r))))*float(p.shock(p.flow(r)['M'])[3])**2 for r in (p.rh, p.rm, p.rs)]
    print(f"  incidence without metal, J/kg: uniform Cm1 {q0:.1f}; with the curvature correction {q1:.1f}; with the velocities behind the normal shock {p.weigh(*v):.1f}")
    for ahead in (False, True):
        b = I.lossBudget(p, ahead=ahead); s = b['state']; h, fc, x95, D = set1995(p, b, G['generated']); w = b['w']; q = b['W1']**2/2
        print(f" inlet velocities {'AHEAD of' if ahead else 'BETWEEN'} the blades: Cm1 {s.Cm1:.2f}, W1 {b['W1']:.2f} m/s, Mach hub/mean/shroud " + '/'.join(f"{float(s.flow(r)['M']):.4f}" for r in (p.rh, p.rm, p.rs)))
        # what the 2000 form adds, in two steps, both 1:10:1 at the package's mean radius: the average (local energies in 1995, local
        # coefficients times the mean W1^2/2 in 2000), then the metal term alone in the second average (review of 29 December 2026)
        co = lambda metal: s.weigh(*[float(s.aungier(r, float(p.beta_le(r)), metal=metal)/(s.flow(r)['W']**2/2)) for r in (p.rh, p.rm, p.rs)])*q
        step = co(False) - h['incidence']; metal = co(True) - co(False)
        print('   J/kg        1995     2000   difference')
        for a in h:
            print(f"   {a:19s}{h[a]:8.2f} {w[a]*q:8.2f} {w[a]*q - h[a]:+10.2e}" + (f"   of it: metal term, 2000 only {metal:.2f}; other average {step:.2f}" if a == 'incidence' else ''))
        print(f"   normal shock        {'':8s} {w['normal shock']*q:8.2f}   no equation in either text; perfect-gas normal shock")
        tot = sum(h.values()) + w['normal shock']*q; e95 = entropy1995(p, tot, fc); e00 = b['total']
        e0m = I.lossBudget(p, incidence='kovar14', ahead=ahead, mixing='aungier1995')['total']
        print(f"   correction factor fc: 1995 {fc:.4f} on the head, 2000 {b['fc']:.4f} on the pressure")
        print(f"   impeller loss, points of eta_p, choking left out: 1995 set {e95*pts:.3f}; 2000 set {e00*pts:.3f}; 1995 terms applied the 2000 way {e0m*pts:.3f}")
        print('   2000 set by term, points: ' + ', '.join(f"{a} {v*pts:.3f}" for a, v in b['ds'].items()))
        print(f"   package eta_I row {np.ravel(d['lossTrace']['points'])[1]:.3f}, size row {np.ravel(d['lossTrace']['points'])[2]:.3f}; D_eq {D:.3f}; D5 row {np.ravel(d['lossTrace']['points'])[3]:.3f} against wake mixing 1995 {fc*h['wake mixing']/tot/fc*e95*pts:.3f}, 2000 {b['ds']['wake mixing']*pts:.3f}")
        o, nw, now, AR = blockage(p, b, T, h); print(f"   tip blockage: 1995 (7) {o:.4f}, 2000 (4-12) {nw:.4f}, package from (6-5) {now:.4f}; A_R {AR:.3f}")


if __name__ == '__main__':
    D = I.load(*sys.argv[1:])
    print('Aungier (1995b) against Aungier (2000) on generated impellers. Points: entropy rise over cp ln(tau).')
    for n, d in D.items():
        report(n, d)
