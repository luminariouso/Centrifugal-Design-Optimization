#!/usr/bin/env python3
"""Throat-choke investigation (docs/04). Uses independent_chain.py only -- no MATLAB."""
import math, sys, json
import numpy as np
from independent_chain import *

def margin(c, inl, A, r): return A*flux_max(c, inl['om']*r)/c['m_dot']-1
def full(c, **kw):
    gk = {k: kw.pop(k) for k in ('tB2', 'ramp', 'arc_shroud', 'NM') if k in kw}
    D = design(c, **kw); g = geometry(D, **gk); th = throat_3d(g, D['Z']); return D, g, th, margin(c, D['inl'], th['A'], th['rrms'])
def consistent_LB(c, **kw):
    """S fig 3.5/3.6, A p.121: L_B from the generated geometry, iterated with Z. Mean of hub and shroud camber lengths."""
    LB = c['r2']
    for _ in range(40):
        D = design(c, LB=LB, **{k: v for k, v in kw.items() if k in ('tB1',)}); g = geometry(D, **{k: v for k, v in kw.items() if k in ('tB2', 'ramp')})
        n = g['LBm']
        if abs(n-LB) < 1e-7: break
        LB += .6*(n-LB)
    return LB

c0 = CASES['jetcat_m1']; cn = CASES['nasa_m1']
ref = json.load(open(sys.argv[1])); r3 = ref['jetcat_m3']; c3 = {k: r3[k] for k in ('m_dot', 'N', 'r2', 'r1h', 'T01', 'P01', 'alpha1p')}
cases = {'jetcat_m1': c0, 'nasa_m1': cn, 'jetcat_m3': c3}

print('== 1. Three throat definitions (mm^2) and margins')
for n, c in cases.items():
    D, g, th, m = full(c); au = throat_aungier(g, D['Z']); an = throat_aungier(g, D['Z'], anchored=True); ch = channel_area(g, D['Z']); i = np.argmin(ch[g['zeta'] < .6])
    r = th['rrms']; f = lambda A: 100*margin(c, D['inl'], A, r)
    loc = sum(a*flux_max(c, D['inl']['om']*rr) for a, rr in th['strips'])*D['Z']
    print(f"{n}: 3D min spacing {1e6*th['A']:.1f} ({100*m:+.1f}%) | Aungier 7-50..53 {1e6*au['A']:.1f} ({f(au['A']):+.1f}%) | anchored at LE {1e6*an['A']:.1f} ({f(an['A']):+.1f}%) | channel min {1e6*ch[i]:.1f} at zeta {g['zeta'][i]:.3f} ({f(ch[i]):+.1f}%) | CR 11.29 at LE {1e6*A_LE(c,D['inl'],D['Z'],D['tB1']):.1f} ({f(A_LE(c,D['inl'],D['Z'],D['tB1'])):+.1f}%), with t=tB2 {1e6*A_LE(c,D['inl'],D['Z'],g['tB2']):.1f} ({f(A_LE(c,D['inl'],D['Z'],g['tB2'])):+.1f}%) | spanwise-local choke {100*(loc/c['m_dot']-1):+.1f}%")
    s = 0
    for a, rr in th['strips']:                      # normal shock where the upstream relative Mach number exceeds 1
        W = math.hypot(D['inl']['Cm1'], D['inl']['om']*rr); M = W/math.sqrt(G*R*D['inl']['T1'])
        p = 1.0 if M <= 1 else ((1.2*M*M/(1+.2*M*M))**3.5)*((2.8*M*M-.4)/2.4)**-2.5
        s += a*p*flux_max(c, D['inl']['om']*rr)
    print(f"     inlet M_rel mean {D['inl']['M1m']:.3f}, shroud {D['inl']['M1s']:.3f}; with normal-shock p0 loss {100*(s*D['Z']/c['m_dot']-1):+.1f}%; Z {D['Z']}, LB used 63.5, generated LB hub/mean/shroud {1e3*g['LBh']:.1f}/{1e3*g['LBm']:.1f}/{1e3*g['LBs']:.1f} mm")

print('\n== 2. Grid convergence, jetcat_m1 (independent code)')
D = design(c0)
for NM in (101, 201, 401, 801, 1601, 3201):
    g = geometry(D, NM=NM); print(NM, ' '.join(f"NL={NL}: {1e6*throat_3d(g, D['Z'], NL=NL)['A']:.2f}" for NL in (11, 21, 41, 81)))

print('\n== 3. Equal-meridional-fraction shroud stations (S p.33, app. B) vs the code\'s equal spacing in the rotated spline frame')
for n, c in cases.items():
    D, g, th, m = full(c); D2, g2, th2, m2 = full(c, arc_shroud=True)
    sa = np.r_[0, np.cumsum(np.hypot(np.diff(g['sz']), np.diff(g['sr'])))]; sa /= sa[-1]
    print(f"{n}: true shroud fraction at index zeta=0.10 is {np.interp(.1,g['zeta'],sa):.3f}, at 0.25 {np.interp(.25,g['zeta'],sa):.3f}; margin {100*m:+.2f}% -> {100*m2:+.2f}%; betaBar_h {math.degrees(g['betaBar']):.2f} -> {math.degrees(g2['betaBar']):.2f} deg; wrap {math.degrees(g['thh'][-1]):.1f} -> {math.degrees(g2['thh'][-1]):.1f} deg")

print('\n== 4. L_B consistency (thesis fig 3.5-3.6: L_B from the geometry)')
for n, c in cases.items():
    LB = consistent_LB(c); D, g, th, m = full(c, LB=LB); D0, _, _, m0 = full(c)
    print(f"{n}: LB r2=63.5 -> {1e3*LB:.2f} mm; Z free {D0['Zfree']:.2f}->{D['Zfree']:.2f}, Z {D0['Z']}->{D['Z']}; margin {100*m0:+.1f}% -> {100*m:+.1f}%")

print('\n== 5. Sequential attribution of the deficit (fixed inlet, jetcat_m1 / nasa_m1 / jetcat_m3)')
for n, c in cases.items():
    D, g, th, m = full(c); inl, Z = D['inl'], D['Z']; r = th['rrms']; Ast = c['m_dot']/flux_max(c, inl['om']*r)
    a0 = A_LE(c, inl, Z, 0.); a1 = A_LE(c, inl, Z, D['tB1']); g1 = geometry(D, tB2=D['tB1']); a2 = throat_3d(g1, Z)['A']; a3 = th['A']
    p = lambda a: 100*(a/Ast-1)
    print(f"{n}: A*={1e6*Ast:.0f} | LE, no metal {1e6*a0:.0f} ({p(a0):+.1f}%) | - LE metal Z*tB1*L {p(a1)-p(a0):+.1f} -> {p(a1):+.1f}% | LE->throat camber, height (t const) {p(a2)-p(a1):+.1f} -> {p(a2):+.1f}% | thickness ramp tB1->2tB1 {p(a3)-p(a2):+.1f} -> {p(a3):+.1f}%")
