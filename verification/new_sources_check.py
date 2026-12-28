#!/usr/bin/env python3
"""Checks against two papers read after the first audit pass (docs/02 section 10):
  Aungier (1995), ASME 95-GT-78, eq (12): sin(beta1) >= 1.2 W1/a1*'   (same as Aungier 2000, eq 6-15)
  Johnston and Dean (1966), eqs (25), (26): sudden-expansion loss; p. 59: friction coefficient 0.005 to 0.01
ANALYSIS ONLY: the MATLAB package is not changed.
Usage: python3 new_sources_check.py matlab_reference.json"""
import math, sys
from throat_corrections import CASES, FACT, SRC, run, line        # reads the JSON given on the command line
from tip_transition_check import held_P0
from independent_chain import *

deg = math.degrees

def limit(D):
    """a1*' = critical sonic speed in the relative frame, from the relative total temperature at the mean radius.
    Returns the right-hand side of (12) as printed (W1) and with the meridional component (Cm1 = W1 sin alpha1')."""
    i = D['inl']; T0r = i['T1']+i['W1m']**2/(2*CP); a = math.sqrt(2*G*R*T0r/(G+1))
    return 1.2*i['W1m']/a, 1.2*i['Cm1']/a, a

def solve_i1(c, on):
    """Smallest mean incidence that satisfies the meridional form of (12). The blade count is an integer, so the
    required incidence can jump; bisection on the sign of the constraint does not need it to be continuous."""
    def ok(i1):
        D = run(c, on, i1=i1)[0]; return math.sin(math.radians(90-c['alpha1p']+i1)) >= limit(D)[1]
    lo, hi = 0., 20.
    if ok(lo): return 0.
    assert ok(hi)
    while hi-lo > 1e-3:
        m = .5*(lo+hi); lo, hi = (lo, m) if ok(m) else (m, hi)
    return hi

print('== A. Aungier (1995) eq (12) at the mean radius, tangent angles')
for n, c in CASES.items():
    D = run(c)[0]; p, m, a = limit(D); s = math.sin(math.radians(90-c['alpha1p']))
    print(f"  {n}: sin(beta1) at i1 = 0 is {s:.3f}.  W1/a1*' = {D['inl']['W1m']/a:.3f}.  Needed as printed {p:.3f} ({'impossible, above 1' if p > 1 else 'possible'}); with the meridional velocity {m:.3f}")

print('\n== B. Is the printed form usable at all? Relative Mach number above which i1 = 0 violates it, alpha1\' = 30 deg from tangent')
for tag, k in (('as printed, W1', 1.), ('meridional, W1 sin(alpha1\')', .5)):
    x = .5/(1.2*k); M = math.sqrt(2*x*x/((G+1)-(G-1)*x*x)); print(f"  {tag:30s} W1/a* = {x:.3f}, M' = {M:.3f}")
x = math.sin(math.radians(17.5))/1.2; print(f"  vane, beta3 = 17.5 deg (his defaults alpha3 = 18, i3 = -0.5): as printed C3/a* <= {x:.3f}, i.e. M3 <= {math.sqrt(2*x*x/(2.4-.4*x*x)):.2f}; meridional C3/a* <= {x/math.sin(math.radians(18)):.3f}, M3 <= {math.sqrt(2*(x/math.sin(math.radians(18)))**2/(2.4-.4*(x/math.sin(math.radians(18)))**2)):.2f}")

print('\n== C. Flow margin the meridional form guarantees at the leading edge, rho* a* sin(beta1)/(rho1 Cm1)')
for M in (.8, .9, 1., 1.1):
    x = M*math.sqrt(2.4/(2+.4*M*M)); need = max(1.2*x, 1.); r = (1.2/(1+.2*M*M))**2.5; print(f"  M1' = {M:.1f}: sin(beta1)/sin(alpha1') >= {need:.3f}, margin {100*(need/(r*x)-1):+.1f} %")

print('\n== D. Throat margin with the incidence from the meridional form')
for tag, on in (('Sprint 1 default', ()), ('sources followed', SRC), ('sources + CR thickness', FACT)):
    for n, c in CASES.items():
        i1 = solve_i1(c, on); r = run(c, on, i1=i1); i = r[0]['inl']; slack = math.sin(math.radians(90-c['alpha1p']+i1))-limit(r[0])[1]; assert slack >= 0
        ale = A_LE(c, i, r[0]['Z'], r[0]['tB1']); x = ale/r[2]['A']; Cr = min(math.sqrt(x), 1-(x-1)**2)
        st = stage(c, r[0]['tip'], vaneless(c, r[0]['tip'], held_P0(c, r[0]['tip'], r[1]['b2geo']), r[1]['b2geo'])['P05'])
        print(f"  {tag:24s}{n:10s} i1 {i1:+5.1f}  hub {deg(i['i1h']):+5.1f}  shroud {deg(i['i1h'])/4:+4.1f} deg   Z {r[0]['Z']:2d}   margin {r[3]:+6.1f} %   Cr Ath/A* {Cr*(1+r[3]/100):.3f}   PR {st['PR']:.3f}")

print('\n== E. Johnston and Dean (1966) mixing loss, tip state of Sprint 1')
for n, c in CASES.items():
    D = design(c); t = D['tip']; g = geometry(D); m = mixed_out(c, t, g['b2geo']); AR = 1/m['Q']; rho = m['p']/(R*m['T'])
    lam_i = t['Cu2']/m['Cm']; jd = ((1-AR)/AR)**2*.5*rho*m['Cm']**2
    print(f"  {n}: jet area ratio {AR:.3f} (wake fraction eps {1-AR:.3f}), swirl lambda_i {lam_i:.2f};  eq (26), incompressible {100*jd/t['P02']:.2f} % of p02;  compressible balance (Sprint 1) {100*(1-m['P0']/t['P02']):.2f} %;  M2 {m['M']:.2f}")

print('\n== F. Diffuser friction: c_f in the tool against the 0.005 to 0.01 recommended by Johnston and Dean, p. 59')
for n, c in CASES.items():
    D = design(c); t = D['tip']; g = geometry(D); m = mixed_out(c, t, g['b2geo']); C = math.hypot(m['Cm'], t['Cu2']); rho = m['p']/(R*m['T'])
    Re = rho*C*g['b2geo']/mu_air(m['T']); f = (1.8e5/Re)**.2; out = []
    for k in (.005/f, .0075/f, .01/f, .010, .025):
        st = stage(c, t, vaneless(c, t, m, g['b2geo'], k=k)['P05']); out.append(f"cf {k*f:.4f} (k {k:.4f}): eta_p {st['eta_p']:.4f}, PR {st['PR']:.3f}")
    print(f"  {n}: Re = {Re:.2e}\n      "+'\n      '.join(out))
