#!/usr/bin/env python3
"""From the corrected-design margins of the December 2026 audit to those of docs/11, one change at a time.

The audit computed its corrected designs in Python (throat_corrections.py) with four simplifications:
  (a) mid-passage blockage with ONE mean blade angle and ONE mean thickness, not local values as in Schiff (3.61)
  (b) tapered case only: inlet sized with the mean leading-edge thickness 0.010 r2, blade built with 0.015 -> 0.005 r2
  (c) tapered case only: linear thickness ramp, where the package's 'tapered' law is elliptical
  (d) L_B along the mid-span line of the 3D surface, not along the App. C mean streamline
JetCat mode 1. Analysis only; no package result is changed. Usage: python3 audit_reconciliation.py source_reference.json"""
import contextlib, io, json, math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy import optimize
import independent_sources as S
from independent_chain import CP, G, R, throat_3d, flux_max

src = json.load(open(sys.argv[1])); base = src['m1_D14_Z14']; tap = src['m1_D14_D6_Z14']; r2 = base['r2']
sys.argv = [sys.argv[0], os.path.join(os.path.dirname(os.path.abspath(__file__)), 'matlab_reference.json')]
import throat_corrections as T
S.NM = 2001

def midspan(b): return np.sum(np.linalg.norm(np.diff(.5*(b['Xh']+b['Xs']), axis=0), axis=1))

def hypothesis(c, Z):
    """incidence that meets sin(beta1, tangent) = 1.2 Cm1/a1*' (HYPOTHESIS, docs/11 D7)"""
    def f(i):
        q = S.inlet(dict(c, i1=i), Z); a = math.sqrt((G-1)*CP*2*(q['T1']+q['W1m']**2/(2*CP))/(G+1))
        return math.cos(math.radians(c['alpha1p']-i))-1.2*q['Cm1']/a
    return optimize.brentq(f, 0, 15)

def solve(c, cin, length, hyp):
    for Z in range(11, 20):
        c1, c2 = dict(c, Z=Z, i1=0.), dict(cin, Z=Z, i1=0.)
        if hyp: c1['i1'] = c2['i1'] = hypothesis(c2, Z)
        inl = S.inlet(c2, Z); L = lambda b: midspan(b) if length == '3D' else b['LB']
        LB = optimize.newton(lambda x: L(S.blade(c1, inl, S.tip(c1, inl, Z, x, False), Z))-x, 1.18*r2, x1=1.2*r2, tol=1e-9)
        t = S.tip(c1, inl, Z, LB, False)
        if t['BL'] <= .9*(1+1e-6): break
    b = S.blade(c1, inl, t, Z); th = throat_3d(b, Z, NL=21)
    return Z, c1['i1'], math.degrees(b['i_real']), LB, t['BL'], 100*(th['A']*flux_max(c1, inl['om']*th['rrms'])/c1['m_dot']-1)

def show(tag, r): print(f"  {tag:62s} Z {r[0]:2d}  i1 {r[1]:+5.2f} / {r[2]:+5.2f} deg  L_B {1e3*r[3]:6.2f}  BL {r[4]:.4f}  margin {r[5]:+6.2f} %")

def audit(on, i1=None):
    D, g, th, m = T.run(T.CASES['jetcat_m1'], on, i1=i1); i = D['inl']; f = (i['r1m']-D['c']['r1h'])/(i['r1s']-D['c']['r1h'])
    z = g['zeta'][:3]; d = lambda X: (-3*X[0]+4*X[1]-X[2]); v = (1-f)*d(g['Xh'])+f*d(g['Xs'])
    return D['Z'], i1 or 0., math.degrees(math.atan2(v[1], math.hypot(v[0], v[2])))+D['c']['alpha1p'], D['LB'], D['tip']['BL'], m

uni = dict(tap, tB1=.010*r2, taper=1.)
print('JetCat mode 1, 80 000 rpm. i1 = requested / realized mean incidence\n\nSources followed (D1 to D4), package thickness')
show('audit', audit(T.SRC)); show('(a) local blockage, Schiff (3.61)', solve(base, base, '3D', False)); show('(d) L_B from App. C  = docs/11', solve(base, base, 'C', False))
for hyp, tag in ((False, '+ tapered thickness (D6)'), (True, '+ tapered thickness and the D7 HYPOTHESIS')):
    print('\nSources followed '+tag); lin = dict(tap, tapered=0)
    i = None
    if hyp:
        with contextlib.redirect_stdout(io.StringIO()): import new_sources_check as N
        i = N.solve_i1(T.CASES['jetcat_m1'], T.FACT)
    show('audit', audit(T.FACT, i)); show('(a) local blockage and thickness, Schiff (3.61)', solve(lin, uni, '3D', hyp))
    show('(b) inlet sized with the thickness of the blade', solve(lin, lin, '3D', hyp)); show("(c) elliptical ramp of the 'tapered' law", solve(tap, tap, '3D', hyp))
    show('(d) L_B from App. C  = docs/11', solve(tap, tap, 'C', hyp))
