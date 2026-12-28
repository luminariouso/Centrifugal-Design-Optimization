#!/usr/bin/env python3
"""docs/03, items 6 and 7: impeller-to-diffuser continuity and the mixing loss.
Compares the two readings of the tip distortion factor and the two transition rules.
  reading 'code'    A2 = lambda m/(rho2 Cm2): the correlated flow angle belongs to the core flow
  reading 'source'  A2 = m/(rho2 Cm2):        Schiff (3.53) p.31, Aungier (4-3), (4-5), (6-20)
Usage: python3 tip_transition_check.py matlab_dump.json"""
import json, math, sys
from scipy import optimize
from independent_chain import *

def held_P0(c, t, b2g):
    """mass, angular momentum and total enthalpy conserved, P0 unchanged (Aungier sec 9.4 rule)"""
    A = 2*math.pi*c['r2']*b2g; r0 = t['P02']/(R*t['T02'])
    f = lambda Cm: r0*(1-(Cm**2+t['Cu2']**2)/(2*CP*t['T02']))**(1/(G-1))*Cm*A-c['m_dot']
    Cm = optimize.brentq(f, 1, t['Cm2']*1.05); T = t['T02']-(Cm**2+t['Cu2']**2)/(2*CP)
    return dict(Cm=Cm, T=T, p=t['P02']*(T/t['T02'])**K_, P0=t['P02'], M=math.hypot(Cm, t['Cu2'])/math.sqrt(G*R*T), al=math.atan2(t['Cu2'], Cm))

if __name__ == '__main__':
    ref = json.load(open(sys.argv[1])); CASES['jetcat_m3'] = {k: ref['jetcat_m3'][k] for k in ('m_dot', 'N', 'r2', 'r1h', 'T01', 'P01', 'alpha1p')}
    for n, c in CASES.items():
        for lam in ('code', 'source'):
            D = design(c, lam=lam); t = D['tip']; g = geometry(D); mx = mixed_out(c, t, g['b2geo']); W1 = D['inl']['W1m']
            metal = 1/(1-D['Z']*g['tB2']/(2*math.pi*c['r2']*math.cos(t['beta2'])))
            print(f"{n} reading={lam:6s} Q = {mx['Q']:.4f} = distortion {mx['Q']/metal:.4f} x blade metal {metal:.4f}; lambda {t['lam']:.4f}; b2 {1e3*g['b2geo']:.3f} mm; beta2 {math.degrees(t['beta2']):.2f}")
            for tag, s in (('mixedOut', mx), ('massAngMom', held_P0(c, t, g['b2geo']))):
                df = vaneless(c, t, s, g['b2geo']); st = stage(c, t, df['P05'])
                print(f"     {tag:10s} dP0/P02 {100*(1-s['P0']/t['P02']):.3f} %   alpha into diffuser {math.degrees(s['al']):.2f} deg   PR {st['PR']:.4f}   eta_p {st['eta_p']:.4f}   eta_s {st['eta_s']:.4f}   (target eta_p {t['eta_target']:.4f})")
            if lam == 'source':
                w_lam = ((t['lam']-1)*t['Cm2']/W1)**2
                print(f"     Aungier (5-36) distortion loss already inside his impeller analysis: omega_lambda = {w_lam:.5f} of the inlet velocity pressure")
