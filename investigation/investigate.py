#!/usr/bin/env python3
"""Every number of docs/14, from the designs written by dumpDesigns.m and feasibilityMap.m. Prints one section per question.

    python3 investigate.py designs1.json check.json > results/s2a_numbers.txt

Read only: no package file is used or changed, no constant is fitted. Relations and their sources: impeller1d.py."""
import math
import sys
import numpy as np
from scipy import optimize as so
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import impeller1d as I

deg, g = I.DEG, 1.4
EXT = {'A': 272.59, 'B': 45.13, 'C': 45.20}
R = lambda x, n=3: np.array2string(np.round(np.asarray(x, float), n), separator=' ', max_line_width=200)


def areaRatio(M): return (1/M)*((2 + (g - 1)*M*M)/(g + 1))**((g + 1)/(2*(g - 1)))
def nu(M): return np.degrees(math.sqrt((g + 1)/(g - 1))*np.arctan(np.sqrt((g - 1)/(g + 1)*(M*M - 1))) - np.arctan(np.sqrt(M*M - 1)))


def largestTurn(M):
    """[P] largest flow deflection with an attached oblique shock, CR (6.20), p. 201."""
    t = lambda e: np.arctan(2/np.tan(e)*(M*M*np.sin(e)**2 - 1)/(M*M*(g + np.cos(2*e)) + 2))
    return -so.minimize_scalar(lambda e: -t(e), bounds=(np.arcsin(1/M), np.pi/2), method='bounded').fun/deg


def span(p, u, w):
    """[D] per spanwise layer: throat width over stream width, the smallest ratio that passes the flow without loss, and the
    smallest that lets a normal shock at the inlet Mach number be swallowed. Radius and stream height change neglected."""
    f = np.linspace(0, 1, len(w)); r = p.rh + f*(p.rs - p.rh); F = u.flow(r)
    con = w/(2*np.pi*r/p.Z*np.cos(F['alpha'])); crit = 1/areaRatio(F['M'])
    K = np.where(F['M'] > 1, crit/u.shock(F['M'])[1], np.nan)
    return dict(f=f, r=r, M=F['M'], con=con, crit=crit, K=K)


def work():
    T0, P0, m, N, r2, PR, es, cp, Rg = 288.15, 101325., 0.90, 80e3, 0.0635, 3.6, 0.831, 1005., 287.
    k = 3.5; U2 = 2*math.pi*N/60*r2; phi = m/(P0/(Rg*T0)*math.pi*r2**2*U2); x = PR**(1/k)
    q = cp*T0*(x - 1)/es/U2**2; a = 0.68 - (phi/0.37)**3 + 0.002/phi
    print(f'U2 {U2:.2f} m/s, flow coefficient {phi:.4f}, U2/a01 {U2/math.sqrt(g*Rg*T0):.4f}')
    print(f'required    I = cp T01 (PR^(1/3.5) - 1)/(eta_s U2^2) = {q:.4f}: {q*U2**2:.0f} J/kg, {m*q*U2**2/1e3:.1f} kW')
    print(f'correlation I = 0.68 - (phi/0.37)^3 + 0.002/phi     = {a:.4f}: {a*U2**2:.0f} J/kg, {m*a*U2**2/1e3:.1f} kW;  ratio {q/a:.4f}')
    print(f'sensitivity of the required value: eta_s -1, U2 -2, T01 +1, PR {x/k/(x - 1):+.3f} (percent per percent)')
    print(f'one change alone closes the gap: eta_s {es*q/a:.3f}, or {N*math.sqrt(q/a):.0f} rpm, or d2 {2e3*r2*math.sqrt(q/a):.1f} mm, or PR {(1 + es*a*U2**2/(cp*T0))**k:.2f}')
    for t, e in (('efficiency of the package at this point', .789), ('GT60 map', .76)): print(f'required with eta_s {e} ({t}): {cp*T0*(x - 1)/e/U2**2:.4f}, ratio {cp*T0*(x - 1)/e/U2**2/a:.3f}')


def incidence(n, d):
    p = I.Impeller(d); u = p.upstream(); c = n.split('_')[1][0]
    chk = max(abs(float(p.beta_le(s['r'])) - s['beta_real']) for s in d['leadingEdge']['station'])
    print(f'\n{n}: Z {p.Z}, {p.N:.1f} rpm; radii [mm] hub {1e3*p.rh:.3f}, RMS {1e3*p.rrms:.3f}, equal net area {1e3*p.rm:.3f}, shroud {1e3*p.rs:.3f}; metal at the leading edge {100*(1 - p.m/(p.rho1*p.Cm1)/(math.pi*(p.rs**2 - p.rh**2))):.1f} %; '
          f'Cm1 between the blades {p.Cm1:.2f}, ahead {u.Cm1:.2f} m/s; angle against leadingEdgeIncidence.m {chk:.0e} rad')
    for k, r in (('hub', p.rh), ('RMS', p.rrms), ('area', p.rm), ('shroud', p.rs)):
        b = float(p.beta_le(r)); a, v = float(p.flow(r)['alpha']), float(u.flow(r)['alpha'])
        print(f"  {k:6s} blade {b/deg:8.3f}  flow {a/deg:8.3f} / {v/deg:8.3f}  incidence {(b-a)/deg:+7.3f} / {(b-v)/deg:+7.3f}  Mach {float(p.flow(r)['M']):.4f} / {float(u.flow(r)['M']):.4f}"
              f"  Aungier {float(p.aungier(r, b)):8.2f} / {float(u.aungier(r, b)):8.2f}  metal term {float(p.aungier(r, b, metal=True) - p.aungier(r, b)):8.1f} / {float(u.aungier(r, b, metal=True) - u.aungier(r, b)):8.1f}"
              f"  Stanitz {float(p.stanitz(r, b, 'none')):7.2f} / {float(u.stanitz(r, b, 'tangential')):7.2f}  optimum {(b - float(u.optimum(r, b, 'tangential')))/deg:+6.2f}")
    T = p.aungier_total()[0]; e = f' (external {EXT[c]}, difference {T - EXT[c]:+.3f})' if n in ('M1_A', 'M1_B', 'M1_C') else ''
    print(f"  J/kg, 1:10:1: Aungier as Kovar (14)-(17), between {T:.3f}{e}; with the equal-area radius {p.aungier_total('area')[0]:.3f}; with the requested angle {p.aungier_total('rms', 'requested')[0]:.3f}; ahead {u.aungier_total()[0]:.2f}; (5-27) with metal, ahead {u.aungier_total(metal=True)[0]:.1f}")
    bm = float(p.beta_le(p.rrms)); print(f"  J/kg, RMS radius: Stanitz compressible {float(p.stanitz(p.rrms, bm, 'none')):.2f}, incompressible after Galvas {float(u.stanitz(u.rrms, bm, 'tangential')):.2f}, as printed in Kovar (12) with t {float(u.stanitz(u.rrms, bm, 'normal')):.2f}; Conrad 0.5/0.6/0.7 of the second {R([s*float(u.stanitz(u.rrms, bm, 'tangential')) for s in (.5, .6, .7)], 2)}")


def passage(n, d):
    import copy
    p = I.Impeller(d); u = p.upstream(); q = I.Passage(p); cap = q.capacity(); c = cap[:, 0]/p.m; A = q.areas()[2]; th = d['throat']; j = int(c.argmin())
    print(f"\n{n}: throat margin {100*th['margin_geo']:+.2f} %, contracted capacity {th['CrRatio']:.4f}, contraction x {th['x_contraction']:.3f}")
    print(f"  sections along the blade: area {1e6*A[0]:.0f} at the leading edge, {1e6*A[10]:.0f} at 0.10, largest {1e6*A.max():.0f}, smallest {1e6*A.min():.0f} mm2 at {p.zeta[A.argmin()]:.2f}; capacity over duty {c[0]:.3f} at the leading edge, smallest {c[j]:.3f} at {p.zeta[j]:.2f}")
    for t, f in (('thickness kept at the leading-edge value', 'thin'), ('no metal', 'none')):
        v = copy.copy(p); v.tH, v.tS = (np.full_like(p.tH, p.tH[0]), np.full_like(p.tS, p.tS[0])) if f == 'thin' else (0*p.tH, 0*p.tS)
        x = I.Passage(v).capacity()[:, 0]/p.m; print(f'  what if, {t}: smallest capacity over duty {x.min():.3f} at {p.zeta[x.argmin()]:.2f}')
    sr = np.ravel(d['geom']['shr_r']); k = int(sr.argmin()); print(f"  shroud radius {1e3*sr[0]:.3f} at the leading edge, smallest {1e3*sr[k]:.3f} mm at {p.zeta[k]:.2f} of the length: {1e3*(sr[0] - sr[k]):.3f} mm lower")
    m = .98*cap[:, 0].min(); s = q.solve(m, cap); print(f'  local values at {m:.4f} kg/s ({m/p.m:.3f} of duty):')
    for nm, i in (('hub', 0), ('RMS', int(np.argmin(abs(q.f - float(p.span(p.rrms)))))), ('shroud', -1)):
        print(f"    {nm:6s} largest Mach {np.nanmax(s['M'][i]):.3f} at {p.zeta[np.nanargmax(s['M'][i])]:.2f}; loading dW/W at 0.05, 0.2, 0.5, 0.7: {R((s['dW'][i]/s['W'][i])[[5, 20, 50, 70]], 2)}")


def transonic(n, d):
    p = I.Impeller(d); u = p.upstream(); s = span(p, u, np.ravel(d['throat']['width'])); M = u.flow(p.rs)['M']; r = np.linspace(p.rh, p.rs, 4001)
    rs = float(np.interp(1, u.flow(r)['M'], r)); ds = lambda x: u.shock(u.flow(x)['M'])[2]; pt = lambda x: u.shock(u.flow(x)['M'])[1]
    print(f"\n{n}: shroud Mach number between {float(p.flow(p.rs)['M']):.4f}, ahead {float(M):.4f}; share of the flow above Mach 1 (ahead) {(p.rs**2 - rs**2)/(p.rs**2 - p.rh**2):.3f}")
    print(f"  normal shock at the inlet Mach number: p0 ratio at the shroud {float(pt(np.array(p.rs))):.4f}, mass average {u.massAverage(pt):.5f}; ds/R mass average {u.massAverage(ds):.5f}, hub:mean:shroud 1:10:1 {p.weigh(*[float(ds(np.array(x))) for x in (p.rh, p.rm, p.rs)]):.5f}")
    print(f"  width ratio at f 0, .25, .5, .75, 1: {R(s['con'][::5])}; passes the flow {R(s['crit'][::5])}; swallows the shock {R(s['K'][::5])}")
    arc = np.concatenate([[0], np.cumsum(np.linalg.norm(np.diff(p.XS, axis=0), axis=1))]); half = np.degrees(np.arctan(np.gradient(p.tS, arc)/2))
    foot = 2*np.pi*p.rs/p.Z*np.sin(-float(u.flow(p.rs)['alpha'])); k = int(np.argmin(abs(arc - foot))); b = -np.array([float(x) for x in I.Passage(p, 3).beta[-1]])/deg
    i = (float(p.beta_le(p.rs)) - float(u.flow(p.rs)['alpha']))/deg; turn = i + b[0] - b[k] - half[k]
    M2 = so.brentq(lambda x: nu(x) - nu(M) - turn, 1.0001, 3); print(f"  suction side at the foot of a normal shock from the next blade ({1e3*foot:.1f} mm, {p.zeta[k]:.2f} of the length): turned {turn:.2f} deg from the flow ahead, Mach {M2:.3f}, p0 ratio there {float(u.shock(np.array(M2))[1]):.4f}")
    print(f'  half wedge of the blade behind the leading edge {half[1]:.2f} deg; largest turn with an attached shock {largestTurn(float(M)):.2f} deg')


def budget(n, d):
    p = I.Impeller(d); s = p.k*math.log(d['stage']['tau']); lt = d['lossTrace']
    print(f"\n{n}: package rows, points of eta_p: " + ', '.join(f'{a} {b:.2f}' for a, b in zip(lt['name'], np.ravel(lt['points']))) + f"; stage eta_p {d['stage']['eta_p_stage']:.4f}")
    r = I.lossBudget(p); print('  explicit set, points: ' + ', '.join(f'{a} {100*b/s:.2f}' for a, b in r['ds'].items()) + f"; total {100*r['total']/s:.2f} (velocities between the blades, generated contraction ratio)")
    for h in (False, True):
        t = 'ahead' if h else 'between'
        print(f'  {t}: incidence row alone ' + ', '.join(f"{i} {100*I.lossBudget(p, i, h)['ds']['incidence']/s:.3f}" for i in ('aungier2000', 'kovar14', 'stanitz')) + '; total with it ' + ', '.join(f"{i} {100*I.lossBudget(p, i, h)['total']/s:.2f}" for i in ('aungier2000', 'kovar14', 'stanitz')))
    T = I.Throat(p)
    for a in ('geometric', 'sizing', 'generated'):
        c, q = T.capacity(a), I.lossBudget(p, area=a)
        print(f"  {a:9s} throat: capacity over need {c['ratio']:.5f}, " + ('chokes' if q['choked'] else f"Wth {c['Wth']:.2f} m/s, W1s/Wth {c['stall']:.4f}, entrance diffusion {100*q['ds']['entrance diffusion']/s:.3f}, choking loss {100*q['dsChoking']/s:.3f} points at X {q['X']:.3f}"))
    print(f"  Deq {r['Deq']:.3f}; leakage work {r['IL']:.5f} against I_par {d['coeff']['I_par']:.5f}")

if __name__ == '__main__':
    D = I.load(*sys.argv[1:])
    print('==== 1 the two work coefficients of calibrationStudy.m'); work()
    print('\n==== 2 incidence. Columns "between / ahead": velocities for the annulus less metal (package) and for the open annulus')
    for n, d in D.items(): incidence(n, d)
    print('\n==== 3 passage');  [passage(n, d) for n, d in D.items()]
    print('\n==== 4 transonic inlet');  [transonic(n, d) for n, d in D.items()]
    print('\n==== 5 loss accounting');  [budget(n, d) for n, d in D.items()]
