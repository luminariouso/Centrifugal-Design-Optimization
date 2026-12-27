#!/usr/bin/env python3
"""External check of the throat METHOD on a published transonic inducer: Osborne, Runstadler and
Stacy (1974), NASA CR-134782. The report defines the throat ("A_min", Fig 18, printed p.46) as the
minimum distance between adjacent blades, the definition used by throatGeometry.m.

Published numbers used (printed page):  r1t = 43.716 mm, Z = 19 (p.47); hub/tip 0.5, 75 000 rpm,
M_rel tip 1.2, Cx1 = 195.7 m/s (p.22); constant cover radius and 7 deg hub ramp in the inducer
(p.61); radial blade elements in the inducer (p.62). Read off the printed curves by eye, so
approximate (about +-0.5 deg and +-0.1 mm): blade angle Fig 23 (p.64), normal thickness Fig 22
(p.63), meridional lengths Figs 24 and 26 (p.66, 68). Duty: 0.907 kg/s at 288.2 K, 101.4 kPa.

This is a check against a DESIGN report. It contains no measured choke flow, so it is not
experimental validation: it shows whether the method calls a competent published design choked.
"""
import math
import numpy as np
from independent_chain import throat_3d, flux_max, G, R, CP

c = dict(T01=288.2, P01=1.014e5, m_dot=0.907); N = 75000.; Z = 19
r1t = 43.716e-3; r1h = .5*r1t; om = 2*math.pi*N/60
z_ = np.array([0, 2.5, 5, 7.5, 10, 12.5, 15, 20, 25, 30, 40])/100
b_c = -np.array([56.5, 55.7, 54, 51, 47, 41.5, 39.7, 36, 32, 27.5, 20]); b_h = -np.array([37, 36, 34, 30.5, 26, 23.7, 22.6, 20.5, 17.7, 15.3, 11.2])
t_h = np.array([.5, 1.2, 1.75, 2.15, 2.45, 2.7, 2.95, 3.3, 3.6, 3.75, 3.95])*1e-3; t_c = np.array([.25, .40, .55, .6, .6, .6, .6, .6, .6, .6, .6])*1e-3
Lh, Lc = .105, .0865

def build(db=0., dt=0., NM=1201, zmax=.030):
    z = np.linspace(0, zmax, NM); a = math.radians(7)
    rh = r1h+z*math.tan(a); mh = z/math.cos(a); rc = np.full(NM, r1t); f = lambda m, L, y: np.interp(m/L, z_, y)
    bh, bc = np.radians(f(mh, Lh, b_h)+db), np.radians(f(z, Lc, b_c)+db)
    wrap = lambda m, r, b: np.r_[0, np.cumsum(.5*(np.tan(b)/r)[1:]*np.diff(m)+.5*(np.tan(b)/r)[:-1]*np.diff(m))]
    thc = wrap(z, rc, bc); thh = thc                                  # radial elements (p.62)
    P = lambda r, th: np.c_[r*np.cos(th), r*np.sin(th), z]
    return dict(zeta=z/zmax, Xh=P(rh, thh), Xs=P(rc, thc), thick=np.maximum(f(mh, Lh, t_h)+dt, 1e-5), thick_s=np.maximum(f(z, Lc, t_c)+dt, 1e-5)), math.degrees(wrap(mh, rh, bh)[NM//2]), math.degrees(thc[NM//2])

def report(tag, **kw):
    g, wh, wc = build(**kw); th = throat_3d(g, Z, NL=21, zmax=1.0); q = flux_max(c, om*th['rrms']); m = th['A']*q/c['m_dot']-1
    print(f"{tag:38s} A_th {1e6*th['A']:.0f} mm2   A* {1e6*c['m_dot']/q:.0f} mm2   margin {100*m:+.1f} %   throat r_rms {1e3*th['rrms']:.1f} mm   widths hub/cover {1e3*th['width'][0]:.2f}/{1e3*th['width'][-1]:.2f} mm"); return th, wh, wc

# 1. does the published inlet close on its own mass flow?
Cx = 195.7; T1 = c['T01']-Cx**2/(2*CP); rho = c['P01']/(R*c['T01'])*(T1/c['T01'])**(1/(G-1)); A1 = math.pi*(r1t**2-r1h**2)
Mt = math.hypot(Cx, om*r1t)/math.sqrt(G*R*T1); rm = r1t*math.sqrt(.625); Mm = math.hypot(Cx, om*rm)/math.sqrt(G*R*T1)
print(f"inlet: rho Cx A1 = {rho*Cx*A1:.4f} kg/s against 0.907; tip M_rel {Mt:.3f} (published 1.2); tip flow angle {-math.degrees(math.atan(om*r1t/Cx)):.1f} deg (published -60.3); rms M_rel {Mm:.3f}")
th, wh, wc = report('published geometry')
print(f"  radial-element check, mid-inducer wrap from the hub curve {wh:.1f} deg, from the cover curve {wc:.1f} deg")
report('blade angle +1 deg (opens)', db=+1.); report('blade angle -1 deg (closes)', db=-1.)
report('thickness +0.1 mm', dt=1e-4); report('thickness -0.1 mm', dt=-1e-4)

t_h[:] = np.interp(z_, [0, .1], [.02, .04])*79.76e-3; t_c[:] = t_h
report("same, with the MATLAB's thickness rule")
print("  (0.02 r2 at the leading edge rising to 0.04 r2 at 10 % of the length, hub to casing, r2 = 79.76 mm)")
