#!/usr/bin/env python3
"""Independent check of stageAnalysis.m, exitGeometry.m, exitAnalysis.m and of the sizing in exitSystem.m.

    octave-cli --eval "addpath('verification'); dumpStageAnalysis('stage.csv');"
    python3 verification/stage_analysis_check.py stage.csv

Written from the printed equations, not translated from the MATLAB files. Input: the in.* lines of stage.csv. Differences in method:
  vaneless parts  march of angular momentum and ln(p0), velocities from continuity (MATLAB: M^2 and tan(alpha), RK4)
  annulus         one continuity equation (MATLAB: flowState.m through impellerTipTransition.m)
  vanes           discharge density from the mass flow, one equation for the pressure (MATLAB: fixed point for the density, mass balance)
  throat          point where the distance to the vane ahead is stationary (MATLAB: minimum search)
  bend            adaptive integration (MATLAB: explicit Euler, 400 steps; this step error sets the last digits of the chain)
Shared: the reading of the equations and the approximations of docs/22 and 23. Agreement shows a correct implementation, not a correct
model. Angles from the tangent for the radial parts, as in Aungier (2000), unless a name says otherwise. Equation numbers: Aungier."""
import csv
import math
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

DEG = 180/math.pi


class NoState(Exception):
    pass


class Gas:
    def __init__(s, gam=1.4, R=287.0, cp=1005.0):
        s.gam, s.R, s.cp, s.k = gam, R, cp, gam/(gam - 1)

    def T(s, T0, C): return T0 - C*C/(2*s.cp)

    def p(s, T0, p0, C): return p0*(s.T(T0, C)/T0)**s.k

    def rho(s, T0, p0, C): return s.p(T0, p0, C)/(s.R*s.T(T0, C))

    def M(s, T0, C): return C/math.sqrt(s.gam*s.R*s.T(T0, C))

    def mu(s, T): return 1.716e-5*(383.55/(T + 110.4))*(T/273.15)**1.5

    def cm(s, m, T0, p0, A, cu):
        """Subsonic meridional velocity from continuity on the area A."""
        g = s.gam - 1; e = s.cp*T0 - cu*cu/2
        if e <= 0: raise NoState('swirl')
        top = math.sqrt(g*e/(1 + g/2)); f = lambda c: s.rho(T0, p0, math.hypot(c, cu))*c*A - m
        if f(top) < 0: raise NoState('meridional choke')
        return brentq(f, 1e-9, top, xtol=1e-13, rtol=1e-15)

    def along(s, m, T0, p0, A):
        """Subsonic velocity of a stream with the cross-section A normal to it."""
        return s.cm(m, T0, p0, A, 0.)


def state(gas, m, T0, p0, A, cu):
    c = gas.cm(m, T0, p0, A, cu); C = math.hypot(c, cu)
    return dict(Cm=c, Cu=cu, C=C, T=gas.T(T0, C), p=gas.p(T0, p0, C), rho=gas.rho(T0, p0, C), M=gas.M(T0, C), a=math.atan2(c, cu), T0=T0, p0=p0)


# ---------------------------------------------------------------- vaneless parts
def vaneless(gas, m, T0, p0, rcu, r2, b2, rb, bb, re, be, aC, k, cf=None):
    """d(r Cu)/dm = -r cf C Cu/(b Cm), (5-45); d ln p0/dm = -cf C^3/(b Cm R T). Walls as in thesis (6.36) to (6.44). Returns p0, r Cu at re."""
    c = math.cos(aC)/math.sin(aC)/(2*(r2 - rb)); zh = lambda r: c*(r - rb)**2 if r < rb else 0.           # hub, shifted so that it ends at 0
    sl = (bb - be)/(re - rb); f = ((zh(r2) - b2) + bb + sl*(rb - r2))/(rb - r2)**2
    zs = lambda r: -bb + sl*(r - rb) + (f*(r - rb)**2 if r < rb else 0.)
    b = lambda r: zh(r) - zs(r)

    def slope(r):
        d = (2*c*(r - rb) if r < rb else 0.); e = sl + (2*f*(r - rb) if r < rb else 0.); return (d + e)/2         # d z_mean/dr

    def rhs(r, y):
        w = b(r); cu = y[0]/r; q = p0*math.exp(y[1]); cm = gas.cm(m, T0, q, 2*math.pi*r*w, cu); C = math.hypot(cm, cu); T = gas.T(T0, C)
        x = k*(1.8e5/(gas.rho(T0, q, C)*C*w/gas.mu(T)))**0.2 if cf is None else cf; dm = math.hypot(1, slope(r))
        return [-y[0]*x*C/(w*cm)*dm, -x*C**3/(w*cm*gas.R*T)*dm]
    y = [rcu, 0.]
    for a, z in ((r2, rb), (rb, re)):
        y = solve_ivp(rhs, (a, z), y, method='DOP853', rtol=1e-12, atol=1e-13).y[:, -1]
    return p0*math.exp(y[1]), y[0]


def bend(gas, m, T0, p0, rcu, rin, bin_, bout, Rch, k, kappa=1.):
    """90 degree bend, (5-44) to (5-46) with the curvature loss (5-56). Circular mean line."""
    Rm = Rch + (bin_ + bout)/4; r = lambda f: rin + Rm*math.sin(f); b = lambda f: bin_ + (bout - bin_)*f/(math.pi/2)

    def rhs(f, y):
        cu = y[0]/r(f); q = p0*math.exp(y[1]); cm = gas.cm(m, T0, q, 2*math.pi*r(f)*b(f), cu); C = math.hypot(cm, cu); T = gas.T(T0, C); rh = gas.rho(T0, q, C)
        x = k*(1.8e5/(rh*C*b(f)/gas.mu(T)))**0.2
        return [-y[0]*x*C/(b(f)*cm)*Rm, -(x*C**3/(b(f)*cm) + kappa/Rm*(q - gas.p(T0, q, C))*cm/(13*rh*C))/(gas.R*T)*Rm]
    y = solve_ivp(rhs, (0, math.pi/2), [rcu, 0.], method='DOP853', rtol=1e-12, atol=1e-13).y[:, -1]
    return p0*math.exp(y[1]), y[0], rin + Rm


# ---------------------------------------------------------------- radial vanes
class Vane:
    """Camber line (9-22) with (9-26) to (9-29), length (9-1), thickness with the nose taper of vanedDiffuser.m, constructed throat."""
    def __init__(s, r3, r4, b3, b4, Z, beta3, beta4, tLE, tMax, K3=1., K4=1., rough=math.pi*1.6e-6):
        s.__dict__.update({k: v for k, v in locals().items() if k != 's'}); R = s.R = r4/r3
        c3, c4 = 1/math.tan(beta3), 1/math.tan(beta4); d = c4 - c3
        D = d*(K3 + K4 - 2)/(3*(R - 1)**3); C = d*(K4 - K3)/(4*(R - 1)**2) - 9*D*(R + 1)/4; B = K3*d/(R - 1) - 4*C - 9*D; A = c3 - B - 2*C - 3*D
        s.cot = lambda e: A + B*e + 2*C*e**2 + 3*D*e**3; s.th = lambda e: A*np.log(e) + B*(e - 1) + C*(e**2 - 1) + D*(e**3 - 1)
        x, w = np.polynomial.legendre.leggauss(40); s.len = lambda e: r3*(e - 1)/2*np.sum(w*np.sqrt(1 + s.cot(1 + (e - 1)*(x + 1)/2)**2)); s.LB = s.len(R)
        s.t = lambda e: tMax - (tMax - tLE)*max(0., 1 - s.len(e)/s.LB/0.2); s.t4 = s.t(R)
        m = brentq(lambda e: s.len(e) - s.LB/2, 1, R); s.betam = math.atan2(1, s.cot(m)); s.throat = s.width()
        s.W3, s.W4 = 2*math.pi*r3*math.sin(beta3)/Z, 2*math.pi*r4*math.sin(beta4)/Z; s.sigma = Z*(r4 - r3)/(2*math.pi*r3*math.sin(s.betam))

    def width(s):
        P = s.r3*np.exp(1j*2*math.pi/s.Z); q = lambda e: s.r3*e*np.exp(1j*s.th(e)); h = 1e-6
        gap = lambda e: abs(q(e) - P) - s.t(e)/2 - s.tLE/2; dg = lambda e: (gap(e + h) - gap(e - h))/(2*h)
        e = np.linspace(1 + 2*h, s.R - 2*h, 200); v = [gap(x) for x in e]; i = int(np.argmin(v))
        if i == len(e) - 1: raise NoState('no throat')
        return v[0] if i == 0 else gap(brentq(dg, e[i-1], e[i+1], xtol=1e-14))


def pipe_cf(Re, ed):
    """(5-1) to (5-6), p. 74-75; (5-2) solved for 1/sqrt(4 cf)."""
    lam = 16/Re
    if Re <= 2000: return lam
    y = brentq(lambda y: 1/y + 2*math.log10(2.51/(Re*y)), 1e-3, 1); c = y*y/4; e = (Re - 2000)*ed
    if e >= 60: c += (0.25/(2*math.log10(ed/3.71))**2 - c)*(1 - 60/e)
    return c if Re >= 4000 else lam + (c - lam)*(Re/2000 - 1)


def vanes(gas, m, T0, p0, rcu, v, throat=None, form='meridional', choking=True, howell=0.002, full_inlet=False, drop=()):
    """(5-62) to (5-88). Options are the alternatives of docs/23: throat width, form of the blockage loss, full annulus for A3, dropped losses."""
    A3 = v.b3*(2*math.pi*v.r3 - (0 if full_inlet else v.Z*v.tLE/math.sin(v.beta3))); A4 = v.b4*(2*math.pi*v.r4 - v.Z*v.t4/math.sin(v.beta4)); h = throat or v.throat
    i = state(gas, m, T0, p0, A3, rcu/v.r3); C3 = i['C']; q3 = p0 - i['p']; Ath = v.Z*h*v.b3; s3, s4 = math.sin(v.beta3), math.sin(v.beta4)
    Ast = Astar(gas, m, T0, p0); Cr = math.sqrt(A3*s3/Ath)                                                                                       # (5-62)
    o = dict(inlet=i, ratio=Cr*Ath/Ast, ok=False, incidence=v.beta3 - i['a'])
    sth = Ath/A3; cth = math.sqrt(1 - sth*sth); K = v.r3/h*(math.cos(i['a'])/cth - 1); u = (i['M']*s3)**2; K0 = u*math.cos(v.beta3)/(1 - u)    # (5-64), (5-65)
    x = cth*(1 + (0.39 - K0)*h/v.r3); aS = math.acos(x) if x < 1 else 0.; o.update(stall=K + K0, alphaS=aS)                                     # (5-66)
    if o['ratio'] <= 1: o['why'] = 'throat choked'; return o
    Cth = gas.along(m, T0, p0, Cr*Ath); X = 11 - 10*o['ratio']; w = dict(choking=0.5*(0.05*X + X**7) if X > 0 and choking else 0.)              # (5-32)
    Cs = i['Cm']/math.sqrt(s3*sth); w['incidenceMinimum'] = 0.8*((Cs - Cth)/C3)**2 + (v.Z*v.tLE/(2*math.pi*v.r3))**2                         # (5-70), (5-71)
    CS = i['Cm']/math.sin(aS) if aS > 0 else math.inf
    w['incidence'] = 0.8*(1 - Cs/C3)**2 if C3 <= CS else 0.8*(((C3/CS)**2 - 1)*(Cth/C3)**2 + (1 - Cs/CS)**2)                                  # (5-72), (5-73)
    th = (v.beta4 - v.beta3)*DEG; ac = (2 - (v.betam - v.beta3)/(v.beta4 - v.beta3))/3 if abs(th) > 1e-9 else 0.5
    d = th*(0.92*ac*ac + howell*(90 - v.beta4*DEG))/(math.sqrt(v.sigma) - howell*th)                                                           # (5-85), (5-86)
    a4 = v.beta4 - d/DEG - math.exp(((1.5 - v.beta3*DEG/60)**2 - 3.3)*v.sigma)*(v.beta3 - i['a'])                                                # (5-87), (5-88)
    w3, w4 = v.W3, v.W4; hy = lambda a, b: 4*a*b/(2*(a + b)); dH = (hy(h, v.b3) + hy(w4 - v.t4, v.b4))/2                                         # (5-7)
    tt = 2*DEG*math.atan(((w4 - v.t4)*v.b4/v.b3 - w3 + v.tLE)/(2*v.LB)); Ct = max(1, tt/11)                                                    # (5-74), (5-78)

    def res(c, full=False):
        cu = c/math.tan(a4); C = math.hypot(c, cu); T = gas.T(T0, C); rh = m/(c*A4); z = dict(w)
        Cb = math.sqrt((max(C3, Cth)**2 + C*C)/2); cf = pipe_cf((i['rho'] + rh)/2*Cb*dH/gas.mu((i['T'] + T)/2), v.rough/dH)
        z['friction'] = 4*cf*(Cb/C3)**2*v.LB/dH/min(5.142*cf*v.LB/dH, 1)**0.25                                                                 # (5-67) to (5-69)
        L = 2*math.pi*(rcu - v.r4*cu)/(v.Z*v.LB)/(C3 - C); CL = max(1, 3*L); CR = (i['Cm']*s4/(c*s3) + 1)/2                                        # (5-75) to (5-80)
        B = ((1 - 1/(CL*Ct))/5 + tt*(1 - tt/(22*Ct))/(125*Ct)*(CR*CR - 1))*v.LB/w4; lam = 1/(1 - B) if B < 1 else math.inf
        z['blockage'] = ((lam - 1)*{'meridional': c, 'total': C, 'none': 0.}[form]/C3)**2
        sep = max(C3/(1 + 2*Ct), C); z['wakeMixing'] = ((math.sqrt(max(sep**2 - cu*cu, 0.)) - c*A4/(2*math.pi*v.r4*v.b4))/C3)**2                  # (5-81) to (5-83)
        for n in drop: z[n] = 0.
        p = p0 - q3*sum(z.values()); r = p*(T/T0)**gas.k/(rh*gas.R*T) - 1                                                                       # (5-84)
        return (r, dict(p0=p, rcu=v.r4*cu, Cm=c, Cu=cu, C=C, T=T, p=rh*gas.R*T, M=gas.M(T0, C), L=L, B4=B, cf=cf, w=z)) if full else r
    c = np.linspace(0.02, 1.6, 200)*i['Cm']; f = np.array([res(x) for x in c]); j = np.where((f[:-1] < 0) & (f[1:] >= 0))[0]
    if len(j) == 0: o['why'] = 'no exit state'; return o
    e = res(brentq(res, c[j[-1]], c[j[-1] + 1], xtol=1e-13), True)[1]
    o.update(ok=True, exit=e, twoTheta=tt, deviation=v.beta4 - a4, omega=sum(e['w'].values()), cp=(e['p'] - i['p'])/q3, A3=A3, A4=A4); return o


# ---------------------------------------------------------------- axial rows
def cascade(gas, m, T0, p0, rcu, w, howell=0.002, drop=False):
    """(5-9) to (5-21), angles from the axial direction. w: rMean, hIn, hOut, Z, chord, bladeIn, bladeOut, bladeMid."""
    Ai, Ao = (2*math.pi*w['rMean']*w[h] for h in ('hIn', 'hOut')); i = state(gas, m, T0, p0, Ai, rcu/w['rMean']); D = DEG
    k1, k2, km = w['bladeIn']*D, w['bladeOut']*D, w['bladeMid']*D; th = k1 - k2; gm = (k1 + km + k2)/3; sg = w['Z']*w['chord']/(2*math.pi*w['rMean']); ac = (2 - (km - k2)/th)/3
    a1 = math.atan2(i['Cu'], i['Cm'])*D; a2 = k2 + th*(0.92*ac*ac + howell*k2)/(math.sqrt(sg) - howell*th)
    io = (3.6 + th/3.42)*math.sqrt(sg) + gm - k1; ip = io + 4*ac*ac*(10 + 0.36*th); im = io - 2*ac*(9 - 0.06*th); inc = a1 - k1
    X = (inc - io)/(ip - io) if inc >= io else (inc - io)/(io - im); c1, c2, cs = (math.cos(x/D) for x in (a1, a2, k1 + io)); q = Ao/Ai
    De = q*c2/c1*(1.12 + 0.61*c1*c1/sg*(math.tan(a1/D) - q*math.tan(a2/D))); om = 0.018*sg*(1 + abs(X)**3)/c2*(cs/(q*c2))**2*De**2
    pn = p0 if drop else p0 - om*(p0 - i['p']); C = gas.along(m, T0, pn, Ao*c2)
    return dict(inlet=i, p0=pn, rcu=w['rMean']*C*math.sin(a2/D), C=C, M=gas.M(T0, C), p=gas.p(T0, pn, C), T=gas.T(T0, C), a2=a2/D, X=X, omega=om, Deq=De,
                Re=i['rho']*i['C']*w['chord']/gas.mu(i['T']), deviation=(a2 - k2)/D)


# ---------------------------------------------------------------- chain and sizing
def chain(gas, d, tip, g, v, rows, k=0.010, **kw):
    """Tip to combustor inlet on a fixed geometry. tip: T0, p0, rcu on the annulus."""
    T0, m = tip['T0'], d['m']; an = lambda p0, rcu, r, b: state(gas, m, T0, p0, 2*math.pi*r*b, rcu/r)
    o = dict(S=[an(tip['p0'], tip['rcu'], d['r2'], d['b2'])], p0=[tip['p0']])
    p0, rcu = vaneless(gas, m, T0, tip['p0'], tip['rcu'], d['r2'], d['b2'], g['rBlend'], g['b3'], g['r3'], g['b3'], d['alphaC2h'], k); o['S'].append(an(p0, rcu, g['r3'], g['b3'])); o['p0'].append(p0)
    x = vanes(gas, m, T0, p0, rcu, v, **kw); o['v'] = x
    if not x['ok']: o['why'] = x['why']; return o
    p0, rcu = x['exit']['p0'], x['exit']['rcu']; o['S'].append(an(p0, rcu, v.r4, v.b4)); o['p0'].append(p0)
    p0, rcu, rm = bend(gas, m, T0, p0, rcu, g['rIn'], v.b4, g['bOut'], g['Rch'], k); o['S'].append(an(p0, rcu, rm, g['bOut'])); o['p0'].append(p0); o['rows'] = []
    for w in rows:
        c = cascade(gas, m, T0, p0, rcu, w); o['rows'].append(c); p0, rcu = c['p0'], c['rcu']; o['p0'].append(p0)
    o.update(PR=p0/d['P01'], M6=c['M'], swirl=c['a2'], why=''); return o


def howell_row(gas, m, T0, p0, a1, a2, r, h1, h2, DF=0.45, aspect=1., smin=0.5, smax=4., CDp=0.018):
    """Sizing and loss of one deswirl row as in deswirlCascade.m: Lieblein (GTT 5.7), Howell (GTT 5.33 to 5.38), Carter (GTT 5.29). Angles from axial."""
    A1, A2 = 2*math.pi*r*h1*math.cos(a1), 2*math.pi*r*h2*math.cos(a2); C1 = gas.along(m, T0, p0, A1); pn = p0
    for _ in range(200):
        C2 = gas.along(m, T0, pn, A2); dC = C1*math.sin(a1) - C2*math.sin(a2); e = DF - 1 + C2/C1; sc = 2*C1*e/dC if e > 0 else 1/smax; sc = min(max(sc, 1/smax), 1/smin)
        am = math.atan((math.tan(a1) + math.tan(a2))/2); c = (h1 + h2)/2/aspect; lift = 2*sc*math.cos(am)*(math.tan(a1) - math.tan(a2))
        CD = brentq(lambda x: CDp + 0.020*sc/aspect + 0.018*(lift - x*math.tan(am))**2 - x, 0, 0.3); old = pn                              # s/h = (s/c)/aspect
        pn = p0 - CD/sc*math.cos(a1)**2/math.cos(am)**3*(p0 - gas.p(T0, p0, C1))
        if abs(pn - old) < 1e-9*p0: break
    f = 0.23 + 0.1*a2*DEG/50; th = (a1 - a2)/(1 - f*math.sqrt(sc)); DFr = 1 - C2/C1 + dC/(2*C1)*sc
    return dict(p0=pn, C=C2, M=gas.M(T0, C2), Z=max(3, math.floor(2*math.pi*r/(sc*c) + 0.5)), chord=c, rMean=r, hIn=h1, hOut=h2, bladeIn=a1, bladeOut=a1 - th, bladeMid=a1 - th/2, ok=e > 0, DF=DFr, DH=C2/C1)


def deswirl(gas, m, T0, p0, a5, r, h, a6=15/DEG, h6=None):
    """One row if the diffusion factor 0.45 is reached, else two with equal de Haller numbers, as deswirlCascade.m."""
    h6 = h6 or h; A = howell_row(gas, m, T0, p0, a5, a6, r, h, h6)
    if A['ok'] and A['DF'] <= 0.45 + 1e-6: return [A]
    am = math.acos(math.sqrt(math.cos(a5)*math.cos(a6))); A = howell_row(gas, m, T0, p0, a5, am, r, h, (h + h6)/2); return [A, howell_row(gas, m, T0, A['p0'], am, a6, r, (h + h6)/2, h6)]


def vane_inlet(gas, d, s, r3_r2=None, k=0.010):
    """Gap of the sizing: r3 from (6-25) unless given, b3 = b2 (6-14), blend radius in the middle. State on the full annulus at r3."""
    M2 = math.hypot(s['Cm2'], s['Cu2'])/math.sqrt(gas.gam*gas.R*s['T2']); r3 = d['r2']*(r3_r2 or 1 + 18/360 + M2*M2/15); b = d['b2']
    p0, rcu = vaneless(gas, d['m'], s['T02'], s['P02'], d['r2']*s['Cu2'], d['r2'], b, (d['r2'] + r3)/2, b, r3, b, d['alphaC2h'], k); return r3, p0, rcu, state(gas, d['m'], s['T02'], p0, 2*math.pi*r3*b, rcu/r3)


def Astar(gas, m, T0, p0): g = gas.gam; return m/(p0/(gas.R*T0)*(2/(g + 1))**(1/(g - 1))*math.sqrt(2*g*gas.R*T0/(g + 1)))                          # (5-62)


def discharge(gas, d, T0, p0, rcu, i, r3, b3, Z):
    """Scan of 2 theta_c and AR of vanedDiffuser.m for one inlet angle b3: the candidate with L <= 1/3 and the highest p04 of the chapter 9 correlation."""
    m, b = d['m'], d['b2']; s3 = math.sin(b3); W3 = 2*math.pi*r3*s3/Z; q3 = p0 - i['p']; top = None
    for tt in np.arange(10.5, 6.9, -0.5):
        for AR in np.arange(2.4, 1.35, -0.1):
            G = 2*Z*math.tan(tt/2/DEG)/(math.pi*s3*s3*(AR - 1)); R = (G + 1 + math.sqrt((G + 1)**2 + 4*G*AR))/(2*G); s4 = AR*s3/R
            if s4 >= 0.999 or R <= 1 or R*r3 > (1.55 + d['phi'])*d['r2']: continue
            b4 = math.asin(s4); r4 = R*r3; C4 = gas.along(m, T0, p0, 2*math.pi*r4*b*s4); LB = 2*r3*(R - 1)/(s3 + s4); L = 2*math.pi*(rcu - r4*C4*math.cos(b4))/(Z*LB*(i['C'] - C4))        # (9-21), (6-27)
            if L > 1/3: continue
            LB = camber_length(r3, b3, b4, R); W4 = 2*math.pi*r4*s4/Z; t2 = 2*DEG*math.atan((W4 - W3)/(2*LB)); L = 2*math.pi*(rcu - r4*C4*math.cos(b4))/(Z*LB*(i['C'] - C4))
            D = (math.sqrt(q3/(p0 - gas.p(T0, p0, C4))) + 1)**2/4; CL, Ct = max(1, 3*L), max(1, t2/11)                                                 # (9-7), (9-10), (9-15), (9-16)
            B4 = (0.005 + (1 - 1/(CL*Ct))/5 + t2*(1 - t2/(22*Ct))/(125*Ct)*(D - 1))*LB/W4                                                           # (9-9), (9-13), (9-14)
            p4 = gas.p(T0, p0, gas.along(m, T0, p0, 2*math.pi*r4*b*s4*(1 - B4))); sg = Z*(r4 - r3)/(2*math.pi*r3*math.sin((b3 + b4)/2)); cam = (b4 - b3)*DEG
            dv = brentq(lambda y: (0.23 + 0.1*(90 - b4*DEG + y)/50)*cam/math.sqrt(sg) - y, -5, 60); a4 = b4 - dv/DEG
            C = mixed(gas, m, T0, p4, 2*math.pi*r4*b*math.sin(a4)); p04 = p4*(T0/gas.T(T0, C))**gas.k
            if top is None or p04 > top['p04']: top = dict(p04=p04, r4=r4, beta4=b4, rcu=r4*C*math.cos(a4), AR=AR, tt=tt, L=L)
    return top


def size(gas, d, s, k=0.010):
    """The sizing of exitSystem.m and vanedDiffuser.m, written again: (6-25), b3 = b2, Z = ZI + 1, discharge scan, incidence raised until Cr Ath/A*
    reaches 1.1 with the ESTIMATED throat W3 - tLE, bend (6-30), deswirl rows."""
    m, b, T0 = d['m'], d['b2'], s['T02']; r3, p0, rcu, i = vane_inlet(gas, d, s, None, k); tLE = 0.01*d['r2']; assert i['a'] > 18/DEG
    Z = d['ZI'] + 1 if 10 <= d['ZI'] + 1 <= 20 else d['ZI'] - 1; Ast = Astar(gas, m, T0, p0); best = None
    for inc in np.arange(-0.5, 4.01, 0.25):
        b3 = i['a'] + inc/DEG; W3 = 2*math.pi*r3*math.sin(b3)/Z; x = W3/(W3 - tLE); ratio = min(math.sqrt(x), 1 - (x - 1)**2)*Z*b*(W3 - tLE)/Ast; top = discharge(gas, d, T0, p0, rcu, i, r3, b3, Z)
        if top is None: raise NoState('no geometry')
        if best is None or ratio > best['ratio']: best = dict(top, ratio=ratio, inc=inc, beta3=b3)
        if ratio >= 1.1: break
    p0, rcu, rm = bend(gas, m, T0, best['p04'], best['rcu'], best['r4'], b, b, b, k); a = state(gas, m, T0, p0, 2*math.pi*rm*b, rcu/rm); rows = deswirl(gas, m, T0, p0, math.atan2(a['Cu'], a['Cm']), rm, b)
    return dict(best, r3=r3, Z=Z, D=2*(rm + b/2), PR=rows[-1]['p0']/d['P01'], M6=rows[-1]['M'], rows=rows, alpha3=i['a'])


def camber_length(r3, b3, b4, R):
    """(9-1) for cot(beta) linear in r, K3 = K4 = 1."""
    c, d = 1/math.tan(b3), (1/math.tan(b4) - 1/math.tan(b3))/(R - 1); x, w = np.polynomial.legendre.leggauss(12); e = 1 + (R - 1)*(x + 1)/2
    return r3*(R - 1)/2*float(np.sum(w*np.sqrt(1 + (c + d*(e - 1))**2)))


def mixed(gas, m, T0, p, A):
    """Velocity at given static pressure, total temperature and mass flow."""
    return brentq(lambda C: p/(gas.R*gas.T(T0, C))*C*A - m, 1e-6, math.sqrt(2*gas.cp*T0)*0.9, xtol=1e-12)


# ---------------------------------------------------------------- input and report
def read(f):
    D = {}
    for r in csv.DictReader(open(f)): D.setdefault(r['case'], {})[r['name']] = float(r['value'])
    return D


def load(x):
    """Duty and wheel, exit states, exit geometry of one case."""
    d = {k[3:]: v for k, v in x.items() if k.startswith('in.') and k.count('.') == 1}; gas = Gas(d['gam'], d['R'], d['cp']); d['ZI'] = int(round(d['ZI']))
    S = {w: {n: x['in.%s.%s' % (w, n)] for n in ('Cm2', 'Cu2', 'T2', 'P2', 'T02', 'P02')} for w in ('entropy', 'actual') if x['in.%s.root' % w]}
    g = {k[5:]: v for k, v in x.items() if k.startswith('in.g.')}; rows = [{n: x['in.row%d.%s' % (i + 1, n)] for n in ('rMean', 'hIn', 'hOut', 'Z', 'chord', 'bladeIn', 'bladeOut', 'bladeMid')} for i in range(int(g['rows']))]
    v = Vane(g['r3'], g['r4'], g['b3'], g['b4'], g['Z'], g['beta3'], g['beta4'], g['tLE'], g['tMax'], g['K3'], g['K4'], g['roughness']); return d, gas, S, g, v, rows


def tip(d, s): return dict(T0=s['T02'], p0=s['P02'], rcu=d['r2']*s['Cu2'])


def station5(gas, d, x, s, **kw):
    n = {k: x['in.vaneless.' + k] for k in ('r3_r2', 'b3_b2', 'r5_r2', 'b5_b3', 'k')}; b3 = n['b3_b2']*d['b2']
    a = (gas, d['m'], s['T02'], s['P02'], d['r2']*s['Cu2'], d['r2'], d['b2'], n['r3_r2']*d['r2'], b3, n['r5_r2']*d['r2'], n['b5_b3']*b3, d['alphaC2h']); return vaneless(*a, kw.pop('k', n['k']), **kw)


if __name__ == '__main__':
    F = read(sys.argv[1]); rel = lambda a, b: abs(a/b - 1); worst = dict.fromkeys(('annulus', 'station 5', 'geometry', 'vanes', 'chain', 'sizing'), 0.)
    def note(n, *e): worst[n] = max(worst[n], *e); return max(e)
    print('1. INTERFACE AND STATION 5 (existing vaneless diffuser). con: cp = gamma R/(gamma - 1) downstream in both codes, so only the numerics differ')
    print('   case         reading   Cm annulus  (diff)    PR5 Python   PR5 MATLAB   (diff)     MATLAB, package gas  (effect of cp = 1005)')
    for n, x in F.items():
        d, gas, S, g, v, rows = load(x); G = Gas(gas.gam, gas.R, gas.gam*gas.R/(gas.gam - 1))
        for w, s in S.items():
            a = state(gas, d['m'], s['T02'], s['P02'], 2*math.pi*d['r2']*d['b2'], s['Cu2']); e = note('annulus', rel(a['Cm'], x['out.%s.annulus.Cm' % w]), rel(a['p'], x['out.%s.annulus.p' % w]))
            P = station5(G, d, x, s)[0]/d['P01']; q = x['con.%s.PR5' % w]; f = note('station 5', rel(P, q))
            print('   %-12s %-8s %9.4f  (%.0e)   %.7f    %.7f  (%.0e)   %.6f  (%+.4f %%)' % (n, w, a['Cm'], e, P, q, f, x['out.%s.PR5' % w], 100*(x['out.%s.PR5' % w]/P - 1)))
    print('\n2. SIZING OF THE EXIT SYSTEM (exitSystem.m), written again from its description. Package gas; the difference contains the 0.025 % of section 1')
    print('   case         r3 mm    i3 deg   beta3    Z   r4 mm    diameter mm (diff)     PR6      (diff)    M6     rows')
    for n, x in F.items():
        d, gas, S, g, v, rows = load(x); w = 'entropy' if g['sizedForPrimary'] else 'actual'; z = size(gas, d, S[w]); e, f = rel(z['D'], x['out.g.diameter']), rel(z['PR'], x['out.size.PR']); note('sizing', e, f)
        print('   %-12s %.3f  %+.2f   %.2f  %3d  %.3f   %.3f  (%.0e)   %.5f  (%.0e)  %.4f  %s' % (n, 1e3*z['r3'], z['inc'], z['beta3']*DEG, z['Z'], 1e3*z['r4'], 1e3*z['D'], e, z['PR'], f, z['M6'], '+'.join(str(r['Z']) for r in z['rows'])))
    print('\n3. FIXED GEOMETRY, BOTH READINGS, consistent gas. Largest relative difference of throat, length, angles | of vane quantities | of states and pressures')
    for n, x in F.items():
        d, gas, S, g, v, rows = load(x); G = Gas(gas.gam, gas.R, gas.gam*gas.R/(gas.gam - 1)); e = note('geometry', rel(v.throat, x['out.g.throat']), rel(v.LB, x['out.g.LB']), rel(v.betam, x['out.g.betaMid']), rel(v.sigma, x['out.g.solidity']))
        for w, s in S.items():
            o = chain(G, d, tip(d, s), g, v, rows); y = o['v']; P = 'con.%s.' % w
            f = note('vanes', *([rel(a, x[P + 'v.' + b]) for a, b in ((y['ratio'], 'ratio'), (y['stall'], 'stall'), (y['alphaS'], 'alphaS'), (y['omega'], 'omega'), (y['cp'], 'cp'), (y['exit']['L'], 'L'), (y['exit']['B4'], 'B4'), (y['twoTheta'], 'twoTheta'), (y['deviation'], 'deviation'))]
                               + [abs(y['exit']['w'][k] - x[P + 'v.w.' + k]) for k in y['exit']['w']]))
            h = note('chain', *([rel(o['PR'], x[P + 'PR']), rel(o['M6'], x[P + 'M6']), rel(o['swirl'], x[P + 'swirl6'])] + [rel(o['S'][a][q], x[P + 'S%d.%s' % (b, q)]) for a, b in ((0, 1), (1, 2), (2, 5), (3, 6)) for q in ('p', 'T', 'Cm', 'Cu')] + [rel(c['X'], x[P + 'r%d.X' % (i + 1)]) for i, c in enumerate(o['rows'])]))
            print('   %-12s %-8s geometry %.0e | vanes %.0e | chain %.0e    PR6 %.5f (package gas %.5f)  M6 %.4f' % (n, w, e, f, h, o['PR'], x['out.%s.PR' % w], o['M6']))
    print('\n   largest differences: ' + ', '.join('%s %.1e' % q for q in worst.items()))
    assert worst['annulus'] < 1e-12 and worst['station 5'] < 1e-7 and worst['geometry'] < 1e-7 and worst['vanes'] < 1e-6 and worst['chain'] < 3e-4 and worst['sizing'] < 5e-4
