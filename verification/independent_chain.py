#!/usr/bin/env python3
"""Independent re-derivation of the Sprint 1 mode-1 design chain.

Written from the published equations, NOT ported from the MATLAB. Where the
MATLAB marches or iterates, this solves differently on purpose:
  inlet sizing   continuous integral + simultaneous root find  (MATLAB: 40-step march + relaxation)
  outer loop     simultaneous root find in (sigma, beta2, lambda) (MATLAB: fixed-point loop)
  shroud spline  scipy CubicSpline, clamped ends               (MATLAB: hand-derived 3-knot formula)
  blade surface  analytic-derivative normals on a dense grid   (MATLAB: finite differences, 101 pts)
  throat         three definitions, none of them throatGeometry.m
  choke flux     numerical maximisation of rho*W               (MATLAB: closed form)
  tip mixing     momentum balance solved as a quadratic in Cm  (MATLAB: fminbnd + fzero)
  diffuser       scipy solve_ivp on thesis (6.25)/(6.29)       (MATLAB: fixed-step RK4)

WHAT "INDEPENDENT" MEANS HERE. The equations were re-derived from the printed
sources and solved by other numerical methods, so agreement shows the MATLAB
solves its equations correctly. It does not by itself show they are the RIGHT
equations. Where the MATLAB interprets a source differently from the text, the
default below follows the MATLAB (so the comparison is like for like) and an
option selects the reading of the source:
  lam='source'   A2 = m/(rho2 Cm2), I_B = sigma(1 + lambda Cm2 tan(beta2)/U2)   S (3.53), A (6-20)
  w2='triangle'  W2 from the velocity triangle, slip included                    S fig 3.5
  arc_shroud     shroud stations at equal meridional fraction                    S p.28, 34, app. B; A sec 7.1
  mid_net        mid-passage area net of blade metal                             S (3.61) p.34
  LB             camber length, r2 in the MATLAB, from the geometry in the source S fig 3.5, p.35
  c['i1']        mean incidence [deg]; positive opens the passage                A (6-15), p.117

Angles are from MERIDIONAL, negative = against rotation (thesis convention)
unless a name ends in _t (from TANGENT, Aungier convention). SI units.
Sources: S = Schiff (2013), A = Aungier (2000), CR = Casey & Robinson (2021).
"""
import json, math, sys, warnings
import numpy as np
from scipy import optimize, integrate, interpolate

G, R, CP = 1.4, 287.0, 1005.0           # package gas constants (inputs, kept identical)
K_ = G/(G-1)

def mu_air(T):                          # Sutherland, S (2.11); constants as in gasProperties.m
    return 1.716e-5*(273.15+110.4)/(T+110.4)*(T/273.15)**1.5

# ------------------------------------------------------------------ correlations
def correlations(phi, vaneless=True):
    """Open impeller: A (6-2), (6-8), (6-9); vaneless penalty A (6-2) third line."""
    I = 0.68 - (phi/0.37)**3 + 0.002/phi
    Ipar = 0.002/phi
    mu_vd = 0.59 + 0.7*phi - 7.5*phi**2 - 0.00025/phi
    eta = mu_vd/I
    if vaneless:
        eta = eta - 0.017/(0.04 + 5*phi + eta**3)
    return dict(I=I, Ipar=Ipar, IB=I-Ipar, eta_target=eta, mu_p=eta*I, etaI=0.95-0.0005/phi)

# ------------------------------------------------------------------ inlet
def inlet(c, Z, tB1):
    """S (3.54)-(3.56), A sec 6.5 and (6-21), solved as two simultaneous equations:
    continuity over the blocked annulus, and equal net area either side of r1m."""
    om = 2*math.pi*c['N']/60; r1h = c['r1h']; al = math.radians(c['alpha1p'])
    def state(r1s, r1m):
        Cm = om*r1m/math.tan(al)                        # A (6-21), zero prewhirl
        T1 = c['T01'] - Cm**2/(2*CP); p1 = c['P01']*(T1/c['T01'])**K_; rho = p1/(R*T1)
        f = (r1m-r1h)/(r1s-r1h)
        ah, as_, am = -math.atan(om*r1h/Cm), -math.atan(om*r1s/Cm), -al
        i1 = math.radians(c.get('i1', 0.0))
        i1h = ((am+i1-ah) - f*(as_-ah))/(1-0.75*f)      # S (3.55): i linear, i1s = 0.25 i1h (A p.119)
        return Cm, T1, rho, ah+i1h, as_+0.25*i1h, i1h
    def net(r1s, r1m, upto):
        Cm, T1, rho, bh, bs, _ = state(r1s, r1m)
        beta = lambda r: bh + (r-r1h)/(r1s-r1h)*(bs-bh)
        return integrate.quad(lambda r: 2*math.pi*r - Z*tB1/math.cos(beta(r)), r1h, upto, epsabs=1e-14)[0]
    def F(x):
        r1s, r1m = x; Cm, T1, rho, *_ = state(r1s, r1m)
        need = c['m_dot']/(rho*Cm)
        return [net(r1s, r1m, r1s)/need-1, net(r1s, r1m, r1m)/need-0.5]
    r1s, r1m = optimize.fsolve(F, [0.6*c['r2'], 0.42*c['r2']], xtol=1e-13)
    Cm, T1, rho, bh, bs, i1h = state(r1s, r1m)
    a1 = math.sqrt(G*R*T1)
    return dict(r1s=r1s, r1m=r1m, Cm1=Cm, T1=T1, rho1=rho, beta1h=bh, beta1s=bs, i1h=i1h,
                W1m=math.hypot(Cm, om*r1m), W1s=math.hypot(Cm, om*r1s),
                M1s=math.hypot(Cm, om*r1s)/a1, M1m=math.hypot(Cm, om*r1m)/a1, om=om)

# ------------------------------------------------------------------ size correction, CR (10.23),(10.24),(10.36),(10.37),(8.57)
def size_corr(phi, inl, LB, b2, D2, eps=0.2e-3, Ra=1.6e-6, Dref=0.30, epsref=0.4e-3):
    def cd(Re, rr):
        lam = 4*2.656/math.sqrt(Re); tur = 0.544/(-math.log10(0.2*rr+12.5/Re))**2.15
        P = 1/(1+math.exp(-5*(lam/tur-1))); return P*lam+(1-P)*tur
    Re = inl['W1m']*LB*inl['rho1']/mu_air(inl['T1']); s = Dref/D2
    bref = 0.05+0.002/(math.pi/4*phi+0.0025)
    dRe = -bref*(cd(Re, Ra/LB)-cd(Re*s, Ra/(LB*s)))/0.012
    dcl = -0.3*(eps/b2-epsref/(b2*s))
    return dRe, dcl

# ------------------------------------------------------------------ impeller tip
def tip(c, inl, Z, LB, vaneless=True, lam='code', w2='code'):
    """S (3.20)-(3.31), (3.52), (3.53); lambda log-coefficient 0.022 from A (6-5) p.114."""
    U2 = inl['om']*c['r2']; rho00 = c['P01']/(R*c['T01'])
    phi = c['m_dot']/(rho00*math.pi*c['r2']**2*U2); k = correlations(phi, vaneless)
    Cu2 = k['IB']*U2
    a2 = math.atan(1/(0.26+3*phi)) if vaneless else math.radians(72-0.5*math.log(phi)-585*phi**2)
    Cm2 = Cu2/math.tan(a2); C2 = math.hypot(Cu2, Cm2)
    T02 = c['T01']+k['I']*U2**2/CP; T2 = T02-C2**2/(2*CP)
    A1 = math.pi*(inl['r1s']**2-c['r1h']**2)
    f = (inl['r1m']-c['r1h'])/(inl['r1s']-c['r1h']); b1m = inl['beta1h']+f*(inl['beta1s']-inl['beta1h'])
    def close(dEta):
        eimp = k['etaI']*k['IB']/k['I']+dEta
        P02 = c['P01']*(T02/c['T01'])**(eimp*K_); P2 = P02*(T2/T02)**K_; rho2 = P2/(R*T2)
        A2core = c['m_dot']/(rho2*Cm2)
        def F(x):
            beta2, L = x; A2 = A2core*(L if lam == 'code' else 1.0); b2 = A2/(2*math.pi*c['r2'])
            sig = 1-math.sqrt(math.cos(beta2))/Z**0.7
            Kl = 1+(0.3+(b2/LB)**2)*b2*A2**2*math.cos(beta2)**2/(LB*A1**2*math.cos(b1m)**2)
            return [sig*(1+Cm2*(1.0 if lam == 'code' else L)/U2*math.tan(beta2))-k['IB'],
                    1.02*(Kl+(0.00175/phi)**2+0.0015/phi-0.022*math.log(phi))-L]
        with warnings.catch_warnings():                 # fsolve warns when it stalls at round-off; the residual decides
            warnings.simplefilter('ignore'); beta2, L = optimize.fsolve(F, [math.radians(-35), 1.1], xtol=1e-13)
        assert max(map(abs, F([beta2, L]))) < 1e-10, 'tip equations not solved'
        A2 = A2core*(L if lam == 'code' else 1.0)
        return dict(eta_imp=eimp, P02=P02, P2=P2, rho2=rho2, beta2=beta2, lam=L, A2=A2, b2=A2/(2*math.pi*c['r2']),
                    sigma=1-math.sqrt(math.cos(beta2))/Z**0.7)
    d = optimize.brentq(lambda d: sum(size_corr(phi, inl, LB, close(d)['b2'], 2*c['r2']))-d, -0.3, 0.1, xtol=1e-14)
    o = close(d); W2 = Cm2/math.cos(o['beta2']) if w2 == 'code' else math.hypot(Cm2, U2-Cu2)
    dW = 4*math.pi*c['r2']*U2*k['IB']/(Z*LB)            # S (3.33) = A (4-42)
    o.update(k); o.update(phi=phi, U2=U2, Cu2=Cu2, Cm2=Cm2, C2=C2, T02=T02, T2=T2, alpha2=a2, dEta=d, W2=W2,
                          BL=2*dW/(inl['W1m']+W2), DH=W2/inl['W1m'], A1=A1)
    return o

def design(c, LB=None, tB1=None, vaneless=True, Z=None, **tk):
    tB1 = 0.02*c['r2'] if tB1 is None else tB1; LB = c['r2'] if LB is None else LB
    inl0 = inlet(c, 15, tB1); t0 = tip(c, inl0, 15, LB, vaneless, **tk)
    if Z is None:
        Zf = 15.0
        for _ in range(60):                             # free Z at BL = 0.9, A (6-22)
            t0 = tip(c, inl0, Zf, LB, vaneless, **tk); Zn = Zf*t0['BL']/0.9
            if abs(Zn-Zf) < 1e-10: break
            Zf = Zn
        Z = math.ceil(Zf*(1-1e-6))
    else: Zf = float('nan')
    inl = inlet(c, Z, tB1); t = tip(c, inl, Z, LB, vaneless, **tk)
    return dict(c=c, inl=inl, tip=t, Z=Z, Zfree=Zf, tB1=tB1, LB=LB)

# ------------------------------------------------------------------ geometry
def geometry(D, tB2=None, ramp=0.10, NM=2001, arc_shroud=False, mid_net=False):
    """Hub arc S (3.40)-(3.45); shroud clamped cubic in a 45-deg frame S (3.46)-(3.51);
    blade angles S (3.34)-(3.38) with A coefficient from A (6-17); beta_bar_h from zero TE rake.
    arc_shroud=True re-spaces the shroud points to equal MERIDIONAL fraction (S p.33/app. B).
    mid_net=True sets the mid-passage area net of blade metal, S (3.61) p.34; the default follows
    the MATLAB: gross area, target 0.5 (A1 gross + A2 net)."""
    c, inl, t, Z = D['c'], D['inl'], D['tip'], D['Z']; r2, r1h, r1s = c['r2'], c['r1h'], inl['r1s']
    tB1 = D['tB1']; tB2 = 2*tB1 if tB2 is None else tB2
    dz = 2*r2*(0.014+0.023*r2/r1h+1.58*t['phi']); dr = r2-r1h      # A (6-3)
    if dr >= dz: aC2, L2, RC = math.pi/2, dr-dz, dz
    else: aC2 = 2*math.atan(dr/dz); L2 = 0.0; RC = dz/math.sin(aC2)
    z = np.linspace(0, 1, NM); s = z*(RC*aC2+L2); th = np.minimum(s/RC, aC2); ex = np.maximum(s-RC*aC2, 0)
    hz = RC*np.sin(th)+ex*math.cos(aC2); hr = r1h+RC*(1-np.cos(th))+ex*math.sin(aC2)
    b2g = t['A2']/(2*math.pi*r2-Z*tB2/math.cos(t['beta2']))        # S (3.60)
    A1 = math.pi*(r1s**2-r1h**2); Amid = 0.5*(A1+t['A2'])
    im = (NM-1)//2; Hm = np.array([hz[im], hr[im]]); nh = np.array([-math.sin(th[im]), math.cos(th[im])])
    P1, P3 = np.array([0, r1s]), np.array([dz-b2g, r2]); q = math.sqrt(.5)
    rot = lambda P: np.array([(P[0]+P[1])*q, (P[1]-P[0])*q])
    def shroud(d):
        Q = np.array([rot(P1), rot(Hm+d*nh), rot(P3)])
        cs = interpolate.CubicSpline(Q[:, 0], Q[:, 1], bc_type=((1, math.tan(-math.pi/4)), (1, math.tan(math.pi/4))))
        x = np.linspace(Q[0, 0], Q[2, 0], NM); y = cs(x); return (x-y)*q, (x+y)*q
    def area_err(d):
        sz, sr = shroud(d); sa = np.r_[0, np.cumsum(np.hypot(np.diff(sz), np.diff(sr)))]
        Sm = np.array([np.interp(sa[-1]/2, sa, sz), np.interp(sa[-1]/2, sa, sr)])
        j = (NM-1)//2; aS = math.atan2(sr[j]-sr[j-1], sz[j]-sz[j-1]); dv = Sm-Hm
        eps = math.atan2(dv[1], dv[0])-(0.5*(th[im]+aS)+math.pi/2)  # A (7-34)
        if mid_net:                                     # metal: Z tB / cos(beta) per unit height
            b1 = 0.5*(inl['beta1h']+inl['beta1s']); bm = 0.5*(b1+t['beta2'])
            return (math.pi*(Hm[1]+Sm[1])-Z*tB2/math.cos(bm))*np.hypot(*dv)*math.cos(eps)-0.5*(c['m_dot']/(inl['rho1']*inl['Cm1'])+t['A2'])
        return math.pi*(Hm[1]+Sm[1])*np.hypot(*dv)*math.cos(eps)-Amid
    d = optimize.brentq(area_err, 0.15*(r1s-r1h), 1.3*(r1s-r1h)); sz, sr = shroud(d)
    if arc_shroud:
        sa = np.r_[0, np.cumsum(np.hypot(np.diff(sz), np.diff(sr)))]; u = z*sa[-1]
        sz, sr = np.interp(u, sa, sz), np.interp(u, sa, sr)
    b2 = t['beta2']; b1h, b1s = inl['beta1h'], inl['beta1s']
    bs = b1s+(b2-b1s)*(3*z**2-2*z**3)
    def bh_(bb):
        return b1h-4*(b2-2*bb+b1h)*z+(11*b2-16*bb+5*b1h)*z**2+(-6*b2+8*bb-2*b1h)*z**3
    def wrap(Zc, Rc, be):
        dm = np.hypot(np.diff(Zc), np.diff(Rc)); f = np.tan(be)/Rc; return np.r_[0, np.cumsum(.5*(f[1:]+f[:-1])*dm)]
    ths = wrap(sz, sr, bs)
    bb = optimize.brentq(lambda b: wrap(hz, hr, bh_(b))[-1]-ths[-1], math.radians(-60), math.radians(15))
    bh = bh_(bb); thh = wrap(hz, hr, bh)
    Xh = np.c_[hr*np.cos(thh), hr*np.sin(thh), hz]; Xs = np.c_[sr*np.cos(ths), sr*np.sin(ths), sz]
    thick = tB1+(tB2-tB1)*np.minimum(z/ramp, 1) if tB2 != tB1 else np.full(NM, tB1)
    LBh = np.sum(np.hypot(np.diff(hz), np.diff(hr))/np.cos(.5*(bh[1:]+bh[:-1])))
    LBs = np.sum(np.hypot(np.diff(sz), np.diff(sr))/np.cos(.5*(bs[1:]+bs[:-1])))
    Xm = .5*(Xh+Xs); LBm = np.sum(np.linalg.norm(np.diff(Xm, axis=0), axis=1))
    return dict(zeta=z, Xh=Xh, Xs=Xs, thick=thick, b2geo=b2g, betaBar=bb, bh=bh, bs=bs, thh=thh, ths=ths,
                hz=hz, hr=hr, sz=sz, sr=sr, dz=dz, RC=RC, L2=L2, LBh=LBh, LBs=LBs, LBm=LBm, tB2=tB2)

def surfaces(g, f):
    X = (1-f)*g['Xh']+f*g['Xs']; B = g['Xs']-g['Xh']; B = B/np.linalg.norm(B, axis=1)[:, None]
    S = np.gradient(X, g['zeta'], axis=0, edge_order=2); S /= np.linalg.norm(S, axis=1)[:, None]
    n = np.cross(S, B); n /= np.linalg.norm(n, axis=1)[:, None]
    t = g['thick'] if 'thick_s' not in g else (1-f)*g['thick']+f*g['thick_s']; h = .5*t[:, None]*n
    return X, X+h, X-h, S

# ------------------------------------------------------------------ throat, three definitions
def _rotz(P, a):
    ca, sa = math.cos(a), math.sin(a); return P@np.array([[ca, sa, 0], [-sa, ca, 0], [0, 0, 1]])

def _mindist(P, Q):
    """min distance vertex(P) -> polyline(Q); returns d, index in P, point on Q, fractional index on Q"""
    from scipy.spatial import cKDTree
    t = cKDTree(Q); d, j = t.query(P); best = (np.inf,)
    for i in np.argsort(d)[:60]:
        for k in (j[i]-1, j[i]):
            if k < 0 or k+1 >= len(Q): continue
            a, b = Q[k], Q[k+1]; u = np.clip(np.dot(P[i]-a, b-a)/max(np.dot(b-a, b-a), 1e-30), 0, 1)
            dd = np.linalg.norm(P[i]-(a+u*(b-a)))
            if dd < best[0]: best = (dd, i, a+u*(b-a), k+u)
    return best

def throat_3d(g, Z, NL=41, zmax=0.6):
    """Definition 1: CR sec 11.5 p.355 'minimum spacing between adjacent blades' on each span layer;
    area = flow-normal part of the ruled strip."""
    m = g['zeta'] <= zmax; zs = g['zeta'][m]; dth = 2*math.pi/Z; P, Q, E, W, ZP, ZQ = [], [], [], [], [], []
    for f in np.linspace(0, 1, NL):
        X, pr, su, S = surfaces(g, f); pr, su = pr[m], su[m]
        cand = []
        for (a, b) in ((pr, _rotz(su, dth)), (su, _rotz(pr, dth))):
            d1 = _mindist(a, b); d2 = _mindist(b, a)
            if d1[0] <= d2[0]: cand.append((d1[0], a[d1[1]], d1[2], np.interp(d1[1], range(len(zs)), zs), np.interp(d1[3], range(len(zs)), zs)))
            else: cand.append((d2[0], d2[2], b[d2[1]], np.interp(d2[3], range(len(zs)), zs), np.interp(d2[1], range(len(zs)), zs)))
        w, p, q, zp, zq = min(cand, key=lambda x: x[0])
        s1 = np.array([np.interp(zp, g['zeta'], S[:, k]) for k in range(3)]); s2 = _rotz(np.array([[np.interp(zq, g['zeta'], S[:, k]) for k in range(3)]]), dth)[0]
        e = s1+s2; P.append(p); Q.append(q); E.append(e/np.linalg.norm(e)); W.append(w); ZP.append(zp); ZQ.append(zq)
    P, Q, E = map(np.array, (P, Q, E)); A = 0; r2 = 0; strips = []
    for k in range(NL-1):
        v = .5*np.cross(Q[k+1]-P[k], P[k+1]-Q[k]); e = E[k]+E[k+1]; a = abs(np.dot(v, e/np.linalg.norm(e)))
        cen = .25*(P[k]+Q[k]+P[k+1]+Q[k+1]); rr = cen[0]**2+cen[1]**2; strips.append((a, math.sqrt(rr))); A += a; r2 += a*rr
    return dict(A=Z*A, rrms=math.sqrt(r2/A), width=np.array(W), zP=np.array(ZP), zQ=np.array(ZQ), strips=strips)

def throat_aungier(g, Z, NL=21, zmax=0.6, anchored=False):
    """Definition 2: A sec 7.6 (7-50)-(7-53): throat width in the conformal (X, Y) plane of each stream
    surface, area = mean h_t * dn*cos(eps). anchored=True measures from the blade leading edge only."""
    m = g['zeta'] <= zmax; dth = 2*math.pi/Z; H = []; R_ = []
    fs = np.linspace(0, 1, NL); MID = []
    for f in fs:
        X, pr, su, _ = surfaces(g, f)
        r = np.hypot(X[:, 0], X[:, 1]); mm = np.r_[0, np.cumsum(np.hypot(np.diff(r), np.diff(X[:, 2])))]
        XX = np.r_[0, np.cumsum(np.diff(mm)/(.5*(r[1:]+r[:-1])))]
        def plane(S3):  # map a blade-surface curve onto the stream surface (m by projection, theta exact)
            zz, rr = S3[:, 2], np.hypot(S3[:, 0], S3[:, 1]); tz, tr = np.gradient(X[:, 2], mm), np.gradient(r, mm)
            m_ = mm+(zz-X[:, 2])*tz+(rr-r)*tr
            return m_, np.interp(m_, mm, XX, left=None)+np.where(m_ < 0, m_/r[0], 0), np.unwrap(np.arctan2(S3[:, 1], S3[:, 0]))
        a, b = plane(pr), plane(su); best = (np.inf,)
        for (u, v) in ((a, b), (b, a)):
            U = [q[m] for q in u]; V = [q[m] for q in v]
            idx = [0] if anchored else range(0, len(U[0]), 4)
            for i in idx:
                dX = V[1]-U[1][i]; dY = V[2]+dth-U[2][i]; dm = V[0]-U[0][i]
                reff = np.where(np.abs(dX) > 1e-9, dm/np.where(np.abs(dX) > 1e-9, dX, 1), np.interp(U[0][i], mm, r))
                h = np.hypot(dX, dY)*reff; k = int(np.argmin(h))
                if h[k] < best[0]: best = (h[k], .5*(U[0][i]+V[0][k]))
        H.append(best[0]); MID.append([np.interp(best[1], mm, r), np.interp(best[1], mm, X[:, 2]),
                                       np.interp(best[1], mm, np.gradient(r, mm)), np.interp(best[1], mm, np.gradient(X[:, 2], mm))])
    MID = np.array(MID); A = 0
    for k in range(NL-1):
        dr, dz = MID[k+1, 0]-MID[k, 0], MID[k+1, 1]-MID[k, 1]; tr, tz = .5*(MID[k, 2]+MID[k+1, 2]), .5*(MID[k, 3]+MID[k+1, 3])
        A += .5*(H[k]+H[k+1])*abs(dr*tz-dz*tr)/math.hypot(tr, tz)       # dn*cos(eps): span normal to the meridional direction
    return dict(A=Z*A, width=np.array(H))

def channel_area(g, Z, NL=81, thick=None):
    """Definition 3: channel theory. Area normal to the mean camber at each meridional fraction,
    A(zeta) = int (2 pi r cos(beta) - Z t_n) dn; its minimum is a formula-based throat estimate."""
    fs = np.linspace(0, 1, NL); rows = []; t = g['thick'] if thick is None else thick
    for f in fs:
        X = (1-f)*g['Xh']+f*g['Xs']; r = np.hypot(X[:, 0], X[:, 1]); th = np.unwrap(np.arctan2(X[:, 1], X[:, 0]))
        dm = np.hypot(np.gradient(r), np.gradient(X[:, 2])); rows.append((2*np.pi*r*np.cos(np.arctan2(r*np.gradient(th), dm))-Z*t, r, X[:, 2], np.gradient(r)/dm, np.gradient(X[:, 2])/dm))
    A = 0
    for a, b in zip(rows[:-1], rows[1:]):
        dn = np.abs((b[1]-a[1])*.5*(a[4]+b[4])-(b[2]-a[2])*.5*(a[3]+b[3])); A = A+.5*(a[0]+b[0])*dn
    return A

# ------------------------------------------------------------------ choke
def flux_max(c, u, irot=None):
    """max over W of rho(W) W on a streamline of rothalpy irot at blade speed u, isentropic from (T01, P01)."""
    irot = CP*c['T01'] if irot is None else irot; r01 = c['P01']/(R*c['T01'])
    f = lambda W: -r01*(((irot+.5*u*u-.5*W*W)/CP)/c['T01'])**(1/(G-1))*W
    return -optimize.minimize_scalar(f, bounds=(1, math.sqrt(2*(irot+.5*u*u))*0.999), method='bounded', options=dict(xatol=1e-9)).fun

def A_LE(c, inl, Z, t):
    """CR (11.29) p.355, as an integral instead of a sum"""
    b = lambda r: inl['beta1h']+(r-c['r1h'])/(inl['r1s']-c['r1h'])*(inl['beta1s']-inl['beta1h'])
    return integrate.quad(lambda r: 2*math.pi*r*math.cos(b(r))-Z*t, c['r1h'], inl['r1s'])[0]

# ------------------------------------------------------------------ tip mixing and vaneless diffuser
def mixed_out(c, t, b2g):
    """Continuity, angular momentum, T0 and meridional momentum: p2 A + m Cm2 = pm A + m Cm.
    With pm = m R T/(A Cm) and T = T02-(Cm^2+Cu^2)/2cp this is a quadratic in Cm."""
    A = 2*math.pi*c['r2']*b2g; m = c['m_dot']; S_ = (t['P2']*A+m*t['Cm2'])/m; Th = t['T02']-t['Cu2']**2/(2*CP)
    roots = np.roots([1-R/(2*CP), -S_, R*Th]); Cm = min(x.real for x in roots if abs(x.imag) < 1e-9 and x.real > 0)
    T = Th-Cm**2/(2*CP); p = m*R*T/(A*Cm); return dict(Cm=Cm, p=p, T=T, P0=p*(t['T02']/T)**K_, M=math.hypot(Cm, t['Cu2'])/math.sqrt(G*R*T), al=math.atan2(t['Cu2'], Cm), Q=t['rho2']*t['Cm2']*A/m)

def vaneless(c, t, mx, b2g, aC2=math.pi/2, k=0.010, r3=1.10, pinch=0.90, r5=1.80):
    """S (6.25), (6.29), (6.31), (6.34), (6.35); widths S (6.36)-(6.44)"""
    r2 = c['r2']; b2 = b2g; R3 = r3*r2; b3 = pinch*b2
    Ch = (math.cos(aC2)/math.sin(aC2))/(2*(r2-R3)); Bh = -2*R3*Ch; Ah = -Bh*r2-Ch*r2**2
    z3s = Ah+Bh*R3+Ch*R3**2-b3; F = (-b2-z3s)/(R3-r2)**2; E = -2*R3*F; D = -b2-r2*E-r2**2*F
    w = lambda r: (Ah+Bh*r+Ch*r*r-(D+E*r+F*r*r)) if r <= R3 else b3
    M2, a2, T0 = mx['M'], mx['al'], t['T02']
    def rhs(x, y):
        MM, ta = y; r = x*r2; B = w(r)/b2; dB = (w(r*(1+1e-6))-w(r*(1-1e-6)))/(2e-6*x*b2)
        T = T0/(1+.2*MM); C = math.sqrt(MM*G*R*T); se = math.sqrt(1+ta*ta)
        p = mx['p']/(x*B)*math.cos(a2)*se*M2/math.sqrt(MM)*math.sqrt((1+.2*M2**2)/(1+.2*MM))
        Cf = k*(1.8e5/(p/(R*T)*C*w(r)/mu_air(T)))**.2; fr = Cf*se/B*(r2/b2); den = MM-se**2
        return [-2*(1+.2*MM)/den*((G*MM-ta**2)*fr-dB/B-se**2/x)*MM, se**2/den*((1+.4*MM)*fr-dB/B-MM/x)*ta]
    s1 = integrate.solve_ivp(rhs, (1, r3), [M2**2, math.tan(a2)], rtol=1e-10, atol=1e-12)
    s2 = integrate.solve_ivp(rhs, (r3, r5), s1.y[:, -1], rtol=1e-10, atol=1e-12); MM, ta = s2.y[:, -1]
    B = b3/b2; p5 = mx['p']/(r5*B)*math.cos(a2)*math.sqrt(1+ta*ta)*M2/math.sqrt(MM)*math.sqrt((1+.2*M2**2)/(1+.2*MM))
    return dict(p5=p5, M5=math.sqrt(MM), al5=math.atan(ta), P05=p5*(1+.2*MM)**K_, Cp=(p5-mx['p'])/(mx['P0']-mx['p']))

def stage(c, t, P05):
    PR = P05/c['P01']; tau = t['T02']/c['T01']
    return dict(PR=PR, eta_p=math.log(PR)/(K_*math.log(tau)), eta_s=(PR**(1/K_)-1)/(tau-1))

CASES = {'jetcat_m1': dict(m_dot=0.9, N=80000., r2=0.0635, r1h=0.012, T01=287., P01=94598., alpha1p=60.),
         'nasa_m1':   dict(m_dot=0.9072, N=90000., r2=0.0635, r1h=0.012, T01=287., P01=94598., alpha1p=60.)}

if __name__ == "__main__":
    ref = json.load(open(sys.argv[1]))
    r3 = ref['jetcat_m3']; CASES['jetcat_m3'] = {k: r3[k] for k in ('m_dot', 'N', 'r2', 'r1h', 'T01', 'P01', 'alpha1p')}
    worst = 0
    for name, c in CASES.items():
        v = ref[name]; D = design(c); inl, t = D['inl'], D['tip']; g = geometry(D)
        th = throat_3d(g, D['Z']); q = flux_max(c, inl['om']*th['rrms']); mx = mixed_out(c, t, g['b2geo'])
        df = vaneless(c, t, mx, g['b2geo']); st = stage(c, t, df['P05']); ale = A_LE(c, inl, D['Z'], D['tB1'])
        rows = [('phi', t['phi'], v['phi']), ('r1s [mm]', 1e3*inl['r1s'], 1e3*v['r1s']), ('r1m [mm]', 1e3*inl['r1m'], 1e3*v['r1m']),
                ('Cm1', inl['Cm1'], v['Cm1']), ('beta1h [deg]', math.degrees(inl['beta1h']), math.degrees(v['beta1h'])), ('beta1s [deg]', math.degrees(inl['beta1s']), math.degrees(v['beta1s'])),
                ('M1s_rel', inl['M1s'], v['M1s_rel']), ('Z free', D['Zfree'], v['Zfree']), ('Z', D['Z'], v['Z']), ('BL', t['BL'], v['BL']),
                ('beta2 [deg]', math.degrees(t['beta2']), math.degrees(v['beta2'])), ('sigma', t['sigma'], v['sigma']), ('lambda', t['lam'], v['lambda']),
                ('dEta size', t['dEta'], v['dEta']), ('P02 [kPa]', t['P02']/1e3, v['P02']/1e3), ('b2geo [mm]', 1e3*g['b2geo'], 1e3*v['b2geo']),
                ('dzI [mm]', 1e3*g['dz'], 1e3*v['dzI']), ('betaBar_h [deg]', math.degrees(g['betaBar']), math.degrees(v['betaBarH'])), ('wrap hub [deg]', math.degrees(g['thh'][-1]), math.degrees(v['wrap_h'])),
                ('A_LE [mm2]', 1e6*ale, 1e6*v['A_LE']), ('A_th [mm2]', 1e6*th['A'], 1e6*v['A_th']), ('A* [mm2]', 1e6*c['m_dot']/q, 1e6*v['Astar']),
                ('mdot choke', th['A']*q, v['mdot_choke']), ('margin [%]', 100*(th['A']*q/c['m_dot']-1), 100*v['margin']),
                ('Q diffuser in', mx['Q'], v['Qin']), ('Cm mixed', mx['Cm'], v['ttCm']), ('dP0 mix [%]', 100*(1-mx['P0']/t['P02']), 100*v['ttdP0']),
                ('Cp', df['Cp'], v['Cp']), ('PR stage', st['PR'], v['PR_stage']), ('eta_p stage', st['eta_p'], v['eta_p_stage']), ('eta_s stage', st['eta_s'], v['eta_s_stage'])]
        print(f'\n=== {name}\n{"quantity":18s}{"independent":>14s}{"MATLAB":>14s}{"diff %":>10s}')
        for n, a, b in rows:
            d = 100*(a-b)/b if b else 0; worst = max(worst, abs(d)); print(f'{n:18s}{a:14.6f}{b:14.6f}{d:10.3f}')
    print(f'\nlargest relative difference: {worst:.3f} %')
