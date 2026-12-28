#!/usr/bin/env python3
"""Independent check of the source formulations D1-D4 (docs/11), JetCat and Schiff's example.

Written from the printed equations, not from the MATLAB. Solved differently on purpose:
  inlet            quadrature + simultaneous root find     (MATLAB: 40-slice march)
  tip              simultaneous root find                  (MATLAB: fixed-point loop)
  shroud           scipy CubicSpline, 4001-point arc table (MATLAB: hand-derived 3-knot formula)
  mid-passage area adaptive quadrature of Schiff (3.61)    (MATLAB: 40-step midpoint sum)
  hub angle <-> rake  nested root find                     (MATLAB: fixed point)
  L_B              secant on L_B(blade) - L_B for each integer Z   (MATLAB: substitution)
  mean streamline  400 points across, 4001 along           (MATLAB: 40 across, 101 along)
  realized angle   spline derivative of the 3D surface     (MATLAB: 3-point difference)
Same limits as independent_chain.py: it shows that the equations are solved correctly, and it shares
my reading of the sources. Usage: python3 independent_sources.py source_reference.json
"""
import json, math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy import integrate, interpolate, optimize
from independent_chain import (G, R, CP, K_, correlations, size_corr, throat_3d, flux_max, mixed_out, vaneless, stage)
from tip_transition_check import held_P0

NM = 4001


def inlet(c, Z):
    om = 2*math.pi*c['N']/60; r1h = c['r1h']; al = math.radians(c['alpha1p']); i1 = math.radians(c['i1'])
    tk = lambda f: c['tB1']*(1+(c['taper']-1)*f)
    def st(r1s, r1m):
        Cm = om*r1m/math.tan(al); T1 = c['T01']-Cm**2/(2*CP); rho = c['P01']*(T1/c['T01'])**K_/(R*T1)
        f = (r1m-r1h)/(r1s-r1h); ah, as_ = -math.atan(om*r1h/Cm), -math.atan(om*r1s/Cm)
        ih = ((-al+i1-ah)-f*(as_-ah))/(1-0.75*f)                    # S (3.55)
        return Cm, T1, rho, ah+ih, as_+0.25*ih
    def net(r1s, r1m, a, b):
        _, _, _, bh, bs = st(r1s, r1m); f = lambda r: (r-r1h)/(r1s-r1h)
        return integrate.quad(lambda r: 2*math.pi*r-Z*tk(f(r))/math.cos(bh+f(r)*(bs-bh)), a, b, epsabs=1e-15)[0]
    def F(x):
        Cm, T1, rho, *_ = st(*x); A = c['m_dot']/(rho*Cm)
        return [net(x[0], x[1], r1h, x[0])/A-1, net(x[0], x[1], r1h, x[1])/A-.5]
    r1s, r1m = optimize.fsolve(F, [0.62*c['r2'], 0.45*c['r2']], xtol=1e-13)
    Cm, T1, rho, bh, bs = st(r1s, r1m)
    return dict(r1s=r1s, r1m=r1m, Cm1=Cm, T1=T1, rho1=rho, beta1h=bh, beta1s=bs, om=om, W1m=math.hypot(Cm, om*r1m), A1net=c['m_dot']/(rho*Cm))


def tip(c, inl, Z, LB, schiff):
    """Aungier (1995) eqs (15)-(17): A2 = m/(rho2 Cm2), lambda in the work equation; width S (3.60)."""
    r2 = c['r2']; U2 = inl['om']*r2; phi = c['m_dot']/(c['P01']/(R*c['T01'])*math.pi*r2**2*U2); k = correlations(phi)
    Cu2 = k['IB']*U2; Cm2 = Cu2*(0.26+3*phi); T02 = c['T01']+k['I']*U2**2/CP; T2 = T02-(Cu2**2+Cm2**2)/(2*CP)
    A1 = math.pi*(inl['r1s']**2-c['r1h']**2); f = (inl['r1m']-c['r1h'])/(inl['r1s']-c['r1h']); b1m = inl['beta1h']+f*(inl['beta1s']-inl['beta1h'])
    t2 = .5*c['tB2']*(1+c['taper'])
    def close(d):
        if schiff: P02 = c['P01']*(1+k['etaI']*k['IB']*U2**2/(CP*c['T01']))**K_                      # S (3.17), (3.18)
        else: P02 = c['P01']*(T02/c['T01'])**((k['etaI']*k['IB']/k['I']+d)*K_)
        P2 = P02*(T2/T02)**K_; rho2 = P2/(R*T2); A2 = c['m_dot']/(rho2*Cm2)
        def F(x):
            b, L = x; w = A2/(2*math.pi*r2-Z*t2/math.cos(b)); sig = 1-math.sqrt(math.cos(b))/Z**.7
            Kl = 1+(.3+(w/LB)**2)*w*A2**2*math.cos(b)**2/(LB*A1**2*math.cos(b1m)**2)
            return [sig*(1+L*Cm2*math.tan(b)/U2)-k['IB'], 1.02*(Kl+(.00175/phi)**2+.0015/phi-.022*math.log(phi))-L]
        b, L = optimize.fsolve(F, [-.5, 1.1], xtol=1e-13); assert max(map(abs, F([b, L]))) < 1e-10
        return dict(resid=max(map(abs, F([b, L]))), P02=P02, P2=P2, rho2=rho2, A2=A2, beta2=b, lam=L, b2=A2/(2*math.pi*r2-Z*t2/math.cos(b)), sigma=1-math.sqrt(math.cos(b))/Z**.7)
    d = 0.0 if schiff else optimize.brentq(lambda d: sum(size_corr(phi, inl, LB, close(d)['b2'], 2*r2))-d, -.3, .1, xtol=1e-14)
    o = close(d); W2 = math.hypot(Cm2, U2-Cu2)
    o.update(k); o.update(phi=phi, U2=U2, Cu2=Cu2, Cm2=Cm2, T02=T02, T2=T2, dEta=d, W2=W2, BL=8*math.pi*r2*Cu2/(Z*LB)/(inl['W1m']+W2))
    return o


def blade(c, inl, t, Z):
    r2, r1h, r1s = c['r2'], c['r1h'], inl['r1s']; z = np.linspace(0, 1, NM)
    dz = 2*r2*(.014+.023*r2/r1h+1.58*t['phi']); dr = r2-r1h
    if dr >= dz: a2, L2, RC = math.pi/2, dr-dz, dz
    else: a2 = 2*math.atan(dr/dz); L2, RC = 0., dz/math.sin(a2)
    s = z*(RC*a2+L2); th = np.minimum(s/RC, a2); ex = np.maximum(s-RC*a2, 0)
    hz = RC*np.sin(th)+ex*math.cos(a2); hr = r1h+RC*(1-np.cos(th))+ex*math.sin(a2)
    b2, bh1, bs1 = t['beta2'], inl['beta1h'], inl['beta1s']
    ramp = np.sqrt(1-(1-np.minimum(z/.1, 1))**2) if c['tapered'] else np.minimum(z/.1, 1)
    tk_h = c['tB1']+(c['tB2']-c['tB1'])*ramp; tk_s = c['taper']*tk_h
    im = (NM-1)//2; H = np.array([hz[im], hr[im]]); nh = np.array([-math.sin(th[im]), math.cos(th[im])]); q = math.sqrt(.5)
    rot = lambda P: ((P[0]+P[1])*q, (P[1]-P[0])*q)
    def shroud(d):
        X, Y = np.array([rot((0, r1s)), rot(H+d*nh), rot((dz-t['b2'], r2))]).T
        cs = interpolate.CubicSpline(X, Y, bc_type=((1, -1.), (1, 1.))); x = np.linspace(X[0], X[2], 3*NM)
        sa = integrate.cumulative_simpson(np.sqrt(1+cs(x, 1)**2), x=x, initial=0)
        xs = interpolate.CubicSpline(sa, x)(z*sa[-1]); y = cs(xs)
        return (xs-y)*q, (xs+y)*q, np.arctan(cs(xs, 1))+math.pi/4, sa[-1]
    bs = bs1+(b2-bs1)*(3*z**2-2*z**3)
    hubb = lambda m: bh1-4*(b2-2*m+bh1)*z+(11*b2-16*m+5*bh1)*z**2+(-6*b2+8*m-2*bh1)*z**3
    wrap = lambda zz, rr, b: integrate.cumulative_simpson(np.tan(b)/rr*np.hypot(np.gradient(zz, z, edge_order=2), np.gradient(rr, z, edge_order=2)), x=z, initial=0)
    def fit(m):                                                   # shroud point for a given mid hub angle
        target = .5*(inl['A1net']+t['A2'])
        def err(d):
            sz, sr, sa, _ = shroud(d); v = np.array([sz[im], sr[im]])-H; ell = np.hypot(*v)
            eps = math.atan2(v[1], v[0])-(.5*(th[im]+sa[im])+math.pi/2)
            g = lambda x: 2*math.pi*(H[1]+x*v[1])-Z*(tk_h[im]+x*(tk_s[im]-tk_h[im]))/math.cos(m+x*(bs[im]-m))
            return integrate.quad(g, 0, 1, epsabs=1e-14)[0]*ell*math.cos(eps)-target
        return shroud(optimize.brentq(err, .1*(r1s-r1h), 1.4*(r1s-r1h), xtol=1e-13))
    def rake(m):
        sz, sr, _, _ = fit(m); return wrap(hz, hr, hubb(m))[-1]-wrap(sz, sr, bs)[-1]
    m = optimize.brentq(rake, math.radians(-60), math.radians(15), xtol=1e-12)
    sz, sr, sa, _ = fit(m); bh = hubb(m); thh, ths = wrap(hz, hr, bh), wrap(sz, sr, bs)
    Xh = np.c_[hr*np.cos(thh), hr*np.sin(thh), hz]; Xs = np.c_[sr*np.cos(ths), sr*np.sin(ths), sz]
    # Schiff App. C
    f = (np.arange(400)+.5)/400; ell = np.hypot(sz-hz, sr-hr); w = ell*np.cos(np.arctan2(sr-hr, sz-hz)-(.5*(th+sa)+math.pi/2))
    B = bh[:, None]+(bs-bh)[:, None]*f; dA = (2*math.pi*(hr[:, None]+(sr-hr)[:, None]*f)*np.cos(B)-Z*(tk_h[:, None]+(tk_s-tk_h)[:, None]*f))*w[:, None]/400
    cu = np.c_[np.zeros(NM), np.cumsum(dA, 1)]; e = np.arange(401)/400
    fm = np.array([np.interp(.5*u[-1], u, e) for u in cu]); mz, mr, mb = hz+fm*(sz-hz), hr+fm*(sr-hr), bh+fm*(bs-bh)
    LB = np.sum(np.hypot(np.diff(mz), np.diff(mr))/np.cos(.5*(mb[1:]+mb[:-1])))
    X = Xh+fm[:, None]*(Xs-Xh); LB3 = np.sum(np.linalg.norm(np.diff(X, axis=0), axis=1))
    k = 21; dh = interpolate.CubicSpline(z[:k], Xh[:k])(0, 1); ds = interpolate.CubicSpline(z[:k], Xs[:k])(0, 1)
    ang = lambda x: math.atan2((1-x)*dh[1]+x*ds[1], math.hypot((1-x)*dh[0]+x*ds[0], (1-x)*dh[2]+x*ds[2]))
    fr = (inl['r1m']-r1h)/(r1s-r1h); i_real = ang(fr)+math.radians(c['alpha1p'])
    tq = lambda x: c['tB1']*(1+(c['taper']-1)*x); rr = lambda x: r1h+x*(r1s-r1h)
    A_real = integrate.quad(lambda x: (2*math.pi*rr(x)-Z*tq(x)/math.cos(ang(x)))*(r1s-r1h), 0, 1)[0]
    ALE = integrate.quad(lambda x: (2*math.pi*rr(x)*math.cos(ang(x))-Z*tq(x))*(r1s-r1h), 0, 1)[0]
    return dict(zeta=z, Xh=Xh, Xs=Xs, thick=tk_h, thick_s=tk_s, LB=LB, LB3D=LB3, b2geo=t['b2'], m=m, i_real=i_real, A_real=A_real, ALE=ALE, aC2=a2,
                K=(m-.5*(b2+bh1))/(math.pi/2-.5*(b2+bh1)))


def solve(c, schiff=False):
    Z = int(c['Z']); inl = inlet(c, Z)
    g = lambda L: blade(c, inl, tip(c, inl, Z, L, schiff), Z)['LB']-L
    LB = optimize.newton(g, c['r2']*1.1, x1=c['r2']*1.2, tol=1e-10); t = tip(c, inl, Z, LB, schiff)
    return inl, t, blade(c, inl, t, Z), LB


if __name__ == '__main__':
    ref = json.load(open(sys.argv[1])); worst = (0, '')
    for name, v in ref.items():
        inl, t, b, LB = solve(v, name == 'schiff'); d = math.degrees
        n = NM//5; sub = dict(b); idx = slice(0, NM, 5)
        for q in ('zeta', 'Xh', 'Xs', 'thick', 'thick_s'): sub[q] = b[q][idx]
        th = throat_3d(sub, int(v['Z']), NL=41); mar = th['A']*flux_max(v, inl['om']*th['rrms'])/v['m_dot']-1
        rows = [('r1s [mm]', 1e3*inl['r1s'], 1e3*v['r1s']), ('r1m [mm]', 1e3*inl['r1m'], 1e3*v['r1m']), ('beta1h [deg]', d(inl['beta1h']), d(v['beta1h'])),
                ('L_B App. C [mm]', 1e3*LB, 1e3*v['LB']), ('L_B 3D [mm]', 1e3*b['LB3D'], 1e3*v['LB3D']), ('BL', t['BL'], v['BL']), ('W1', inl['W1m'], v['W1']), ('W2', t['W2'], v['W2']),
                ('beta2 [deg]', d(t['beta2']), d(v['beta2'])), ('lambda', t['lam'], v['lambda']), ('sigma', t['sigma'], v['sigma']), ('b2geo [mm]', 1e3*b['b2geo'], 1e3*v['b2geo']), ('K rake', b['K'], v['K']),
                ('i realized [deg] *', d(b['i_real']), d(v['i_real'])), ('A net gen. [mm2]', 1e6*b['A_real'], 1e6*v['A_real']), ('A_LE gen. [mm2]', 1e6*b['ALE'], 1e6*v['ALE_real']),
                ('A_th [mm2]', 1e6*th['A'], 1e6*v['A_th']), ('margin [%] *', 100*mar, 100*v['margin'])]
        T0r = inl['T1']+inl['W1m']**2/(2*CP); a = math.sqrt((G-1)*CP*2*T0r/(G+1))
        rows += [('bound printed', 1.2*inl['W1m']/a, v['bound_printed']), ('bound meridional', 1.2*inl['Cm1']/a, v['bound_mer'])]
        if name != 'schiff':
            t['alpha2'] = math.atan(1/(.26+3*t['phi'])); mx = held_P0(v, t, b['b2geo']) if v['held'] else mixed_out(v, t, b['b2geo'])
            s = stage(v, t, vaneless(v, t, mx, b['b2geo'])['P05']); rows += [('PR stage', s['PR'], v['PR']), ('eta_p stage', s['eta_p'], v['eta_p'])]
        print(f'\n=== {name}  (Z = {int(v["Z"])})\n{"quantity":20s}{"independent":>14s}{"package":>14s}{"difference":>12s}')
        for q, x, y in rows:
            if q.endswith('*'): e = f'{x-y:+11.3f} '
            else:
                r = 100*(x/y-1); e = f'{r:+10.3f} %'
                if abs(r) > abs(worst[0]): worst = (r, f'{q} in {name}')
            print(f'{q:20s}{x:14.6f}{y:14.6f}{e}')
    print(f'\nlargest relative difference {worst[0]:+.3f} % ({worst[1]});  * absolute difference in the unit shown')
