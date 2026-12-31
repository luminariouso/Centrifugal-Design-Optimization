#!/usr/bin/env python3
"""Independent check of impellerAnalysis.m, and the size of the omitted curvature correction (5-26).

    octave-cli --eval "addpath('verification'); dumpImpellerAnalysis('ia.csv');"
    python3 verification/impeller_analysis_check.py ia.csv

Written from the printed pages of Aungier (2000) for this purpose, not translated from the MATLAB file and not importing the
investigation scripts. Input: geometry, duty and gas of ia.csv. Method: one simultaneous solution for density and distortion factor at
each Cm2 (scipy root), where the MATLAB code substitutes; the root in Cm2 by brentq below the peak of the mass flow.
It shares with the MATLAB code the geometry evaluation, the reading of the equations and the approximations of docs/21, so agreement
shows a correct implementation, not a correct model. Angles from meridional. Equation numbers and pages: Aungier (2000)."""
import csv
import math
import sys

from scipy.optimize import brentq, minimize_scalar, root


def read(f):
    D = {}
    for r in csv.DictReader(open(f)):
        D.setdefault(r['case'], {})[r['name']] = float(r['value'])
    return D


class Blade:
    def __init__(s, d, kappa=0.0):
        """kappa: curvature kappa_m = -d(alpha_C)/dm of (3-19); 0 is the uniform inlet velocity of the analysis."""
        s.__dict__.update({k: v for k, v in d.items() if '.' not in k and k not in ('Cm1', 'ratio', 'Wth')})
        g, cp = s.gam, s.cp; s.k = g/(g - 1); s.U2, s.U1 = s.om*s.r2, s.om*s.r1m; s.b1 = s.r1s - s.r1h
        rho = lambda T: s.P01/(s.R*s.T01)*(T/s.T01)**(1/(g - 1)); T = lambda C: s.T01 - C*C/(2*cp)
        s.Cm1 = brentq(lambda C: rho(T(C))*C*s.A1 - s.m, 1, math.sqrt((g - 1)*cp*2/(g + 1)*s.T01), xtol=1e-13)
        s.T1 = T(s.Cm1); s.rho1 = rho(s.T1); s.p1 = s.rho1*s.R*s.T1
        C = [s.Cm1*(1 + kappa*s.b1/2), s.Cm1, s.Cm1*(1 - kappa*s.b1/2)]                             # (5-26)
        w = []; s.Wx = []
        for c, r, b in zip(C, (s.r1h, s.r1m, s.r1s), (s.beta1h, s.beta1m, s.beta1s)):
            W = math.hypot(c, s.om*r); s.Wx.append(W); t = s.t1h + (r - s.r1h)/s.b1*(s.t1s - s.t1h)
            inc = 0.8*(1 - c/(W*math.cos(b)))**2 + (s.Z*t/(2*math.pi*r*math.cos(b)))**2                # (5-27)
            Ts = s.T01 - c*c/(2*cp); M2 = W*W/(g*s.R*Ts); sh = 0.
            if M2 > 1:                                                                               # normal shock, p. 82
                q = (1 + (g - 1)/2*M2)**s.k; pt = ((g + 1)*M2/((g - 1)*M2 + 2))**s.k*((g + 1)/(2*g*M2 - (g - 1)))**(1/(g - 1)); sh = (1 - pt)/(1 - 1/q)
            w.append(inc + sh)
        s.W1 = s.Wx[1]; lead = (w[0] + 10*w[1] + w[2])/12
        s.M1 = s.W1/math.sqrt(g*s.R*s.T1); s.T1r = s.T1 + s.W1**2/(2*cp); s.p1r = s.p1*(s.T1r/s.T1)**s.k
        s.T2r = s.T1r + (s.U2**2 - s.U1**2)/(2*cp); s.p2i = s.p1r*(s.T2r/s.T1r)**s.k                 # (5-23)
        # throat, p. 82-83
        u = s.om*s.rth; I = cp*s.T01; Tq = (I + u*u/2)/cp*2/(g + 1); s.Ast = s.m/(rho(Tq)*math.sqrt((g - 1)*cp*Tq))
        x = s.ALE/s.Ath; Cr = min(math.sqrt(x), 1 - (x - 1)**2); s.ratio = Cr*s.Ath/s.Ast; s.Wth = math.nan; s.chi = 0.
        if s.ratio > 1:
            s.Wth = brentq(lambda V: rho((I + u*u/2 - V*V/2)/cp)*V*Cr*s.Ath - s.m, 1e-3, math.sqrt((g - 1)*cp*Tq), xtol=1e-12)
            wi = [0.8*(1 - c/(W*math.cos(b)))**2 + (s.Z*(s.t1h + (r - s.r1h)/s.b1*(s.t1s - s.t1h))/(2*math.pi*r*math.cos(b)))**2
                  for c, W, r, b in zip(C, s.Wx, (s.r1h, s.r1m, s.r1s), (s.beta1h, s.beta1m, s.beta1s))]; wi = (wi[0] + 10*wi[1] + wi[2])/12
            low = ((s.Wx[2] - 1.75*s.Wth)/s.W1)**2 if s.Wx[2] >= 1.75*s.Wth else 0.
            lead += max(0.8*(1 - s.Wth/s.W1)**2 - wi, low - wi, 0.)                                  # (5-28) to (5-30)
            X = 11 - 10*s.ratio; s.chi = 0.5*(0.05*X + X**7) if X > 0 else 0.                        # (5-32)
        s.lead = lead; cb = math.cos(s.beta2); s.A2 = (2*math.pi*s.r2 - s.Z*s.tB2/cb)*s.b2
        a, h = s.Ath/s.Z/s.b1, s.b1; w2 = s.A2*cb/s.Z/s.b2; s.dH = (4*a*h/(2*(a + h)) + 4*w2*s.b2/(2*(w2 + s.b2)))/2   # (5-7)
        s.AR = s.A2*cb/(s.A1*math.cos(s.beta_th))                                                    # (4-13)
        t = math.degrees(math.pi/2 - abs(s.beta2)); sg = 1 - math.sqrt(math.sin(math.radians(t)))/s.Z**0.7    # (4-7)
        q = math.sin(math.radians(19 + t/5)); lim = (sg - q)/(1 - q); e = s.r1m/s.r2
        s.sig = sg*(1 - ((e - lim)/(1 - lim))**math.sqrt(t/10)) if e > lim else sg                   # (4-9), (4-10)

    def cf(s, Re):
        """(5-1) to (5-6), p. 74-75, for turbulent flow; roughness height pi Ra, (5-8)."""
        assert Re > 4000
        y = brentq(lambda y: 1/y + 2*math.log10(2.51/(Re*y)), 1e-3, 1); smooth = y*y/4; ed = math.pi*s.Ra/s.dH; Re_e = (Re - 2000)*ed
        rough = 0.25/(2*math.log10(ed/3.71))**2
        return smooth if Re_e < 60 else smooth + (rough - smooth)*(1 - 60/Re_e)

    def exit(s, Cm2, rho2, lam, actual, choking):
        """Residuals of density and distortion factor, and the state."""
        cu = s.sig*(s.U2 + lam*Cm2*math.tan(s.beta2)); wu = s.U2 - cu; W2 = math.hypot(Cm2, wu); T2 = s.T2r - W2*W2/(2*s.cp)
        mu = lambda T: 1.716e-5*(383.55/(T + 110.4))*(T/273.15)**1.5
        Wb2 = max((s.W1**2 + W2**2)/2, (s.Wth**2 + W2**2)/2); fr = 4*s.cf((s.rho1 + rho2)/2*math.sqrt(Wb2)*s.dH/mu((s.T1 + T2)/2))*Wb2/s.W1**2*s.LB/s.dH     # (5-33)
        dW = 4*math.pi*s.r2*cu/(s.Z*s.LB); Wm = (s.W1 + W2 + dW)/2; D = Wm/W2                         # (4-41), (4-42)
        hs = (math.pi/2/s.L*(s.b1 + s.b2)/2*(s.W1 + W2)/2/s.W1)**2/6                                 # (5-35)
        sep = W2 if D <= 2 else W2*D/2; mix = (math.sqrt(sep**2 - wu**2) - Cm2*s.A2/(2*math.pi*s.r2*s.b2))**2/s.W1**2       # (5-37) to (5-39)
        dp = s.m*s.r2*cu/(s.Z*(s.r1m + s.r2)/2*(s.b1 + s.b2)/2*s.L); mc = s.Z*s.clearance*s.L*0.816*math.sqrt(2*dp*rho2)    # (4-17) to (4-19)
        Tm = s.T1r + ((s.om*(s.r1m + s.r2)/2)**2 - s.U1**2)/(2*s.cp); Wq = math.sqrt((s.gam - 1)*s.cp*Tm*2/(s.gam + 1))
        cr = 0.4*((s.M1 - s.M1*Wq/Wm)*Wm/s.W1)**2 if Wm > Wq else 0.                                 # (5-41), (5-42)
        tot = s.lead + fr + (dW/s.W1)**2/24 + hs + ((lam - 1)*Cm2/s.W1)**2 + mix + 2*mc*dp/(s.m*s.rho1*s.W1**2) + cr + (s.chi if choking else 0)
        L = tot*(s.p1r - s.p1)/s.p1r; p2r = s.p2i/(1 + L) if actual else s.p2i*(1 - L); p2 = p2r*(T2/s.T2r)**s.k
        B2 = fr*(s.p1r - s.p1)/(p2r - p2)*math.sqrt(s.W1*s.dH/(W2*s.b2)) + (0.3 + (s.b2/s.LB)**2)*s.AR**2*rho2*s.b2/(s.rho1*s.LB) + s.clearance/(2*s.b2)       # (4-12)
        return (p2/(s.R*T2)/rho2 - 1, lam*(1 - B2) - 1), dict(Cm2=Cm2, Cu2=cu, W2=W2, T2=T2, P2=p2, dsR=-math.log(p2r/s.p2i), sumOfCoefficients=tot)

    def solve(s, actual, choking=True):
        last = [0.75*s.p2i/(s.R*s.T2r), 1.15]

        def at(c):
            z = root(lambda x: s.exit(c, x[0], x[1], actual, choking)[0], last, tol=1e-12, options=dict(xtol=1e-14))
            assert max(map(abs, z.fun)) < 1e-10, (c, z.fun)
            q = s.exit(c, *z.x, actual, choking)[1]; q.update(rho2=float(z.x[0]), **{'lambda': float(z.x[1])}); q['mass'] = q['rho2']*c*s.A2/s.m; return q
        pk = minimize_scalar(lambda c: -at(c)['mass'], bounds=(0.3*s.U2, 0.8*s.U2), method='bounded', options=dict(xatol=1e-7)); r = dict(peak=-pk.fun, peakCm2=pk.x, root=-pk.fun >= 1)
        if r['root']:
            q = at(brentq(lambda c: at(c)['mass'] - 1, 0.25*s.U2, pk.x, xtol=1e-12)); I = q['Cu2']/s.U2 + s.I_par; T02 = s.T01 + I*s.U2**2/s.cp
            PR = q['P2']/s.P01*(T02/(T02 - (q['Cm2']**2 + q['Cu2']**2)/(2*s.cp)))**s.k; r.update(q, I=I, T02=T02, PR=PR, eta_p=math.log(PR)/(s.k*math.log(T02/s.T01)))   # p. 80-81, (5-43)
        return r


if __name__ == '__main__':
    D = read(sys.argv[1]); worst = 0.; nr = 0
    print('Independent solution against impellerAnalysis.m. Largest relative difference over all results of a case.')
    for n, d in D.items():
        s = Blade(d); line = '  %-8s capacity over need %.5f (%.0e)' % (n, s.ratio, abs(s.ratio/d['ratio'] - 1))
        if s.ratio <= 1:
            assert d['entropy.root'] == 0 and math.isnan(d['entropy.peak']); print(line + '   throat too small, exit not evaluated in either'); continue
        for tag, act, ch in (('entropy.', 0, 1), ('actual.', 1, 1), ('n_entropy.', 0, 0), ('n_actual.', 1, 0)):
            r = s.solve(act, ch); assert r['root'] == bool(d[tag + 'root']), (n, tag)
            e = max([abs(r[a]/d[tag + a] - 1) for a in r if a not in ('root', 'mass', 'peakCm2')]); worst = max(worst, e); nr += r['root']
            line += ' | %s %s %.0e' % (tag[:-1], 'PR %.5f' % r['PR'] if r['root'] else 'no root, peak %.5f' % r['peak'], e)
        print(line)
    print('  roots %d, largest difference %.1e' % (nr, worst)); assert worst < 1e-8

    print('\nTHE OMITTED CURVATURE CORRECTION (5-26), p. 82: Cm,h1 = Cm1 (1 + kappa b1/2), Cm,s1 = Cm1 (1 - kappa b1/2), kappa = -d(alpha_C)/dm, (3-19), p. 41')
    print('  Curvature of the mean streamline at the leading edge; entropy-preserving reading, choking loss included. In brackets: uniform Cm1, as in the analysis')
    for n, d in D.items():
        a = Blade(d); k = -d['kappa_mean']; b = Blade(d, k); i = lambda B, f, r, q: math.degrees(q + math.atan(r*B.om/(B.Cm1*(1 + f*k*b.b1/2))))
        t = '  %-8s kappa %+6.2f 1/m (hub contour %+.1f, shroud contour %+.1f); Cm hub %+.1f %%, shroud %+.1f %%; incidence hub %+.2f (%+.2f), shroud %+.2f (%+.2f) deg; shock, incidence, diffusion %.4f (%.4f)' % (
            n, k, -d['kappa_hub'], -d['kappa_shroud'], 50*k*b.b1, -50*k*b.b1, i(b, 1, b.r1h, d['beta1h']), i(b, 0, b.r1h, d['beta1h']), i(b, -1, b.r1s, d['beta1s']), i(b, 0, b.r1s, d['beta1s']), b.lead, a.lead)
        if a.ratio > 1:
            u, v = a.solve(0), b.solve(0); assert u['root'] == v['root']
            t += '; ' + ('PR %.4f (%.4f), %+.2f %%' % (v['PR'], u['PR'], 100*(v['PR']/u['PR'] - 1)) if u['root'] else 'no root with or without it') + '; peak %.5f (%.5f); W1s/Wth %.3f (%.3f)' % (v['peak'], u['peak'], b.Wx[2]/b.Wth, a.Wx[2]/a.Wth)
        print(t)
    w = max(abs(d['kappa_shroud'])*(d['r1s'] - d['r1h'])/2 for d in D.values()); print('  With the curvature of the shroud contour alone the factor kappa b1/2 reaches %.2f: Cm at the shroud would be negative. The contours give no usable local value.' % w)
