"""Sprint 2A, second part: inlet continuity on the generated blade, blade count, incidence averaging, correction factor, stations.

    python3 investigation/inletStations.py designs1.json check.json mapDir

designs1.json, check.json: dumpDesigns.m (reference case and check points). mapDir: map_Z11 ... Z16, ZNaN and scan62_*.json of
feasibilityMap.m. Nothing of the package is changed. Everything printed here is a number computed on finished designs [N].
docs/17_Inlet_Blade_Count_and_Stations.md explains it. A: Aungier (2000), read from a scanned text layer. S: Schiff (2013)."""
import copy, csv, glob, json, math, os, sys
import numpy as np
from scipy import optimize
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from impeller1d import Impeller, Passage, lossBudget

deg = math.pi/180
GL = np.polynomial.legendre.leggauss(60)


# ------------------------------------------------------------------------------------------------ gas and annulus
def rhoOf(c2, T0, P0, R=287.0, g=1.4, cp=1004.5):
    return P0/(R*T0)*(1 - c2/(2*cp*T0))**(1/(g - 1))


def solveCm(m, A, Cu, T0, P0, R, g, cp):
    """Subsonic meridional velocity that passes m through the net area A with swirl Cu: rho(C) Cm A = m, uniform state."""
    f = lambda c: rhoOf(c*c + Cu*Cu, T0, P0, R, g, cp)*c*A - m
    a = math.sqrt(2*(g - 1)/(g + 1)*cp*T0)                                    # above the axial choking velocity without swirl
    top = optimize.minimize_scalar(lambda c: -f(c), bounds=(1, a*1.2), method='bounded').x
    return optimize.brentq(f, 1, top) if f(top) > 0 else float('nan')


def netAnnulus(rh, rs, Z, th, ts, beta, pw=0):
    """[P] S (3.56), p. 32: annulus less blade metal, integral of 2 pi r - Z t/cos(beta) over the span. pw=1: first moment."""
    x, w = GL; f = 0.5*(x + 1); r = rh + f*(rs - rh); t = th + f*(ts - th)
    return float(0.5*(rs - rh)*np.sum(w*(2*math.pi*r - Z*t/np.cos(beta(f)))*r**pw))


def betaGenerated(q):
    """[D] docs/12: tangent of the ruled surface at the leading edge, from the hub and shroud angles and meridional speeds s'."""
    h, s = q['sPrime']; a, b = math.tan(q['beta1h']), math.tan(q['beta1s'])
    return lambda f: np.arctan(((1 - f)*h*a + f*s*b)/((1 - f)*h + f*s))


def halving(rh, rs, Z, th, ts, beta, metal=True):
    A = lambda r1: netPart(rh, rs, r1, Z if metal else 0, th, ts, beta)
    return optimize.brentq(lambda r1: A(r1) - 0.5*A(rs), rh, rs)


def netPart(rh, rs, r1, Z, th, ts, beta):
    x, w = GL; r = 0.5*(r1 - rh)*x + 0.5*(r1 + rh); f = (r - rh)/(rs - rh); t = th + f*(ts - th)
    return float(0.5*(r1 - rh)*np.sum(w*(2*math.pi*r - Z*t/np.cos(beta(f)))))


# ------------------------------------------------------------------------------------------------ 1 continuity
def generatedState(p):
    """This impeller with the velocity that its GENERATED leading edge passes: fixed geometry, same duty, uniform Cm. Copy."""
    b = lambda f: np.array([float(p.beta_le(p.rh + u*(p.rs - p.rh))) for u in np.atleast_1d(f)])
    A = netAnnulus(p.rh, p.rs, p.Z, p.tH[0], p.tS[0], b)
    q = copy.copy(p); q.__dict__.pop('_throat', None)
    q.Cm1 = solveCm(p.m, A, p.Cu1, p.T01, p.P01, p.R, p.g, p.cp)
    q.T1 = p.T01 - (q.Cm1**2 + p.Cu1**2)/(2*p.cp); q.rho1 = p.P01/(p.R*p.T01)*(q.T1/p.T01)**(1/(p.g - 1))
    q.a1 = math.sqrt(p.g*p.R*q.T1); q.p1 = q.rho1*p.R*q.T1; q.Anet = A
    return q


def points(B, p):
    """entropy rise ds/R as points of the stage's polytropic efficiency, as in docs/15: ds/(cp ln tau), tau of the finished design"""
    return 100*np.asarray(B)/(p.k*math.log(p.d['stage']['tau']))


def continuity(D, M):
    print('1 INLET CONTINUITY ON THE GENERATED BLADE\n  flow area the sizing used against the net annulus of the generated blade; then Cm1 solved on the latter')
    print('  %-14s %9s %9s %8s | %8s %8s %7s | %7s %7s | %8s %8s | %8s %8s | %7s %7s | %6s %6s' % ('design', 'A size', 'A gen mm2', '%', 'Cm1', 'Cm1 gen', '%', 'M1s', 'gen', 'i mean', 'gen', 'W1s/Wth', 'gen', 'loss', 'gen', 'ratio', 'gen'))
    for k, p in D.items():
        q = generatedState(p); A = p.m/(p.rho1*p.Cm1); b = float(p.beta_le(p.rm)); B, C = lossBudget(p), lossBudget(q); sg = lambda x: x['W1sAstar'] if x['choked'] else x['W1sWth']
        if B['choked']: k += ' *'
        print('  %-14s %9.2f %9.2f %+8.3f | %8.3f %8.3f %+7.3f | %7.4f %7.4f | %+8.3f %+8.3f | %8.4f %8.4f | %7.3f %7.3f | %.5f %.5f' % (
            k, 1e6*A, 1e6*q.Anet, 100*(q.Anet/A - 1), p.Cm1, q.Cm1, 100*(q.Cm1/p.Cm1 - 1), p.flow(p.rs)['M'], q.flow(p.rs)['M'],
            (b - p.flow(p.rm)['alpha'])/deg, (b - q.flow(p.rm)['alpha'])/deg, sg(B), sg(C), points(B['total'], p), points(C['total'], p),
            p._throat.capacity('generated')['ratio'], q._throat.capacity('generated')['ratio']))
    print('  * throat too small: no subsonic throat velocity, no stall ratio. The column holds W1s/a* and the loss uses a*: DIAGNOSTIC only.')
    print('  two areas at one station: A_m = integral 2 pi r - Z t/cos(beta), with Cm in continuity; A_LE = integral 2 pi r cos(beta) - Z t, normal to the blade, in the contraction ratio (5-31)')
    for k, p in D.items():
        q = generatedState(p); a = p._throat.edgeArea('generated'); g = halving(p.rh, p.rs, p.Z, p.tH[0], p.tS[0], lambda f: np.array([float(p.beta_le(p.rh + u*(p.rs - p.rh))) for u in np.atleast_1d(f)]))
        v = lambda s, r: float(s.beta_le(r) - s.flow(r)['alpha'])/deg; z = lambda r: float(p.beta_req(r) - p.flow(r)['alpha'])/deg
        print('    %-14s A_m %8.2f, A_LE %8.2f mm2; mean radius used %.3f mm, half of A_m at %.3f mm; incidence hub/mean/shroud: requested %+.3f %+.3f %+.3f, generated %+.3f %+.3f %+.3f, with the corrected velocity %+.3f %+.3f %+.3f' % (
            k, 1e6*q.Anet, 1e6*a, 1e3*p.rm, 1e3*g, *[z(r) for r in (p.rh, p.rm, p.rs)], *[v(p, r) for r in (p.rh, p.rm, p.rs)], *[v(q, r) for r in (p.rh, p.rm, p.rs)]))
    print('  over all map points with a fixed or free count (%d):' % len(M))
    for nm, f in (('net area, %', lambda q: 100*(q['A1_gen']/q['A1_need'] - 1)), ('Cm1, %', lambda q: 100*(q['Cm1g']/q['Cm1'] - 1)), ('W1 shroud, %', lambda q: 100*(q['W1sg']/q['W1s'] - 1)),
                  ('mean incidence, deg', lambda q: q['di']), ('shroud Mach number', lambda q: q['Msg'] - q['Ms'])):
        v = np.array([f(q) for q in M]); print('    change of %-20s %+8.4f to %+8.4f, median %+8.4f' % (nm, v.min(), v.max(), np.median(v)))


# ------------------------------------------------------------------------------------------------ 2 averaging
def averaging(D):
    print('\n2 INCIDENCE LOSS: WHICH RADIUS, WHICH ANGLE, WHICH WEIGHTS\n  first term of A (5-27), 0.4 (W1 - Cm1/cos beta)^2, J/kg; velocities between the blades')
    for k, p0 in D.items():
        for state, p in (('sizing Cm1', p0), ('generated Cm1', generatedState(p0))):
            bg = lambda f: np.array([float(p.beta_le(p.rh + u*(p.rs - p.rh))) for u in np.atleast_1d(f)])
            br = lambda f: p.beta_req(p.rh + np.atleast_1d(f)*(p.rs - p.rh))
            R = {'RMS = half the open annulus': p.rrms, 'half the net annulus, sizing law': halving(p.rh, p.rs, p.Z, p.tH[0], p.tS[0], br),
                 'half the net annulus, generated': halving(p.rh, p.rs, p.Z, p.tH[0], p.tS[0], bg), 'arithmetic': 0.5*(p.rh + p.rs)}
            x, w = GL; f = 0.5*(x + 1); r = p.rh + f*(p.rs - p.rh); be = bg(f); t = p.tH[0] + f*(p.tS[0] - p.tH[0]); dA = 2*math.pi*r - p.Z*t/np.cos(be)
            out = {}
            for metal in (False, True):
                h = lambda r, b: float(p.aungier(r, b, metal=metal)); hh, hs = h(p.rh, float(p.beta_le(p.rh))), h(p.rs, float(p.beta_le(p.rs)))
                e = np.array([h(a, b) for a, b in zip(r, be)]); I = float(np.sum(w*e*dA)/np.sum(w*dA))
                out[metal] = (hh, hs, I, [(n, a, float(p.beta_le(a) - p.flow(a)['alpha'])/deg, h(a, float(p.beta_le(a)))) for n, a in R.items()])
            print('  %s, %s: hub %.1f, shroud %.1f; with the metal term %.0f, %.0f' % (k, state, out[False][0], out[False][1], out[True][0], out[True][1]))
            print('    %-34s %8s %8s | %8s %9s %8s | %9s %9s %8s' % ('mean radius', 'r mm', 'i deg', 'mean', '1:10:1', 'points', '+ metal', '1:10:1', 'points'))
            i3 = [float(p.beta_le(a) - p.flow(a)['alpha'])/deg for a in (p.rh, p.rrms, p.rs)]; ie = (be - p.flow(r)['alpha'])/deg
            print('    incidence, deg: hub %+.3f, RMS %+.3f, shroud %+.3f; weighted 1:10:1 %+.3f; integral over the net annulus %+.3f' % (*i3, (i3[0] + 10*i3[1] + i3[2])/12, float(np.sum(w*ie*dA)/np.sum(w*dA))))
            for a, b in zip(out[False][3], out[True][3]):
                u, v = (out[False][0] + 10*a[3] + out[False][1])/12, (out[True][0] + 10*b[3] + out[True][1])/12
                print('    %-34s %8.3f %+8.3f | %8.1f %9.2f %8.3f | %9.1f %9.2f %8.3f' % (a[0], 1e3*a[1], a[2], a[3], u, pts(u, p), b[3], v, pts(v, p)))
            print('    %-34s %8s %8s | %8s %9.2f %8.3f | %9s %9.2f %8.3f' % ('integral over the net annulus', '', '', '', out[False][2], pts(out[False][2], p), '', out[True][2], pts(out[True][2], p)))


def pts(h, p):
    """head loss at the inlet in points of polytropic efficiency: coefficient -> (p01' - p1) -> entropy at the inlet state"""
    W = float(p.flow(p.rm)['W']); T = p.T1 + W*W/(2*p.cp); P = p.p1*(T/p.T1)**p.k
    return float(points(-math.log(1 - h/(W*W/2)*(P - p.p1)/P), p))


def normalisation(D):
    print('\n2b THE SAME LOSS, FOUR WAYS TO AVERAGE AND NORMALISE. q = W1^2/2; <> = 1:10:1 over hub, mean, shroud\n   J/kg are equivalent energies. Points: entropy at the inlet state')
    for k, p in D.items():
        rows = []
        for nm, rm, way in (('<h>, RMS radius', p.rrms, 'h'), ('<h>, mean radius of the package', p.rm, 'h'), ('q_mean <h/q>, mean radius of the package', p.rm, 'c')):
            R = (p.rh, rm, p.rs); q = [float(p.flow(r)['W'])**2/2 for r in R]; v = []
            for metal in (False, True):
                h = [float(p.aungier(r, float(p.beta_le(r)), metal=metal)) for r in R]; v.append(p.weigh(*h) if way == 'h' else p.weigh(*[a/b for a, b in zip(h, q)])*q[1])
            rows.append((nm, *v))
        # mass average of the entropy that each stream tube loses with its own velocity pressure
        x, w = GL; r = p.rh + 0.5*(x + 1)*(p.rs - p.rh); be = np.array([float(p.beta_le(a)) for a in r]); t = p.tH[0] + p.span(r)*(p.tS[0] - p.tH[0]); dA = w*(2*math.pi*r - p.Z*t/np.cos(be)); s = []
        for metal in (False, True):
            W = p.flow(r)['W']; om = np.array([float(p.aungier(a, b, metal=metal)) for a, b in zip(r, be)])/(W*W/2); T = p.T1 + W*W/(2*p.cp); P = p.p1*(T/p.T1)**p.k
            s.append(float(points(np.sum(-np.log(1 - om*(P - p.p1)/P)*dA)/np.sum(dA), p)))
        print('   %s' % k)
        for nm, u, v in rows: print('     %-44s without metal %9.2f, with %9.2f, metal alone %9.2f J/kg | points %.3f, %.3f' % (nm, u, v, v - u, pts(u, p), pts(v, p)))
        print('     %-44s %*s | points %.3f, %.3f' % ('entropy of each stream tube, mass average', 66, '', *s))


# ------------------------------------------------------------------------------------------------ 3 correction factor
def factor(D):
    print('\n3 THE CORRECTION FACTOR, A (5-24), (5-25)\n  coefficient sum of the design; entropy rise in points of polytropic efficiency')
    print('  %-14s %7s %8s %8s | %9s %9s %11s %8s | %8s %8s %8s %9s' % ('design', 'sum w', 'Tt2/Tt1', 'fc ideal', 'at inlet', 'fc ideal', 'fc actual', 'fc = 1', '(32) T', '(32) p', 'fc 1995', '1995 (33)'))
    for k, p in D.items():
        B = lossBudget(p); w = sum(B['w'].values()); P1, P2, T1, T2 = B['p01r'], B['p02i'], B['T01r'], B['T02r']; dp = w*(P1 - p.p1)
        s0 = -math.log(1 - dp/P1)                                             # the loss at the inlet: p01' falls by dp, T01' stays
        s1 = -math.log(1 - (T2/T1)**p.k*dp/P2)                                # (5-25) with the ideal discharge state
        s2 = math.log(1 + dp/P1)                                              # (5-25) with the actual state, p02' = p02id' - p02'/p01' dp
        s3 = -math.log(1 - dp/P2)
        a, b = 2*T2/(T1 + T2), 2*(P1 - p.p1)/(p.rho1*B['W1']**2)              # Aungier (1995b) eq (32), p. 363
        dh = p.U2*p.d['outer']['Cu2'] - p.om*p.rm*p.Cu1; T02 = p.T01 + dh/p.cp
        s5 = p.k*math.log(T02/(T02 - a*b*w*B['W1']**2/2/p.cp))                # his (33): work less fc times the head loss, isentropic
        print('  %-14s %7.4f %8.4f %8.4f | %9.4f %9.4f %11.4f %8.4f | %8.4f %8.4f %8.4f %9.4f' % (k, w, T2/T1, (T2/T1)**p.k, *[float(points(s, p)) for s in (s0, s1, s2, s3)], a, b, a*b, float(points(s5, p))))


def factorLimits(D):
    p = D['62/8']; B = lossBudget(p); P1, P2, T1, T2 = B['p01r'], B['p02i'], B['T01r'], B['T02r']; f = (T2/T1)**p.k
    print('  zero-loss limit and entropy residual, 62/8: loss coefficient, entropy at the inlet ds/R, residual with the ideal and with the actual discharge state')
    for w in (0., 1e-6, 1e-3, 1e-2, .1, sum(B['w'].values()), .5):
        dp = w*(P1 - p.p1); a = -math.log1p(-dp/P1); print('    %8.6f  %.6e  %+.1e  %+.3e  (second order: %+.3e)' % (w, a, -math.log1p(-f*dp/P2) - a, math.log1p(dp/P1) - a, -(dp/P1)**2))


def oneGeometry(D):
    print('  choking loss (5-32) at 62/8 with one throat calculation per budget:')
    p = D['62/8']; B = lossBudget(p); th = p.d['throat']; x = p._throat.edgeArea('generated')/th['A_th']; r2 = min(math.sqrt(x), 1 - (x - 1)**2)*th['A_th']/th['Astar']
    w = sum(B['w'].values()); fc, P1, P2 = B['fc'], B['p01r'], B['p02i']
    for nm, r in (('own spline throat', p._throat.capacity('generated')['ratio']), ('throat of the package', r2)):
        X = 11 - 10*r; c = 0.5*(0.05*X + X**7) if X > 0 else 0; g = lambda w: -math.log(1 - fc*(P1 - p.p1)*w/P2); print('    %-24s capacity over need %.5f, X %.5f, choking loss %.3f points' % (nm, r, X, float(points(g(w + c) - g(w), p))))
    print('  limits of the choking argument: need over capacity a = A*/(Cr Ath). A (5-32): X = 11 - 10/a. Aungier (1995b) (21) and Kovar (2021) (20), as printed: X = 10 (1.1 - a)')
    for a in (0.5, 10/11, 1.0, 1.1, 2.0): print('    a %.3f: X %+.3f against %+.3f' % (a, 11 - 10/a, 10*(1.1 - a)))


# ------------------------------------------------------------------------------------------------ 4 stations
def stations(D):
    print('\n4 THE INLET STATE, LOSS BY LOSS: between the leading edges (net annulus of the generated blade) against ahead of them (open annulus)')
    print('  points of polytropic efficiency. norm: (p01\' - p1)/W1^2, the only way the inlet state enters the losses made further downstream')
    for k, p0 in D.items():
        p = generatedState(p0); B, C = lossBudget(p), lossBudget(p, ahead=True); q = C['state']
        n = [(b['p01r'] - s.p1)/b['W1']**2 for b, s in ((B, p), (C, q))]
        print('  %s: Cm1 %.2f / %.2f, M1 shroud %.4f / %.4f, mean %.4f / %.4f, W1 %.2f / %.2f, norm %+.2f %%' % (k, p.Cm1, q.Cm1, p.flow(p.rs)['M'], q.flow(p.rs)['M'], p.flow(p.rm)['M'], q.flow(p.rm)['M'], B['W1'], C['W1'], 100*(n[1]/n[0] - 1)))
        part = lambda s, metal: s.weigh(*[float(s.aungier(x, float(s.beta_le(x)), metal=metal)/(s.flow(x)['W']**2/2)) for x in (s.rh, s.rm, s.rs)])
        z = [(part(s, False)/b['w']['incidence'], b) for s, b in ((p, B), (q, C))]
        print('    of the incidence row: velocity term %.4f / %.4f, metal term %.4f / %.4f' % (*[points(b['ds']['incidence']*c, p) for c, b in z], *[points(b['ds']['incidence']*(1 - c), p) for c, b in z]))
        for a in B['ds']:
            u, v = float(points(B['ds'][a], p)), float(points(C['ds'][a], p)); print('    %-20s %8.4f %8.4f %+8.4f' % (a, u, v, v - u))
        print('    %-20s %8.4f %8.4f %+8.4f;  W1s/Wth %.4f / %.4f' % ('sum', points(B['total'], p), points(C['total'], p), points(C['total'] - B['total'], p), B['W1sWth'], C['W1sWth']) + ('   DIAGNOSTIC: throat too small, sonic throat velocity' if B['choked'] else ''))
        only = copy.copy(p); w = dict(B['w']); w['normal shock'] = C['w']['normal shock']*(C['p01r'] - q.p1)/(B['p01r'] - p.p1)
        dp = sum(w.values())*(B['p01r'] - p.p1); print('    only the shock taken ahead: %.4f points in all' % points(-math.log(1 - dp/B['p01r']), p))


# ------------------------------------------------------------------------------------------------ 5 blade count
def readMaps(folder):
    M = []
    for f in sorted(glob.glob(os.path.join(folder, 'map_Z*.json'))) + sorted(glob.glob(os.path.join(folder, 'scan62_Z*.json'))):
        tag = os.path.basename(f)[:-5]
        for q in json.load(open(f)):
            q['set'] = tag
            for a in ('W1s', 'BL', 'ratioGen'): assert q['converged'] in (0, 1) and (q['converged'] == 0 or np.isfinite(q[a])), (f, q)
            if q['converged']:
                b = betaGenerated(q); A = netAnnulus(q['r1h'], q['r1s'], q['Z'], q['t_hub'], q['t_shr'], b); q['A1_check'] = A/q['A1_gen'] - 1
                m = q['rho1']*q['Cm1']*q['A1_need']; g, R = 1.4, 287.0
                q['m'] = m; q['Cm1g'] = solveCm(m, q['A1_gen'], q['Cu1'], DUTY['T01'], DUTY['P01'], DUTY['R'], DUTY['gamma'], DUTY['cp'])
                w = lambda r: DUTY['om']*r - q['Cu1']; a = lambda c: math.sqrt(DUTY['gamma']*DUTY['R']*(DUTY['T01'] - (c*c + q['Cu1']**2)/(2*DUTY['cp'])))
                q['W1sg'] = math.hypot(q['Cm1g'], w(q['r1s'])); q['Msg'] = q['W1sg']/a(q['Cm1g'])
                q['di'] = (math.atan(w(q['r1m'])/q['Cm1g']) - math.atan(w(q['r1m'])/q['Cm1']))/deg
                q['i_meang'] = q['i_mean'] + q['di']; q['stall_geng'] = q['stall_gen']*q['W1sg']/q['W1s'] if q['stall_gen'] is not None else float('nan')
                q['pass_flow'] = q['ratioGen'] >= 1; q['pass_BL'] = q['BL'] <= 0.9; q['pass_Deq'] = q['Deq'] <= 2; q['pass_stall'] = q['stall_geng'] == q['stall_geng'] and q['stall_geng'] < 1.75
                q['pass_dH'] = q['W2']/q['W1'] >= 0.65; q['W2W1'] = q['W2']/q['W1']
                # 30 December 2026: loading and diffusion with the velocity that the generated blade passes; work, length, exit state and dW kept
                q['r1m_gen'] = halving(q['r1h'], q['r1s'], q['Z'], q['t_hub'], q['t_shr'], b); q['W1g'] = math.hypot(q['Cm1g'], w(q['r1m'])); q['W1gg'] = math.hypot(q['Cm1g'], w(q['r1m_gen']))
                q['BLg'] = q['BL']*(q['W1'] + q['W2'])/(q['W1g'] + q['W2']); q['BLgg'] = q['BL']*(q['W1'] + q['W2'])/(q['W1gg'] + q['W2'])
                q['Deqg'] = q['Deq'] + (q['W1g'] - q['W1'])/(2*q['W2']); q['W2W1g'] = q['W2']/q['W1g']
                q['stall'] = 'unavailable' if q['stall_geng'] != q['stall_geng'] else 'pass' if q['stall_geng'] < 1.75 else 'fail'; assert (q['stall'] == 'unavailable') == (q['ratioGen'] < 1), q
                q['pass_rest'] = q['pass_flow'] and q['pass_Deq'] and q['pass_stall'] and q['pass_dH'] and bool(q['rakeOK']); q['pass_all'] = q['pass_rest'] and q['pass_BL']
            M.append(q)
    return M


def counts(M):
    print('\n5 FEASIBILITY FOR FIXED BLADE COUNTS\n  80 points each, 46 to 64 deg by 0 to 14 deg. flow: Cr A_th >= A*, generated contraction ratio, A (5-31). BL = 2 dW/(W1+W2) <= 0.9, A (6-22), p. 121.')
    print('  Deq <= 2, A (4-41), p. 66-67. stall: W1s/Wth < 1.75, A (5-29), p. 82, with Cm1 of the generated blade. W2/W1 >= 0.65, A p. 153. rake: the package found a balance.')
    print('  A p. 153 (7-60) prefers BL <= 0.8 and says that values above 1.0 should be avoided; he wants D_eq near 1.6 to 1.7 at design.')
    print('  %-9s %5s %5s | %5s %5s %5s %5s %5s %5s | %5s | %6s %6s | %-8s | largest ratio among all / among BL <= 0.9' % ('count', 'n', 'conv', 'flow', 'BL', 'Deq', 'stall', 'W2/W1', 'rake', 'all', 'BL<=.8', 'BL<=1', 'r >= 1.1'))
    for tag in sorted({q['set'] for q in M if q['set'].startswith('map')}, key=lambda s: (s.endswith('NaN'), s)):
        P = [q for q in M if q['set'] == tag]; Q = [q for q in P if q['converged']]; n = lambda a: sum(bool(q[a]) for q in Q)
        ok = [q for q in Q if q['pass_BL']]; best = max(Q, key=lambda q: q['ratioGen']); b2 = max(ok, key=lambda q: q['ratioGen']) if ok else None
        s = lambda q: '%.4f at %g/%g' % (q['ratioGen'], q['alpha1p'], q['i_req']) if q else 'none'
        print('  %-9s %5d %5d | %5d %5d %5d %5d %5d %5d | %5d | %6d %6d | %-8d | %s / %s' % (tag[5:].replace('NaN', 'free'), len(P), len(Q), n('pass_flow'), n('pass_BL'), n('pass_Deq'), n('pass_stall'), n('pass_dH'), n('rakeOK'), n('pass_all'), sum(q['pass_rest'] and q['BL'] <= 0.8 for q in Q), sum(q['pass_rest'] and q['BL'] <= 1.0 for q in Q), sum(q['ratioGen'] >= 1.1 for q in Q), s(best), s(b2)))
        no = [q for q in Q if q['pass_flow'] and not q['pass_all']]
        if no: print('            capacity but not all limits: BL %d, stall %d, Deq %d, rake %d' % (sum(not q['pass_BL'] for q in no), sum(not q['pass_stall'] for q in no), sum(not q['pass_Deq'] for q in no), sum(not q['rakeOK'] for q in no)))
    for tag in ('map_Z12', 'map_Z13', 'map_Z14', 'map_Z15', 'map_Z16'):
        Q = [q for q in M if q['set'] == tag and q['converged'] and q['pass_all']]
        print('  %s feasible with BL <= 0.9: %s' % (tag[4:], ', '.join('%g/%g' % (q['alpha1p'], q['i_req']) for q in Q) or 'none'))
    Q = [q for q in M if q['set'].startswith('map') and q['converged']]
    print('  over all converged points: Deq %.3f to %.3f; W2/W1 %.3f to %.3f; BL %.3f to %.3f; M1 shroud %.3f to %.3f; PR %.4f to %.4f; largest difference of my net annulus from the package %.1e' % (
        min(q['Deq'] for q in Q), max(q['Deq'] for q in Q), min(q['W2W1'] for q in Q), max(q['W2W1'] for q in Q), min(q['BL'] for q in Q), max(q['BL'] for q in Q), min(q['Msg'] for q in Q), max(q['Msg'] for q in Q), min(q['PR'] for q in Q), max(q['PR'] for q in Q), max(abs(q['A1_check']) for q in Q)))
    # one blade more, same angles
    K = {(q['set'], q['alpha1p'], q['i_req']): q for q in Q}
    for z in (12, 13, 14, 15):
        v = [(K['map_Z%d' % (z+1), a, i]['ratioGen']/K['map_Z%d' % z, a, i]['ratioGen'] - 1)*100 for a in range(46, 66, 2) for i in range(0, 16, 2) if ('map_Z%d' % z, a, i) in K and ('map_Z%d' % (z+1), a, i) in K]
        u = [K['map_Z%d' % (z+1), a, i]['BL']/K['map_Z%d' % z, a, i]['BL'] - 1 for a in range(46, 66, 2) for i in range(0, 16, 2) if ('map_Z%d' % z, a, i) in K and ('map_Z%d' % (z+1), a, i) in K]
        print('  %d to %d blades: capacity ratio %+.2f to %+.2f %%, BL %+.1f to %+.1f %%' % (z, z+1, min(v), max(v), 100*min(u), 100*max(u)))


def ceilings(M):
    print('\n5b LOADING CEILING AND LOADING DEFINITION. Points of 80 that meet every other limit')
    S = lambda z: [q for q in M if q['set'] == 'map_Z%d' % z and q['converged']]
    print('  %-10s %-46s %s' % ('ceiling', 'velocity in BL = 2 dW/(W1 + W2)', ' '.join('%5d' % z for z in range(11, 17))))
    for b in (.8, .9, 1.):
        for nm, a in (('sizing', 'BL'), ('generated blade', 'BLg'), ('generated blade, its own mean radius', 'BLgg')): print('  %-10.2f %-46s %s' % (b, nm, ' '.join('%5d' % sum(q['pass_rest'] and q[a] <= b for q in S(z)) for z in range(11, 17))))
    print('  with capacity 1.1 or more, ceiling 0.90: %s' % ', '.join('%d blades %g/%g: capacity %.5f, W1s/Wth %.4f' % (q['Z'], q['alpha1p'], q['i_req'], q['ratioGen'], q['stall_geng']) for z in range(11, 17) for q in S(z) if q['pass_all'] and q['ratioGen'] >= 1.1))
    print('  smallest count that keeps the ceiling, points that then meet every limit (a sweep over 11 to 16 blades, no design run):')
    for b in (.8, .9, 1.):
        for nm, a in (('sizing', 'BL'), ('generated blade', 'BLg')):
            n = 0; zz = []
            for i in range(80):
                c = [q for z in range(11, 17) for q in [S(z)[i]] if q[a] <= b]
                if c: zz.append(c[0]['Z']); n += c[0]['pass_rest']
            print('    %.2f, %-16s counts %s; %d of 80 points' % (b, nm, ', '.join('%d: %d' % (z, zz.count(z)) for z in sorted(set(zz))), n))
    print('  stall ratio: %s' % '; '.join('%d blades pass %d, fail %d, unavailable %d (throat too small)' % (z, *[sum(q['stall'] == s for q in S(z)) for s in ('pass', 'fail', 'unavailable')]) for z in range(11, 17)))
    Q = [q for q in M if q['converged']]; r = lambda f: (min(map(f, Q)), max(map(f, Q)))
    print('  change by the velocity of the generated blade, all %d points: BL %+.3f to %+.3f %%, D_eq %+.4f to %+.4f, W2/W1 %+.4f to %+.4f; its mean radius is %+.3f to %+.3f mm from the one used' % (len(Q), *r(lambda q: 100*(q['BLg']/q['BL'] - 1)), *r(lambda q: q['Deqg'] - q['Deq']), *r(lambda q: q['W2W1g'] - q['W2W1']), *r(lambda q: 1e3*(q['r1m_gen'] - q['r1m']))))
    x = [q for q in M if q['set'] == 'scan62_Z13']; x.sort(key=lambda q: q['i_req']); i = [q['i_req'] for q in x]
    for nm, a in (('sizing', 'BL'), ('generated blade', 'BLg'), ('generated blade, its own mean radius', 'BLgg')): print('  62 deg, 13 blades reach 0.90 at %.3f deg with the velocity of: %s' % (np.interp(.9, [q[a] for q in x], i), nm))


def scan(M):
    print('\n6 THE JUMP AT 62 DEG\n  %6s | %3s %7s %9s %9s | %9s %9s | %9s %9s' % ('i req', 'Z', 'BL', 'ratio gen', 'W1s/Wth', '13: BL', 'ratio', '14: BL', 'ratio'))
    K = {(q['set'][8:], round(q['i_req'], 3)): q for q in M if q['set'].startswith('scan62')}
    f = lambda v: float('nan') if v is None else v
    for i in sorted({k[1] for k in K}):
        a, b, c = K['NaN', i], K['13', i], K['14', i]
        print('  %6.2f | %3d %7.4f %9.5f %9.4f | %9.5f %9.5f | %9.5f %9.5f' % (i, a['Z'], a['BL'], a['ratioGen'], f(a['stall_geng']), b['BL'], b['ratioGen'], c['BL'], c['ratioGen']))
    x = np.array(sorted({k[1] for k in K})); b13 = np.array([K['13', i]['BL'] for i in x]); r13, r14 = (np.array([K[z, i]['ratioGen'] for i in x]) for z in ('13', '14'))
    j = np.interp(0.9, b13, x); print('  13 blades reach BL = 0.9 at i = %.3f deg; there the capacity ratio is %.5f with 13 and %.5f with 14 blades (%+.2f %%)' % (j, np.interp(j, x, r13), np.interp(j, x, r14), 100*(np.interp(j, x, r14)/np.interp(j, x, r13) - 1)))
    for n, r in (('13', r13), ('14', r14)):
        print('  %s blades: ratio = 1 at i = %s deg; largest step between neighbours %.5f' % (n, '%.3f' % np.interp(1, r, x) if r.min() < 1 < r.max() else 'outside 6 to 8', np.abs(np.diff(r)).max()))
    for a in ('A_th', 'Astar', 'x_gen', 'Cr_gen', 'r1s', 'beta_shroud', 'LB', 'b2', 'beta2'):
        u, v = K['13', 6.5][a], K['14', 6.5][a]; print('    at 6.5 deg, 13 to 14 blades: %-12s %12.6g %12.6g %+8.3f %%' % (a, u, v, 100*(v/u - 1)))


DUTY = {}
if __name__ == '__main__':
    A = json.load(open(sys.argv[1])); C = json.load(open(sys.argv[2])); ref = Impeller(A['M1_A'])
    DUTY.update(T01=ref.T01, P01=ref.P01, R=ref.R, gamma=ref.g, cp=ref.cp)
    D = {'case A, 80000': ref, 'reference': Impeller(C['P_54p2304_0']), '62/6': Impeller(C['P_62_6']), '62/8': Impeller(C['P_62_8']), '64/14': Impeller(C['P_64_14'])}
    DUTY['om'] = D['62/8'].om
    M = readMaps(sys.argv[3]); Q = [q for q in M if q['converged']]
    print('designs %s\nmap points %d, converged %d, stopped %d; speed %.2f rpm\n' % (', '.join('%s: %d blades' % (k, p.Z) for k, p in D.items()), len(M), len(Q), len(M) - len(Q), D['62/8'].N))
    continuity(D, Q); averaging({k: D[k] for k in ('case A, 80000', 'reference', '62/8')}); normalisation(D); factor(D); factorLimits(D); oneGeometry(D); stations({k: D[k] for k in ('reference', '62/8', '64/14')}); counts(M); ceilings(M); scan(M)
    if len(sys.argv) > 4:
        # angles in degrees, everything else SI; Cm1g, Msg, i_meang, stall_geng: with the velocity of the generated blade
        F = ['set', 'alpha1p', 'i_req', 'converged', 'Z', 'BL', 'Deq', 'PR', 'ratioGeo', 'ratioSiz', 'ratioGen', 'stall_gen', 'stall_geng', 'stall', 'BLg', 'Deqg', 'W2W1g', 'W1g', 'r1m_gen', 'Ms', 'Msg', 'Cm1', 'Cm1g', 'A1_need', 'A1_gen', 'i_hub', 'i_mean', 'i_meang', 'i_shroud',
             'beta1h', 'beta1s', 'r1s', 'r1m', 'A_th', 'Astar', 'Cr_gen', 'W1', 'W2', 'W2W1', 'LB', 'b2', 'beta2', 'rakeTE', 'rakeOK', 'pass_rest', 'pass_all', 'message']
        with open(sys.argv[4], 'w', newline='') as f:
            w = csv.writer(f, lineterminator='\n'); w.writerow(F)
            for q in M:
                q = dict(q, **{a: q[a]/deg for a in ('beta1h', 'beta1s') if a in q})
                w.writerow([('%.7g' % v if isinstance(v, float) else int(v) if isinstance(v, bool) else '' if v is None else v) for v in (q.get(a, '') for a in F)])
