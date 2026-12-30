"""What the exported BladeGen file means for the blade, checked outside MATLAB.

    python3 verification/exported_blade_check.py bladegen_evidence/impeller_after_21.rtzt bladegen_evidence/impeller_te_r2_surfaces.csv

The second file (blade cut at r2) is optional and only needed for part 8.

Reads the .rtzt file with its own reader (no code shared with readRtzt.m or exportBladeGen.m). The first and last layers are the
hub and shroud camber lines. From them it builds
  surface   X = (1-f) X_h + f X_s, the straight-line-element camber surface, Aungier (2000) eq (7-42), p. 145
  earlier   r, theta, z blended linearly in f, the export before 29 December 2026
and reports 1 the distance of the file's layers from the surface, 2 the throat area of each blade (smallest spacing of adjacent
blades, 21 layers, Casey & Robinson p. 355-356), 3 the error between layers if a program interpolates r, theta, z linearly between
neighbouring layers, 4 the corners of the blunt edges, 5 a rounded leading edge, 6 flanks ruled between hub and shroud, 7 the throat area
after interpolation between 5, 15 or 21 layers, 8 the constant-radius trailing edge, built here a second time from the camber end.
Numerical checks [N], no validation. numpy, scipy."""
import math, sys
import numpy as np
from scipy import optimize
from scipy.interpolate import CubicSpline


def read(fn):
    t = open(fn).read().split(); Z, ns, nl, flag = int(t[0]), int(t[1]), int(t[3]), t[4]
    assert ns == 0 and flag == 'N'
    k, F, L = 5, [], []
    for _ in range(nl):
        F.append(float(t[k])); n = int(t[k + 1]); k += 2; L.append(np.array(t[k:k + 4*n], float).reshape(n, 4)); k += 4*n
    assert k == len(t)
    return Z, np.array(F), np.array(L)


xyz = lambda C: np.stack([C[..., 0]*np.cos(C[..., 1]), C[..., 0]*np.sin(C[..., 1]), C[..., 2]], -1)


def normals(XH, XS, z, f):
    X = (1 - f)*XH + f*XS; S = np.gradient(X, z, axis=0, edge_order=2); T = np.cross(S, XS - XH)
    return X, S, T/np.linalg.norm(T, axis=1)[:, None]


def angle(X):
    """metal angle at the first point, three-point differences"""
    v = np.array([-3, 4, -1])@X[:3]/2; c = X[0, :2]/np.hypot(*X[0, :2])
    return math.degrees(math.atan2(c[0]*v[1] - c[1]*v[0], math.hypot(c@v[:2], v[2])))


def throat(sides, tangents, Z, z, blunt=True, zmax=0.6):
    """sides(k): two curves of layer k; the third is the blunt leading edge between them. Area from strips between the shortest lines."""
    d = 2*math.pi/Z; R = np.array([[math.cos(d), -math.sin(d), 0], [math.sin(d), math.cos(d), 0], [0, 0, 1]]); P, Q, E, W = [], [], [], []
    g = np.concatenate([np.linspace(0, .04, 41)[:-1], np.linspace(.04, zmax, 200)]); v = np.linspace(0, 1, 41)
    for k, S in enumerate(tangents):
        a, b = sides(k); s = CubicSpline(z, S); le = lambda u: (1 - u)*a(0.) + u*b(0.); best = None
        cs = [(a, zmax, g), (b, zmax, g)] + ([(le, 1., v)] if blunt else [])
        for i, (c0, m0, g0) in enumerate(cs):
            for j, (c1, m1, g1) in enumerate(cs):
                A0 = np.array([c0(x) for x in g0]); A1 = np.array([c1(x) for x in g1])@R.T; D = ((A0[:, None] - A1[None])**2).sum(2); q = np.unravel_index(D.argmin(), D.shape)
                r = optimize.minimize(lambda q: 1e6*float(np.sum((c0(q[0]) - R@c1(q[1]))**2)), [g0[q[0]], g1[q[1]]], bounds=[(0, m0), (0, m1)], method='L-BFGS-B', options=dict(ftol=1e-15, gtol=1e-10))
                x = r.x if r.fun*1e-6 <= D[q] else [g0[q[0]], g1[q[1]]]; e = float(np.linalg.norm(c0(x[0]) - R@c1(x[1])))
                if best is None or e < best[0] - 1e-12: best = (e, c0(x[0]), R@c1(x[1]), 0. if i == 2 else x[0], 0. if j == 2 else x[1])
        t0, t1 = s(best[3]), R@s(best[4]); m = t0/np.linalg.norm(t0) + t1/np.linalg.norm(t1); W.append(best[0]); P.append(best[1]); Q.append(best[2]); E.append(m/np.linalg.norm(m))
    P, Q, E = map(np.array, (P, Q, E)); V = .5*np.cross(Q[1:] - P[:-1], P[1:] - Q[:-1]); m = E[1:] + E[:-1]; m /= np.linalg.norm(m, axis=1)[:, None]
    return Z*float(np.abs((V*m).sum(1)).sum()), np.array(W)


def bladeThroat(X, t, F, Z, z, nose=0.):
    """camber layers X (layer, point, 3), thickness t normal to the camber surface; nose: axis ratio of an elliptical leading edge, 0 blunt"""
    dF = np.gradient(X, F, axis=0, edge_order=2); S = np.gradient(X, z, axis=1, edge_order=2)
    T = np.cross(S, dF); T /= np.linalg.norm(T, axis=2)[..., None]

    def sides(k):
        c, n, h, arc = CubicSpline(z, X[k]), CubicSpline(z, T[k]), CubicSpline(z, t[k]/2), np.linalg.norm(S[k, 0])
        def half(u):
            if not nose: return h(u)
            x = min(float(u)*arc/(nose*float(h(0.))), 1.); return h(u)*math.sqrt(max(1 - (1 - x)**2, 0))
        return (lambda u: c(u) + half(u)*n(u)), (lambda u: c(u) - half(u)*n(u))
    return throat(sides, S, Z, z, blunt=not nose)


Z, F, L = read(sys.argv[1]); H, G = L[0], L[-1]; z = np.linspace(0, 1, L.shape[1]); f21 = np.linspace(0, 1, 21); mm = 1e3
XH, XS = xyz(H), xyz(G); tk = lambda f: (1 - f)*H[:, 3] + f*G[:, 3]
ruled = lambda f: (1 - f)*XH + f*XS
early = lambda f: xyz((1 - f)*H[:, :3] + f*G[:, :3])
print('%s: %d blades, %d layers, %d points' % (sys.argv[1].replace('\\', '/').split('/')[-1], Z, len(F), len(z)))
e = max(np.linalg.norm(xyz(l) - ruled(k/(len(F) - 1)), axis=1).max() for k, l in enumerate(L))
print('\n1 layers of the file against the straight-line elements: largest distance %.1e mm' % (mm*e))
d = np.array([np.linalg.norm(early(f) - ruled(f), axis=1) for f in f21]); k = np.unravel_index(d.argmax(), d.shape); b = np.array([angle(early(f)) - angle(ruled(f)) for f in f21])
print('  the earlier blend: %.4f mm at span %.2f, zeta %.2f; leading-edge angle %.4f deg at span %.2f, %.4f deg at span 0.25' % (mm*d.max(), f21[k[0]], z[k[1]], abs(b).max(), f21[abs(b).argmax()], abs(b[5])))

A, w = bladeThroat(np.array([ruled(f) for f in f21]), np.array([tk(f) for f in f21]), f21, Z, z)
B, u = bladeThroat(np.array([early(f) for f in f21]), np.array([tk(f) for f in f21]), f21, Z, z)
print('\n2 throat area: %.2f mm2 with the exported blade, %.2f with the earlier one (%+.2f %%); spacing hub, middle, shroud %.4f %.4f %.4f against %.4f %.4f %.4f mm' % (A*1e6, B*1e6, 100*(B/A - 1), *(mm*w[[0, 10, 20]]), *(mm*u[[0, 10, 20]])))

print('\n3 linear interpolation of r, theta, z between neighbouring layers')
def cyl(X):
    r = np.hypot(X[:, 0], X[:, 1]); return np.stack([r, np.unwrap(np.arctan2(X[:, 1], X[:, 0])), X[:, 2]], 1)
for n in (2, 3, 5, 7, 9, 11, 15, 21):
    f = np.linspace(0, 1, n); C = [cyl(ruled(a)) for a in f]; e = b = 0
    for i in range(n - 1):
        for v in np.linspace(0, 1, 21):
            Y = xyz((1 - v)*C[i] + v*C[i + 1]); a = f[i] + v*(f[i + 1] - f[i]); e = max(e, np.linalg.norm(Y - ruled(a), axis=1).max()); b = max(b, abs(angle(Y) - angle(ruled(a))))
    print('  %2d layers: %.4f mm, leading-edge angle %.3f deg' % (n, mm*e, b))

print('\n4 corners of the blunt edges, thickness normal to the camber surface')
for nm, j in (('leading', 0), ('trailing', -1)):
    for f in (0., .5, 1.):
        X, S, T = normals(XH, XS, z, f); a, b = X[j] + tk(f)[j]/2*T[j], X[j] - tk(f)[j]/2*T[j]
        print('  %-8s span %.1f: r %.4f and %.4f (camber %.4f), z %.4f and %.4f (camber %.4f) mm' % (nm, f, *(mm*np.hypot(*v[:2]) for v in (a, b, X[j])), *(mm*v[2] for v in (a, b, X[j]))))

print('\n5 elliptical leading edge cut from the metal, chord unchanged')
for n in (1, 2, 4):
    C, w1 = bladeThroat(np.array([ruled(f) for f in f21]), np.array([tk(f) for f in f21]), f21, Z, z, nose=n)
    print('  %d:1  throat area %+.3f %%, smallest spacing changes by %+.4f to %+.4f mm' % (n, 100*(C/A - 1), mm*(w1 - w).min(), mm*(w1 - w).max()))

print('\n6 flanks ruled between hub and shroud (Aungier p. 146, Schiff p. 46) instead of thickness normal to the camber at every span')
_, _, TH = normals(XH, XS, z, 0.); _, _, TS = normals(XH, XS, z, 1.); q = [XH + s*H[:, 3:]/2*TH for s in (1, -1)]; p = [XS + s*G[:, 3:]/2*TS for s in (1, -1)]
for f in (.25, .5, .75):
    X, _, T = normals(XH, XS, z, f); a, b = ((1 - f)*q[i] + f*p[i] for i in (0, 1)); t = np.linalg.norm(a - b, axis=1)/tk(f)
    e = max(np.linalg.norm(a - X - tk(f)[:, None]/2*T, axis=1).max(), np.linalg.norm(b - X + tk(f)[:, None]/2*T, axis=1).max())
    print('  span %.2f: thickness %.4f of nominal at the leading edge, least %.4f at zeta %.2f; flank moves by up to %.4f mm' % (f, t[0], t.min(), z[t.argmin()], mm*e))
C, _ = throat(lambda k: tuple(CubicSpline(z, (1 - f21[k])*q[i] + f21[k]*p[i]) for i in (0, 1)), [normals(XH, XS, z, f)[1] for f in f21], Z, z)
print('  throat area %+.2f %%' % (100*(C/A - 1)))

print('\n7 throat area if a program interpolates between the layers of the file; reference: all 21 spans exact, %.3f mm2' % (A*1e6))
for n in (5, 15, 21):
    f = np.linspace(0, 1, n); C = np.array([cyl(ruled(a)) for a in f]); out = []
    for nm, g in (('linear', lambda a: np.array([[np.interp(a, f, C[:, i, j]) for j in range(3)] for i in range(len(z))])), ('cubic', None)):
        Y = [xyz(g(a)) for a in f21] if g else [xyz(v) for v in CubicSpline(f, C)(f21)]
        B, u = bladeThroat(np.array(Y), np.array([tk(a) for a in f21]), f21, Z, z); out.append((nm, 100*(B/A - 1), mm*abs(u - w).max(), mm*max(np.linalg.norm(y - ruled(a), axis=1).max() for y, a in zip(Y, f21))))
    print('  %2d layers: %s' % (n, '; '.join('%s in r, theta, z: area %+.4f %%, spacing within %.4f mm, camber within %.4f mm' % o for o in out)))

if len(sys.argv) > 2:
    import csv
    R = [q for q in csv.reader(open(sys.argv[2]))]; U = np.array([[float(q[0]), float(q[1]), q[2] == 'P', *map(float, q[3:7])] for q in R[1:]]); r2 = H[-1, 0]
    print('\n8 constant-radius trailing edge, r2 = %.4f mm. From the camber end alone: radial exit, blade angle and thickness constant beyond r2' % (mm*r2))
    dd = np.array([1, -4, 3])@xyz(H[-3:])/2; q0 = xyz(H[-1:])[0]; er = np.array([*q0[:2], 0])/r2; et = np.array([-er[1], er[0], 0]); b = math.atan2(dd@et, math.hypot(dd@er, dd[2])); t = H[-1, 3]
    s, c = math.sin(b), math.cos(b); fl = lambda R, sg: (lambda th: np.array([R*math.cos(th) - sg*t/2*(s*math.cos(th) + c*math.sin(th)), R*math.sin(th) - sg*t/2*(s*math.sin(th) - c*math.cos(th))]))(math.tan(b)*math.log(R/r2))
    e = [optimize.brentq(lambda R: np.hypot(*fl(R, sg)) - r2, r2 - 3e-3, r2 + 3e-3) for sg in (1, -1)]; th = sorted(math.atan2(*fl(R, sg)[::-1]) for R, sg in zip(e, (1, -1)))
    print('  blade angle at the exit %.4f deg; uncut corners %.4f and %.4f mm; camber beyond r2 for the short flank %.4f mm (first order t/2 tan %.4f mm)' % (math.degrees(b), *sorted(mm*np.hypot(*fl(r2, sg)) for sg in (1, -1)), mm*(max(e) - r2)/c, mm*t/2*abs(math.tan(b))))
    print('  metal on r2: %.4f mm; Aungier (7-48) t/cos(beta) %.4f mm; his (7-49) puts the ends at +-%.5f deg, exact %.5f and %.5f deg' % (mm*r2*(th[1] - th[0]), mm*t/c, math.degrees(t/c/2/r2), *map(math.degrees, th)))
    t0 = math.atan2(q0[1], q0[0]); worst = 0; rr = 0
    for k in np.unique(U[:, 0]):
        for side in (0, 1):
            v = U[(U[:, 0] == k) & (U[:, 2] == side)][-1]; rr = max(rr, abs(v[6] - r2)); a = math.atan2(v[4], v[3]) - t0; a = math.atan2(math.sin(a), math.cos(a)); worst = max(worst, min(abs(a - x) for x in th)*r2)
    print('  file %s: %d layers, both flanks end at r2 within %.1e mm, and within %.4f mm of the ends found here' % (sys.argv[2].replace(chr(92), '/').split('/')[-1], len(np.unique(U[:, 0])), mm*rr, mm*worst))
