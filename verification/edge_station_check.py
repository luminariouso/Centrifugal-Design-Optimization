#!/usr/bin/env python3
"""Axial station of the two trailing-edge corners, calculated apart from the MATLAB code.

    python3 verification/edge_station_check.py root/impeller_te_r2_extended.rtzt root/impeller_te_r2_profile.curve root/impeller_te_r2_rev_profile.curve

Reads only the extended camber (hub and shroud line, thickness) and builds the flanks as continuous surfaces: cubic splines over the
mean length of both lines, analytic tangents, normal S x B (Aungier 2000, (7-40) to (7-45), p. 145-146), offset t/2. The MATLAB code uses central
differences instead, so small differences between both are expected.
1 where the axial gap comes from, 2 the sections of revolution against a solution of its own, 3 four ways to a common station,
4 hub and shroud profiles against the contours, 5 straight chord between the corners.
Numerical checks [N], no validation. numpy, scipy."""
import math
import sys

import numpy as np
from scipy.interpolate import CubicSpline, PchipInterpolator
from scipy.optimize import brentq, fsolve, minimize


def meanline(fn):
    t = open(fn).read().split(); k, L = 5, []
    for _ in range(int(t[3])):
        n = int(t[k + 1]); k += 2; L.append(np.array(t[k:k + 4*n], float).reshape(n, 4)); k += 4*n
    return L


def profiles(fn):
    P = []
    for l in open(fn):
        if l.startswith('#'): P.append([]); continue
        q = l.split(); P[-1].append((np.array(q[:3], float), q[3] if len(q) > 3 else ''))
    out = []
    for p in P:
        m = [a[1] for a in p[:-1]]; X = np.array([a[0] for a in p[:-1]]); out.append((X[:m.index('te1') + 1], X[m.index('te2'):][::-1]))
    return out


L = meanline(sys.argv[1]); H, G = L[0], L[-1]; xyz = lambda C: np.stack([C[:, 0]*np.cos(C[:, 1]), C[:, 0]*np.sin(C[:, 1]), C[:, 2]], -1)
A, C = profiles(sys.argv[2]), profiles(sys.argv[3]); n = len(A); F = np.linspace(0, 1, n); um, mm = 1e6, 1e3
XH, XS = xyz(H), xyz(G); r2 = float(np.hypot(*A[0][0][-1][:2])); r2 = round(r2, 7)
iE = int(np.argmin(abs(H[:, 0] - r2))); d = (np.linalg.norm(np.diff(XH, axis=0), axis=1) + np.linalg.norm(np.diff(XS, axis=0), axis=1))/2
z = np.concatenate([[0], np.cumsum(d)]); z /= z[iE]                                        # mean length of hub and shroud line, 1 at the exit of the design
sH, sS, tH, tS = CubicSpline(z, XH), CubicSpline(z, XS), PchipInterpolator(z, H[:, 3]), PchipInterpolator(z, G[:, 3])
camber = lambda u, f, d=0: (1 - f)*sH(u, d) + f*sS(u, d)


def flank(u, f, s):
    T = np.cross(camber(u, f, 1), sS(u) - sH(u)); T /= np.linalg.norm(T)
    return camber(u, f) + s*((1 - f)*tH(u) + f*tS(u))/2*T, T


rz = lambda P: np.array([math.hypot(P[0], P[1]), P[2]])
print('reference: %d profiles, r2 %.4f mm, exit station %d of the camber' % (n, mm*r2, iE))
print('\n1 INDEPENDENT CUT of both flanks at constant span fraction. Axial position against the exit of the camber, um = contour + lean')
print('  the flank that lies upstream leaves the camber at a smaller radius, where the contour still has another z; lean: axial part of the offset t/2')
for f in F[[0, n//2, n - 1]]:
    zE = camber(1., f)[2]; o = []
    for s in (1, -1):
        u = brentq(lambda u: rz(flank(u, f, s)[0])[0] - r2, .9, z[-1]); P = flank(u, f, s)[0]; c = rz(camber(u, f)); o.append((mm*c[0], um*(P[2] - zE), um*(c[1] - zE), um*(P[2] - c[1])))
    print('  span %.2f: side 1 camber r %.4f mm: %+.3f = %+.3f %+.3f | side 2 camber r %.4f mm: %+.3f = %+.3f %+.3f | gap %.3f um; file %.3f' % (f, *o[0], *o[1], abs(o[0][1] - o[1][1]), um*abs(np.subtract(*[a[-1, 2] for a in A[int(round(f*(n - 1)))]]))))

e = a = 0
for k, f in enumerate(F):
    for X, s, u0 in zip(C[k], (1, -1), (.991, 1.009)):
        zE = camber(1., f)[2]; q = fsolve(lambda q: 1e6*(rz(flank(q[0], q[1], s)[0]) - [r2, zE]), [u0, f], xtol=1e-12); e = max(e, np.linalg.norm(flank(q[0], q[1], s)[0] - X[-1])); a = max(a, abs(q[1] - f))
gap = lambda P: max(abs(p[-1, 2] - q[-1, 2]) for p, q in P); rad = lambda P: max(abs(np.hypot(*x[-1, :2]) - r2) for p in P for x in p)
arc = lambda p, q: r2*abs(math.atan2(p[-1, 0]*q[-1, 1] - p[-1, 1]*q[-1, 0], p[-1, :2]@q[-1, :2]))
print('\n2 SECTIONS OF REVOLUTION: two unknowns (place along the blade, span parameter) for r = r2 and z = exit of the camber')
print('  ends of the file within %.3f um of this solution; span parameter moves by up to %.5f at the exit' % (um*e, a))
for nm, P in (('span fraction', A), ('revolution', C)): print('  %-14s largest axial gap %.6f um, radius within %.6f um, metal %.5f to %.5f mm, points per profile %s' % (nm, um*gap(P), um*rad(P), mm*min(arc(*p) for p in P), mm*max(arc(*p) for p in P), sorted({len(p) + len(q) for p, q in P})))


def bend(X):
    d = np.diff(X[-4:], axis=0); d /= np.linalg.norm(d, axis=1)[:, None]; return [math.degrees(math.acos(min(1, d[i]@d[i + 1]))) for i in (0, 1)]


def off(P, s):
    f0 = (P[2] - sH(1.)[2])/(sS(1.)[2] - sH(1.)[2])
    return um*math.sqrt(minimize(lambda q: 1e12*np.sum((flank(q[0], q[1], s)[0] - P)**2), [.991 if s > 0 else 1.009, f0], method='Nelder-Mead', options=dict(xatol=1e-10, fatol=1e-10, maxiter=8000)).fun)/1e6


print('\n3 FOUR WAYS to a common station. "off": end point from the continuous flank; "bend": change of direction at the last inner point, before it in brackets')
for k in (n//2, n - 1):
    f = F[k]; E = camber(1., f); T = flank(1., f, 1)[1]; t0 = math.atan2(E[1], E[0]); et = np.array([-math.sin(t0), math.cos(t0), 0]); tt = ((1 - f)*tH(1.) + f*tS(1.))/abs(T@et); W = {'cut one by one (reference file)': [x.copy() for x in A[k]]}
    B = [x.copy() for x in A[k]]
    for x in B: x[-1, 2] = E[2]
    W['same z written into both ends'] = B; B = [x.copy() for x in A[k]]
    for x in B: t = t0 + np.sign((x[-1] - E)@et)*tt/(2*r2); x[-1] = [r2*math.cos(t), r2*math.sin(t), E[2]]
    W['ends from Aungier (7-49)'] = B; W['sections of revolution'] = C[k]
    print('  profile %d' % (k + 1))
    for nm, (p, q) in W.items(): print('    %-32s gap %.3f um | off %.2f and %.2f um | metal %.5f mm | bend %.3f (%.3f) and %.3f (%.3f) deg' % (nm, um*abs(p[-1, 2] - q[-1, 2]), off(p[-1], 1), off(q[-1], -1), mm*arc(p, q), bend(p)[1], bend(p)[0], bend(q)[1], bend(q)[0]))


def wall(X, D):
    c = CubicSpline(np.arange(len(D)), D[:, [0, 2]]); Y = c(np.linspace(0, iE, 40001)); q = np.stack([np.hypot(X[:, 0], X[:, 1]), X[:, 2]], -1); return np.array([np.hypot(*(Y - p).T).min() for p in q])


print('\n4 HUB AND SHROUD PROFILE against the contours (r, z), 4 points at each end left out')
for nm, P in (('span fraction', A), ('revolution', C)): print('  %-14s hub %.4f mm, shroud %.4f mm away at most' % (nm, *[mm*max(wall(x[4:-4], D).max() for x in P[k]) for k, D in ((0, H), (n - 1, G))]))
w = max(arc(*p) for p in C); print('\n5 a straight chord between the corners would lie %.4f mm inside r2 at its middle: R (1 - cos(w/2R)), w = %.4f mm' % (mm*r2*(1 - math.cos(w/2/r2)), mm*w))
