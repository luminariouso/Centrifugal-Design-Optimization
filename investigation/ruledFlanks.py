#!/usr/bin/env python3
"""Blade with ruled pressure and suction surfaces against the blade of the package: the same designs, fixed blade counts.

    python3 ruledFlanks.py normalDir ruledDir [ruled_flanks.csv] > ruled_flanks.txt

normalDir: map_Z12.json to map_Z16.json from feasibilityMap(file, {}, 73576.15382, 46:2:64, 0:2:14, Z)
ruledDir:  ruled_Z12.json to ruled_Z16.json, the same with the last argument {'opts.geom.flanks', 'ruled'}

READ ONLY; nothing here is used by the package and nothing is fitted. K = Cr Ath/A*: contracted throat area over the sonic area the
duty needs, contraction ratio of the generated blade, Aungier (2000) (5-31), (5-32), p. 83. BL = 2 dW/(W1 + W2), (6-22), p. 121.
Deq (4-41), p. 66-67. Stall W1s/Wth < 1.75, (5-29), p. 82, with Cm1 solved on the net annulus of each blade. W2/W1 >= 0.65, p. 153."""
import csv
import json
import math
import os
import sys

T0, P0, MDOT, N, CP, RG = 287., 94598., 0.9, 73576.15382, 1005., 287.
COUNTS = range(12, 17); OM = N*math.pi/30; DEG = 180/math.pi


def continuity(q, A):
    """Uniform Cm1 with rho Cm1 A = mdot on the area A, no inlet swirl, subsonic root by bisection.
    Gas model of the package: cp 1005, Rg 287 J/(kg K), gamma 1.4 in the exponent 1/(gamma - 1)."""
    k = 2.5; rho0 = P0/(RG*T0); rho = lambda c: rho0*(1 - c*c/2/CP/T0)**k
    assert q['Cu1'] == 0 and abs(rho(q['Cm1'])/q['rho1'] - 1) < 1e-9, q                           # the gas model of the stored design
    f = lambda c: rho(c)*c*A - MDOT
    lo, hi = 1., 0.95*math.sqrt(2*CP*T0/(2*k + 1))                                             # below the maximum of rho c
    assert f(lo) < 0 < f(hi)
    for _ in range(80):
        c = (lo + hi)/2
        if f(c) > 0: hi = c
        else: lo = c
    return c


def incidence(q, s, r):
    """Incidence i = beta - alpha' (negative angles against the rotation, no swirl) of the GENERATED blade angle at radius r:
    q[s] was evaluated with the sizing velocity Cm1; here the same blade angle with the velocity Cm1g of the generated annulus."""
    u = OM*q[r]; return q[s] - DEG*math.atan(u/q['Cm1']) + DEG*math.atan(u/q['Cm1g'])


def stallLimit(q):
    """Capacity ratio at which W1s/Wth would reach 1.75 with W1s and a* held: K y (1.2 - 0.2 y^2)^2.5 = 1, y = Wth/a*."""
    y = math.hypot(q['Cm1g'], OM*q['r1s'])/1.75/q['a_star']; return 1/(y*(1.2 - .2*y*y)**2.5)


def load(folder, name):
    out = {}
    for z in COUNTS:
        for q in json.load(open(os.path.join(folder, name % z))):
            assert q['converged'] == 1 and q['Z'] == z, q
            q['Cm1g'] = continuity(q, q['A1_gen']); q['stall'] = None
            if q['stall_gen'] is not None: q['stall'] = q['stall_gen']*math.hypot(q['Cm1g'], OM*q['r1s'])/q['W1s']
            for e in ('hub', 'mean', 'shroud'): q['ig_' + e] = incidence(q, 'i_' + e, 'r1' + e[0])
            assert (q['stall'] is None) == (q['ratioGen'] < 1)
            q['rest'] = q['ratioGen'] >= 1 and q['Deq'] <= 2 and q['W2']/q['W1'] >= .65 and q['stall'] < 1.75 and q['rakeOK'] == 1
            out[z, q['alpha1p'], q['i_req']] = q
    return out


def main(a, b, out=None):
    A, B = load(a, 'map_Z%d.json'), load(b, 'ruled_Z%d.json'); assert A.keys() == B.keys() and len(A) == 400
    print('RULED PRESSURE AND SUCTION SURFACES against the blade of the package; 80 designs per blade count. Calculated, not validated')
    same = ('BL', 'PR', 'eta_p', 'Cm1', 'W1', 'W2', 'Deq', 'beta2', 'b2', 'A1_need', 'beta_hub', 'beta_mean', 'beta_shroud', 'i_hub', 'i_mean', 'i_shroud', 'W1s', 'r1s', 'r1m', 'rakeOK')
    print('quantities that must not change: %s: largest difference %g' % (', '.join(same), max(abs(A[k][s] - B[k][s]) for k in A for s in same)))
    d = lambda f: (lambda v: 'from %+.4f to %+.4f, median %+.4f' % (min(v), max(v), sorted(v)[len(v)//2]))([f(A[k], B[k]) for k in A])
    print('change in %% of throat area: %s' % d(lambda p, q: 100*(q['A_th']/p['A_th'] - 1)))
    print('change in %% of A*, through the mean radius of the throat: %s' % d(lambda p, q: 100*(q['Astar']/p['Astar'] - 1)))
    print('change in %% of the net inlet annulus: %s' % d(lambda p, q: 100*(q['A1_gen']/p['A1_gen'] - 1)))
    print('change in %% of Cm1 solved on it: %s' % d(lambda p, q: 100*(q['Cm1g']/p['Cm1g'] - 1)))
    print('change in %% of the contraction ratio Cr: %s' % d(lambda p, q: 100*(q['Cr_gen']/p['Cr_gen'] - 1)))
    print('INCIDENCE of the generated blade angle, deg. Evaluated with the sizing velocity Cm1 it is the same for both forms (above).')
    print('Evaluated with the velocity that continuity gives on the generated annulus of each form, same radii:')
    for e in ('hub', 'mean', 'shroud'):
        print('  %-6s ruled minus package: %s' % (e, d(lambda p, q: q['ig_' + e] - p['ig_' + e])))
        print('  %-6s against the sizing velocity: package %s; ruled %s' % (e, d(lambda p, q: p['ig_' + e] - p['i_' + e]), d(lambda p, q: q['ig_' + e] - q['i_' + e])))
    print('change of K: %s; in %%: %s' % (d(lambda p, q: q['ratioGen'] - p['ratioGen']), d(lambda p, q: 100*(q['ratioGen']/p['ratioGen'] - 1))))
    for z in COUNTS:
        v = [100*(B[k]['ratioGen']/A[k]['ratioGen'] - 1) for k in A if k[0] == z]; w = [100*(B[k]['A_th']/A[k]['A_th'] - 1) for k in A if k[0] == z]
        print('  %d blades: throat area %+.3f to %+.3f %%, K %+.3f to %+.3f %%' % (z, min(w), max(w), min(v), max(v)))
    n = lambda X, f: ' '.join('%4d' % sum(bool(f(q)) for k, q in X.items() if k[0] == z) for z in COUNTS)
    print('\n%-46s %s' % ('points of 80, blades', ' '.join('%4d' % z for z in COUNTS)))
    for nm, f in (('flow passes, K >= 1', lambda q: q['ratioGen'] >= 1), ('stall ratio below 1.75', lambda q: q['stall'] and q['stall'] < 1.75), ('stall ratio 1.75 or more', lambda q: q['stall'] and q['stall'] >= 1.75),
                  ('stall ratio unavailable, throat too small', lambda q: q['stall'] is None), ('all limits, BL <= 0.80', lambda q: q['rest'] and q['BL'] <= .8), ('all limits, BL <= 0.90 (sizing)', lambda q: q['rest'] and q['BL'] <= .9),
                  ('all limits, BL <= 1.00', lambda q: q['rest'] and q['BL'] <= 1), ('all limits, BL <= 0.90, K >= 1.1', lambda q: q['rest'] and q['BL'] <= .9 and q['ratioGen'] >= 1.1), ('all limits, zero requested incidence, BL <= 1', lambda q: q['rest'] and q['BL'] <= 1 and q['i_req'] == 0)):
        print('  %-44s %s   package\n  %-44s %s   ruled' % (nm, n(A, f), '', n(B, f)))
    print('\nlargest K at zero requested incidence: package %s; ruled %s' % tuple(', '.join('%d: %.4f' % (z, max(q['ratioGen'] for k, q in X.items() if k[0] == z and k[2] == 0)) for z in COUNTS) for X in (A, B)))
    lost = [k for k in A if A[k]['rest'] and not B[k]['rest']]; won = [k for k in A if B[k]['rest'] and B[k]['BL'] <= .9 and not (A[k]['rest'] and A[k]['BL'] <= .9)]
    print('designs lost: %s' % (', '.join('%d blades %g/%g (stall %.4f to %.4f)' % (*k, A[k]['stall'], B[k]['stall']) for k in lost) or 'none'))
    print('designs gained at BL <= 0.90: %s' % (', '.join('%d blades %g/%g K %.4f to %.4f' % (*k, A[k]['ratioGen'], B[k]['ratioGen']) for k in won) or 'none'))
    print('\nneeded incidence at which K reaches 1, interpolated in the 2 deg grid; package, ruled')
    for z in COUNTS:
        o = []
        for al in range(46, 66, 2):
            c = []
            for X in (A, B):
                y = [X[z, al, i]['ratioGen'] for i in range(0, 16, 2)]; j = next((j for j in range(8) if y[j] >= 1), None)
                c.append(float('nan') if j is None else 0. if j == 0 else 2*(j - 1 + (1 - y[j-1])/(y[j] - y[j-1])))
            if c[1] == c[1]: o.append('%d deg: %.2f, %.2f' % (al, *c))
        print('  %d blades: %s' % (z, '; '.join(o) or 'never'))
    for z, al, i in ((13, 62, 6), (14, 62, 8), (14, 64, 14)): print('check %d blades %d/%d: K %.5f to %.5f, throat %.2f to %.2f mm2, stall %s to %s' % (z, al, i, A[z, al, i]['ratioGen'], B[z, al, i]['ratioGen'], 1e6*A[z, al, i]['A_th'], 1e6*B[z, al, i]['A_th'], A[z, al, i]['stall'], B[z, al, i]['stall']))
    print('\nincidence at the mean radius, deg: requested | generated blade, sizing velocity | generated blade, its own continuity: package, ruled')
    for k in ((13, 54, 0), (13, 62, 6), (14, 62, 8), (14, 64, 14)): print('  %d blades %d/%d: %+.3f | %+.3f | %+.3f, %+.3f; Cm1 %.3f | %.3f, %.3f m/s; r1m %.3f mm' % (*k, k[2], A[k]['i_mean'], A[k]['ig_mean'], B[k]['ig_mean'], A[k]['Cm1'], A[k]['Cm1g'], B[k]['Cm1g'], 1e3*A[k]['r1m']))
    print('\nK 1.1 or more with every limit met at BL <= 0.90: room left to the stall limit, W1s and a* held, nothing solved again')
    for nm, X in (('package', A), ('ruled', B)):
        for k, q in sorted(X.items()):
            if q['rest'] and q['BL'] <= .9 and q['ratioGen'] >= 1.1: print('  %-8s %d blades %d/%d: K %.5f, stall ratio %.5f, reaches 1.75 at K %.5f, %+.3f %%' % (nm, *k, q['ratioGen'], q['stall'], stallLimit(q), 100*(stallLimit(q)/q['ratioGen'] - 1)))
    if out:
        with open(out, 'w', newline='') as f:
            w = csv.writer(f, lineterminator='\n'); w.writerow(['Z', 'alpha1p', 'i_req', 'BL', 'Deq', 'r1m', 'Cm1', 'i_mean_sizing'] + [s + e for s in ('i_mean_cont', 'A_th', 'Astar', 'A1_gen', 'Cm1g', 'Cr_gen', 'ratioGen', 'stall', 'pass_BL090') for e in ('_normal', '_ruled')])
            for k in sorted(A):
                p, q = A[k], B[k]; w.writerow([*k, *['%.8g' % p[s] for s in ('BL', 'Deq', 'r1m', 'Cm1', 'i_mean')]] + ['' if x[s] is None else '%.8g' % x[s] for s in ('ig_mean', 'A_th', 'Astar', 'A1_gen', 'Cm1g', 'Cr_gen', 'ratioGen', 'stall') for x in (p, q)] + [int(x['rest'] and x['BL'] <= .9) for x in (p, q)])
    return A, B


if __name__ == '__main__':
    main(*sys.argv[1:4])
