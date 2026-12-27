#!/usr/bin/env python3
"""docs/04, sections 6 to 11: what the throat margin becomes when each departure from the
sources is removed. ANALYSIS ONLY: nothing here changes the MATLAB defaults.

  W2      relative exit velocity from the velocity triangle   Schiff fig 3.5 p.29
  lam     A2 = m/(rho2 Cm2), lambda in the work equation      Schiff (3.53) p.31, Aungier (6-20) p.121
  LB      camber length from the generated geometry           Schiff p.35, Aungier (4-42) p.67
  map     shroud stations at equal meridional fraction        Schiff p.28, p.33-34; Aungier sec 7.1
  mid     mid-passage area net of blade metal                 Schiff (3.61) p.34
  tb      blade thickness 0.03 r2 hub, 0.01 r2 casing         Casey & Robinson p.649 worked example
Usage: python3 throat_corrections.py matlab_dump.json
"""
import itertools, json, math, sys
import numpy as np
from independent_chain import *
from tip_transition_check import held_P0

ref = json.load(open(sys.argv[1])); r3 = ref['jetcat_m3']
CASES['jetcat_m3'] = {k: r3[k] for k in ('m_dot', 'N', 'r2', 'r1h', 'T01', 'P01', 'alpha1p')}
FACT = ('W2', 'lam', 'LB', 'map', 'mid', 'tb')
SRC = FACT[:5]                          # everything except the thickness, which has no single source

def run(c, on=(), i1=None, tk=None, Z_FB=None, NL=21, NM=801, vaneless=True):
    """tk = (tB1 hub, tB1 casing, tB2 hub, tB2 casing) as fractions of r2"""
    c = dict(c); r2 = c['r2']
    if i1 is not None: c['i1'] = i1
    if tk is None: tk = (.015, .005, .03, .01) if 'tb' in on else (.02, .02, .04, .04)
    a1h, a1s, a2h, a2s = (x*r2 for x in tk); tB1, tB2 = .5*(a1h+a1s), .5*(a2h+a2s)
    kw = dict(lam='source' if 'lam' in on else 'code', w2='triangle' if 'W2' in on else 'code', vaneless=vaneless)
    LB = r2
    for _ in range(60):
        D = design(c, LB=LB, tB1=tB1, **kw)
        g = geometry(D, tB2=tB2, arc_shroud='map' in on, mid_net='mid' in on, NM=NM)
        if 'LB' not in on or abs(g['LBm']-LB) < 1e-6: break
        LB += .6*(g['LBm']-LB)
    ramp = np.minimum(g['zeta']/.10, 1)
    g['thick'] = a1h+(a2h-a1h)*ramp; g['thick_s'] = a1s+(a2s-a1s)*ramp
    Zt = D['Z'] if Z_FB is None else Z_FB
    if Z_FB is not None:                       # only the full blades block the leading edge: re-size the inlet for them
        D['inl'] = inlet(c, Z_FB, tB1); D['tip']['A1'] = math.pi*(D['inl']['r1s']**2-c['r1h']**2)
        g = geometry(D, tB2=tB2, arc_shroud='map' in on, mid_net='mid' in on, NM=NM); ramp = np.minimum(g['zeta']/.10, 1)
        g['thick'] = a1h+(a2h-a1h)*ramp; g['thick_s'] = a1s+(a2s-a1s)*ramp
    th = throat_3d(g, Zt, NL=NL); m = th['A']*flux_max(c, D['inl']['om']*th['rrms'])/c['m_dot']-1
    return D, g, th, 100*m

def line(tag, r):
    D, g, th, m = r; t = D['tip']
    print(f"  {tag:34s} Z {D['Z']:2d}  L_B {1e3*D['LB']:5.1f}  beta2 {math.degrees(t['beta2']):6.1f}  W2/W1 {t['DH']:.3f}  b2 {1e3*g['b2geo']:.2f}  A_th {1e6*th['A']:6.0f}  margin {m:+6.1f} %")

if __name__ == '__main__':
    print('== 6. One correction at a time, then all, from the Sprint 1 default')
    memo = {}
    for n, c in CASES.items():
        print(n); line('Sprint 1 default', run(c))
        for f in FACT: line('only '+f, run(c, (f,)))
        line('source-consistent (all but tb)', run(c, SRC)); line('... and tb', run(c, FACT))

    print('\n== 7. Order-independent attribution: Shapley value of each correction, points of margin')
    for n, c in CASES.items():
        v = {s: run(c, s)[3] for k in range(len(FACT)+1) for s in itertools.combinations(FACT, k)}
        out = {}
        for f in FACT:
            tot = 0
            for k in range(len(FACT)):
                for s in itertools.combinations([x for x in FACT if x != f], k):
                    w = math.factorial(k)*math.factorial(len(FACT)-1-k)/math.factorial(len(FACT))
                    tot += w*(v[tuple(x for x in FACT if x in s or x == f)]-v[s])
            out[f] = tot
        print(f"  {n}: {v[()]:+.1f} %  " + '  '.join(f"{f} {out[f]:+.1f}" for f in FACT) + f"  -> {v[FACT]:+.1f} %")

    print('\n== 8. Mean incidence sweep (positive = blade less tangential than the flow)')
    for tag, on in (('Sprint 1 default', ()), ('source-consistent', SRC), ('source-consistent + tb', FACT)):
        for n, c in CASES.items():
            print(f"  {tag:24s} {n}: " + '  '.join(f"i1={i:+d}: {run(c, on, i1=i)[3]:+.1f}" for i in (0, 2, 4, 6, 8)))

    print('\n== 9. Passage thickness sweep, uniform span, t_LE = t/2 (fractions of r2)')
    for tag, on in (('Sprint 1 default', ()), ('source-consistent', SRC)):
        for n, c in CASES.items():
            print(f"  {tag:18s} {n}: " + '  '.join(f"{t:.3f}: {run(c, on, tk=(t/2, t/2, t, t))[3]:+.1f}" for t in (0, .01, .02, .03, .04)))

    print('\n== 10. Splitters, analysis only: Aungier (4-11) p.57, Z = Z_FB (1 + L_SB/L_FB); full blades alone set the first throat and the inlet blockage')
    for tag, on in (('Sprint 1 default', ()), ('source-consistent', SRC), ('source-consistent + tb', FACT)):
        for n, c in CASES.items():
            Z = run(c, on)[0]['Z']; o = []
            for lr in (.5, .7):
                zf = math.ceil(Z/(1+lr)); o.append(f"L_SB/L_FB {lr}: {zf}+{zf}, {run(c, on, Z_FB=zf)[3]:+.1f} %")
            print(f"  {tag:24s} {n}: Z {Z} | " + ' | '.join(o))
    for n, c in CASES.items():
        o = []
        for i in (0, 2, 4):
            zf = math.ceil(run(c, FACT, i1=i)[0]['Z']/1.7); o.append(f"i1 {i:+d}: {zf}+{zf}, {run(c, FACT, i1=i, Z_FB=zf)[3]:+.1f} %")
        print(f"  source-consistent + tb, L_SB/L_FB 0.7, {n}: " + ' | '.join(o))

    print('\n== 11. Stage performance at the same speed, independent code (vaneless diffuser)')
    for n, c in CASES.items():
        for tag, on, i1, rule in (('Sprint 1 default', (), 0, mixed_out), ('default, P0 held', (), 0, held_P0), ('source-consistent, P0 held', SRC, 0, held_P0),
                                  ('... and tb', FACT, 0, held_P0), ('... and tb, i1 = +4 deg', FACT, 4, held_P0)):
            D, g, th, m = run(c, on, i1=i1); s = rule(c, D['tip'], g['b2geo']); st = stage(c, D['tip'], vaneless(c, D['tip'], s, g['b2geo'], aC2=math.pi/2)['P05'])
            print(f"  {n:10s} {tag:28s} Z {D['Z']:2d}  PR {st['PR']:.3f}  eta_p {st['eta_p']:.4f}  eta_s {st['eta_s']:.4f}  margin {m:+.1f} %")
