#!/usr/bin/env python3
"""Independent solution of the inlet cases of docs/12 (inletStudy.m, letters A to V), JetCat. Mode 1 with 14 blades; the
two M3 cases are the converged mode 3 designs, solved again at their speed, inlet angle and blade count.

Written from the equations, solved another way on purpose:
  package   slice march for the inlet, substitution on L_B, requested incidence and slope ratio
  here      net area by quadrature; ONE simultaneous root find for r1s, r1m, requested incidence, slope ratio
            and L_B, with the blade built by independent_sources.blade (scipy splines, 2001 points)
Residuals: continuity, equal-area mean radius, target of the generated mean incidence (0, a fixed value or the
hypothetical bound at the solution), slope ratio, blade length. Same limit as before: it checks the solution, and
shares my reading of the sources. SciPy warnings are kept and printed with the final residuals, not suppressed. Usage: python3 independent_inlet.py inlet_reference.json"""
import json, math, os, sys, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy import integrate, optimize
import independent_sources as S
from independent_chain import CP, G, K_, R, flux_max, mixed_out, stage, throat_3d, vaneless

S.NM = 2001
ref = json.load(open(sys.argv[1])); ref.pop('sweep')
RULE = {'A': ('request', 0, 'linear'), 'B': ('fixed', 0, 'linear'), 'C': ('fixed', 0, 'ruled'), 'H': ('bound on request', None, 'linear'), 'F': ('fixed', ref['H']['i_req'], 'linear'),
        'U': ('bound', None, 'linear'), 'V': ('bound', None, 'ruled'), 'A_D14': ('request', 0, 'linear'), 'C_D14': ('fixed', 0, 'ruled'),
        'M3_C_D14': ('fixed', 0, 'ruled'), 'M3_V': ('bound', None, 'ruled')}


def inlet(c, r1s, r1m, i1, q, law):
    om = 2*math.pi*c['N']/60; h = c['r1h']; al = -math.radians(c['alpha1p']); Cm = om*r1m/math.tan(-al)
    T1 = c['T01']-Cm**2/(2*CP); rho = c['P01']*(T1/c['T01'])**K_/(R*T1); f = (r1m-h)/(r1s-h)
    ah, as_ = -math.atan(om*h/Cm), -math.atan(om*r1s/Cm); ih = ((al+math.radians(i1)-ah)-f*(as_-ah))/(1-.75*f)      # S (3.55)
    bh, bs = ah+ih, as_+.25*ih
    if law == 'linear': b = lambda x: bh+x*(bs-bh)                                                                  # S (3.54)
    else: b = lambda x: np.arctan(((1-x)*math.tan(bh)+x*q*math.tan(bs))/((1-x)+x*q))                                # derivation, docs/12
    x, w = np.polynomial.legendre.leggauss(60)
    def net(a, e): r = .5*(e-a)*x+.5*(e+a); y = (r-h)/(r1s-h); return .5*(e-a)*np.sum(w*(2*math.pi*r-c['Z']*c['tB1']*(1+(c['taper']-1)*y)/np.cos(b(y))))
    W = math.hypot(Cm, om*r1m); a = math.sqrt((G-1)*CP*2*(T1+W**2/(2*CP))/(G+1)); A = c['m_dot']/(rho*Cm)
    return dict(r1s=r1s, r1m=r1m, Cm1=Cm, T1=T1, rho1=rho, beta1h=bh, beta1s=bs, om=om, W1m=W, A1net=A), net(h, r1s)/A-1, net(h, r1m)/net(h, r1s)-.5, 1.2*Cm/a


def slope(b):
    z = b['zeta'][:3]; d = lambda P: np.linalg.norm([(-3*P[0, k]+4*P[1, k]-P[2, k]) for k in (0, 1)])
    m = lambda X: np.c_[X[:, 2], np.hypot(X[:, 0], X[:, 1])]; return d(m(b['Xs'][:3]))/d(m(b['Xh'][:3]))


def solve(name, c):
    kind, val, law = RULE[name]; c = dict(c)
    def F(u, full=False):
        r1s, r1m, i1, q, LB = u[0]*c['r2'], u[1]*c['r2'], u[2]*10, u[3], u[4]*c['r2']
        inl, e1, e2, bound = inlet(c, r1s, r1m, i1, q, law); t = S.tip(c, inl, int(c['Z']), LB, False); b = S.blade(c, inl, t, int(c['Z']))
        need = math.degrees(math.radians(c['alpha1p'])-math.acos(bound)); gen = math.degrees(b['i_real'])
        e3 = {'request': i1-(val or 0), 'fixed': gen-(val or 0), 'bound': gen-need, 'bound on request': i1-need}[kind]
        if full: return inl, t, b, i1, gen, bound, q
        return [e1, e2, e3/10, (slope(b)-q) if law == 'ruled' else q-1, (b['LB']-LB)/c['r2']]
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always'); s = optimize.root(F, [.71, .525, .4, .65 if law == 'ruled' else 1, 1.2], tol=1e-11)
    res = F(s.x); assert max(map(abs, res)) < 1e-8, (name, s.message)
    text = sorted({' '.join(str(w.message).split()) for w in caught}); inner = F(s.x, True)[1]['resid']
    LOG[name] = (f'{name:9s} {s.nfev:4d} evaluations, success {s.success}; continuity {res[0]:+.1e}, area halves {res[1]:+.1e}, incidence target {res[2]:+.1e}, slope ratio {res[3]:+.1e}, '
                 f'L_B/r2 {res[4]:+.1e}; exit angle and distortion factor {inner:.1e}; SciPy warnings {len(caught)}', text)
    inl, t, b, i1, gen, bound, q = F(s.x, True); th = throat_3d(b, int(c['Z']), NL=21); t['alpha2'] = math.atan(1/(.26+3*t['phi']))
    st = stage(c, t, vaneless(c, t, mixed_out(c, t, b['b2geo']), b['b2geo'])['P05'])
    return dict(i_req=i1, i_gen=gen, r1s=1e3*inl['r1s'], r1m=1e3*inl['r1m'], LB=1e3*t.get('LB', s.x[4]*c['r2']), BL=t['BL'], bound=bound, residual=math.cos(math.radians(gen-c['alpha1p']))-bound,
                margin=100*(th['A']*flux_max(c, inl['om']*th['rrms'])/c['m_dot']-1), PR=st['PR'], eta_p=st['eta_p'])


print('JetCat; mode 1 with 14 blades, M3 = final mode 3 designs. python = simultaneous solution, package = inletStudy; angles in deg, lengths in mm, margin in %')
worst = {}; LOG = {}
for name, c in ref.items():
    p = solve(name, c); k = dict(c); k['r1s'] *= 1e3; k['r1m'] *= 1e3; k['LB'] *= 1e3; k['margin'] *= 100
    print(f'\n{name}: {RULE[name][0]}, {RULE[name][2]} sizing law, {int(c["Z"])} blades, {c["N"]:.1f} rpm')
    for q in p:
        e = p[q]-k[q]; worst[q] = max(worst.get(q, 0), abs(e)); print(f'  {q:9s} python {p[q]:12.6f}  package {k[q]:12.6f}  difference {e:+.2e}')
print('\nFinal residuals of the simultaneous root find (relative; incidence in 10 deg), and of the inner fsolve for the blade exit angle and the distortion factor (limit 1e-10):')
for l, _ in LOG.values(): print('  '+l)
print('SciPy warning texts, as given (fsolve is asked for xtol = 1e-13, near rounding; the residuals above show what was reached):')
for t in sorted({t for _, x in LOG.values() for t in x}) or ['none']: print('  '+t)
print('\nlargest absolute difference: '+', '.join(f'{q} {v:.1e}' for q, v in worst.items()))
