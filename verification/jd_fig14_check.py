#!/usr/bin/env python3
"""Consistency check of Johnston & Dean (1966), J. Eng. Power 88(1):49-60.

Why: Fig 14 (p. 59) is the only measured vaneless-diffuser loss we hold, so it
matters which friction coefficient it supports. Its theory curves do not follow
from the paper's own equations (15), (16), (18), (20) as the axis is printed.

  A  our integration of the equations against their charts, Fig 3 (p. 53)
  B  the two theory curves of Fig 14 against the same equations
  C  energy check with the measured stage efficiency, Fig 11 (p. 58)
  D  friction coefficient implied by the four total-pressure traverses
  E  friction coefficient implied by the exit flow angles, Fig 13 (p. 58)

Values marked "read" were taken from the figures: B by tracing the curves on a
400 % enlargement (about +-0.003), the rest by eye (about +-0.01 in xi, +-0.1
in swirl, +-0.01 in efficiency). Usage: python3 jd_fig14_check.py
"""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, least_squares

RI_B, RO = 16.0, 1.8                       # p. 58


def fla(li, a, ro):
    """xi and Cp for constant cf and width; a = cf*ri/b."""
    gam = lambda r: 1.0 if li == 0 else 1/(li*np.sinh(a*(r-1) + np.arcsinh(1/li)))   # (15)
    s2 = lambda r: (gam(r)*li)**2 + 1
    cp = 2/(li**2+1)*quad(lambda r: s2(r)/r**3 - a*np.sqrt(s2(r))/r**2, 1, ro)[0]    # (16)
    return 1 - cp - s2(ro)/(ro**2*(li**2+1)), cp                                     # (18), (20)


# measured swirl, Fig 12 (read); smooth fit of phi*lambda, which is the work coefficient
P = np.array([.152, .158, .163, .165, .213, .218, .247, .254, .263, .31, .317, .352, .36, .378, .388, .39, .413, .462, .47])
L = np.array([6.85, 6.35, 6.0, 5.8, 4.4, 4.2, 3.65, 3.4, 3.33, 2.65, 2.6, 2.28, 2.27, 2.13, 2.07, 2.17, 1.95, 1.7, 1.69])
C = np.polyfit(P, L*P, 2)
swirl = lambda p: np.polyval(C, p)/p
xi = lambda p, cf: fla(swirl(p), RI_B*cf, RO)[0]

print('A  Fig 3(e), A = 0.18, R = 2: swirl, xi here, xi read from the chart')
for li, ref in ((0, .18), (2, .29), (5, .46), (10, .605), (20, .73)):
    print(f'   {li:4d} {fla(li, .18, 2.0)[0]:8.3f} {ref:8.3f}')

print('\nB  Fig 14 theory curves: flow factor, read, equations, difference')
phi = np.array([.285, .315, .345, .375, .405, .435])
curves = {.0050: np.array([.296, .278, .267, .257, .249, .243]),
          .0025: np.array([.207, .195, .186, .179, .174, .170])}
for cf, y in curves.items():
    for p, v in zip(phi, y):
        print(f'   cf {cf:.4f}  {p:.3f}  {v:.3f}  {xi(p, cf):.3f}  {v-xi(p, cf):+.3f}')
resid = lambda s, o: np.concatenate([[xi(p, cf*s) + o - v for p, v in zip(phi, y)] for cf, y in curves.items()])
rms = lambda r: np.sqrt(np.mean(np.square(r)))
sc = least_squares(lambda q: resid(q[0], 0), [1.5]);  of = least_squares(lambda q: resid(1, q[0]), [.1])
print(f'   as printed            rms {rms(resid(1, 0)):.4f}')
print(f'   friction scaled x{sc.x[0]:.2f}  rms {rms(sc.fun):.4f}')
print(f'   axis shifted by {of.x[0]:.3f} rms {rms(of.fun):.4f}   (one axis division is 0.1)')

points = ((.158, .412, .715), (.252, .317, .815), (.388, .232, .870), (.463, .249, .850))   # xi Fig 14, eta Fig 11 (read)
print('\nC  Points of stage efficiency lost, impeller inlet to R = 1.8 (footnote 20)')
print('   flow   total | diffuser, left for impeller: as printed | shifted by 0.1')
for p, x, eta in points:
    f = (swirl(p)**2 + 1)*p/(2*swirl(p))          # (Ci^2/2)/(work input), work input = phi*lambda*U^2
    a, b = 100*x*f, 100*(x-.1)*f
    print(f'   {p:.3f} {100*(1-eta):6.1f} | {a:6.1f} {100*(1-eta)-a:6.1f} | {b:6.1f} {100*(1-eta)-b:6.1f}')

print('\nD  Mean friction coefficient that reproduces the traverses')
print('   flow   as printed   shifted by 0.1')
for p, x, _ in points:
    print(f'   {p:.3f} {brentq(lambda c: xi(p, c)-x, 1e-5, .1):10.4f} {brentq(lambda c: xi(p, c)-x+.1, 1e-5, .1):14.4f}')
print('   Authors, p. 58: slightly less than 0.005 fits best. p. 59: use 0.005 to 0.01.')

print('\nE  Friction coefficient implied by the flow angle at R = 1.8 (read, +-2 deg), and the loss it would mean')
for (p, x, _), beta in zip(points, (67., 61.5, 55., 51.)):
    g = np.tan(np.radians(beta))/swirl(p)         # b constant, so gamma = lambda_o/lambda_i
    cf = (np.arcsinh(1/(g*swirl(p))) - np.arcsinh(1/swirl(p)))/(RO-1)/RI_B      # (15) solved for cf
    print(f'   {p:.3f}  {beta:.1f} deg  cf {cf:.4f}  xi {xi(p, cf):.3f}   measured {x:.3f} as printed')
print('   Neither reading of Fig 14 agrees with this. The authors call the probe data possibly only qualitative (footnote 21).')
