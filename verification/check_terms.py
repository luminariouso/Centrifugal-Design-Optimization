#!/usr/bin/env python3
"""The two terms of the requested mean incidence, from the reported geometry of the 11 stored zero-prewhirl designs. Plain
Python, no design search. i_req = i_h (1 - 0.75 f) + (1-f) alpha'_h + f alpha'_s - alpha'(f), degrees from meridional,
negative against rotation, i = beta - alpha' (Schiff 2.20, 3.54). Usage: python3 check_terms.py [inlet_reference.json]"""
import json, math as m, sys
from pathlib import Path

p = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name('inlet_reference.json')
cases = json.loads(p.read_text()); cases.pop('sweep')
print(f"{'case':10s} {'f':>8s} {'endwall':>11s} {'flow angle':>11s} {'sum':>11s} {'i_req':>11s} {'error':>9s} {'flow term dropped':>18s} {'i_gen':>10s}")
for key, c in cases.items():
    h, r, s = c['r1h'], c['r1m'], c['r1s']; f = (r-h)/(s-h)
    alpha = lambda x: -m.degrees(m.atan(x/r*m.tan(m.radians(c['alpha1p']))))
    ih = m.degrees(c['beta1h'])-alpha(h)
    endwall = ih*(1-0.75*f); flow = (1-f)*alpha(h)+f*alpha(s)-alpha(r); error = endwall+flow-c['i_req']
    print(f"{key:10s} {f:8.5f} {endwall:+11.5f} {flow:+11.5f} {endwall+flow:+11.5f} {c['i_req']:+11.5f} {error:+9.1e} {endwall-c['i_req']:+18.5f} {c['i_gen']:+10.5f}")
    assert abs(error) < 1e-8, key
    assert abs(endwall-c['i_req']) > 1, key                                     # negative control
print(f'{len(cases)} designs: the identity holds within 1e-8 deg; without the flow-angle term every one fails by more than 1 deg')
