function t = incidenceTerms(inlet, r, varargin)
% INCIDENCETERMS  The two terms of the requested incidence at radius r.
%
%   t = incidenceTerms(inlet, r)        inlet from impellerDesign
%   t = incidenceTerms(inlet, r, k)     another ratio k = i_s/i_h than 0.25
%
% DERIVATION from Schiff (2.20), p. 15, i = beta - alpha', and (3.54), p. 31,
% beta linear in radius. With f = (r - r_h)/(r_s - r_h) and i_s = k i_h:
%   beta_req(f) = (1-f) beta_h + f beta_s
%   i_req(f)    = beta_req(f) - alpha'(f)
%               = i_h [1 + f(k-1)]                               endwall term
%                 + (1-f) alpha'_h + f alpha'_s - alpha'(f)      flow-angle term
% The first term interpolates the incidences at hub and shroud. The second
% is the chord of the relative flow angle minus the flow angle itself. It is
% zero at hub and shroud, and in between only if alpha' is linear in r. Here
% alpha'(r) = atan((Cu1 - omega r)/Cm1), which is not.
% At the mean radius, i_req = i1_bar, this is Schiff (3.55), p. 31.
%
% CONVENTION  angles from meridional, negative against rotation, RADIANS;
%   positive incidence = blade less tangential than the flow.
% INPUT   r radius or array of radii [m]. No division by i_h.
% OUTPUT  t.f, t.endwall, t.flow, t.i_req = endwall + flow, t.alpha1p,
%         t.beta_req [rad]. t.i_req is formed from the two terms, not from
%         beta_req - alpha1p, so that a test can compare the two.
k = 0.25;  if ~isempty(varargin), k = varargin{1}; end
st = inlet.state;  om = st.U1m/inlet.r1m;
a  = @(x) atan((st.Cu1 - om*x)/st.Cm1);
t.f = (r - inlet.r1h)/(inlet.r1s - inlet.r1h);
ih  = inlet.beta1h - a(inlet.r1h);
t.endwall  = ih*(1 + t.f*(k - 1));
t.flow     = (1 - t.f)*a(inlet.r1h) + t.f*a(inlet.r1s) - a(r);
t.i_req    = t.endwall + t.flow;
t.alpha1p  = a(r);
t.beta_req = inlet.beta1h + t.f*(inlet.beta1s - inlet.beta1h);
end
