function L = incidenceLimit(inlet, i1, gas, betaGen)
% INCIDENCELIMIT  Aungier's incidence constraint for flow range to choke,
% evaluated at the inlet mean radius.
%
%   L = incidenceLimit(inlet, i1, gas)            requested angle only
%   L = incidenceLimit(inlet, i1, gas, betaGen)   requested AND generated
%
% PUBLISHED RELATION, as printed. Aungier (1995), ASME 95-GT-78, eq (12),
% p. 4 (= Aungier 2000 eq 6-15, p. 117), angles from TANGENT:
%       sin(beta1) >= 1.2 W1/a1*'
% W1 relative velocity, a1*' critical (sonic) velocity in the relative
% frame. In this package angles are from MERIDIONAL, so sin(beta1,tangent)
% = cos(beta1).
%       a1*' = sqrt((gamma - 1) cp T*),  T* = 2 T0'/(gamma + 1),
%       T0'  = T1 + W1^2/(2 cp)
% (same gas-constant convention as impellerThroat.m).
%
% The bound cannot be met when 1.2 W1/a1*' > 1. That is reported as
% attainable = false, never clipped.
%
% HYPOTHESIS, not published. With the meridional velocity in place of W1,
%       sin(beta1) >= 1.2 Cm1/a1*',
% the bound is attainable for transonic inducers and has a simple meaning.
% With m = rho1 Cm1 A1 it reads A1 sin(beta1) >= 1.2 m/(rho1 a1*'): the
% area normal to the blade is 1.2 times the one that would pass the flow at
% the sonic velocity and the INLET density. This reading is an inference of
% the December 2026 audit (a subscript may have been lost in print). It is
% evaluated for information and is applied only if the user sets
% opts.source.incidenceLimit = 'meridionalHypothesis'.
%
% REQUESTED AND GENERATED. The left side of the bound can be formed with two
% angles, at the same station (inlet mean radius) and the same flow state:
%   requested   beta = alpha1'_bar + i1, the angle the inlet sizing asks for
%               (Schiff 3.54). i1 is an INPUT (or is solved from the bound).
%   generated   beta of the blade surface that was built, betaGen =
%               checks.leadingEdge.station(2).beta_real (surface tangent).
% L.check lists both for each reading: left sides, right side, signed
% residual left - right (negative = criterion not met) and pass flags. Only
% the requested angle was tested before 2026-12-28.
%
% WHICH ONE COUNTS. Neither is a choke test. The bound asks for 20 % more
% area normal to the blade at the leading edge than the flow would need at
% sonic speed and inlet density. A design can miss that allowance and
% still pass its flow through the throat (docs/12, section 2).
%
% INPUT   inlet struct from impellerDesign; i1 requested mean incidence
%         [rad], positive = blade less tangential than the flow; gas struct;
%         betaGen [rad from meridional] optional
% OUTPUT  L.W1, L.Cm1, L.aStar [m/s]; L.sinBeta1 (tangent angle, from the
%         requested incidence); L.printed and L.meridional, each with
%         bound [-], attainable, met, i1_required [rad] (NaN if unattainable)
%         L.check(1) printed, L.check(2) meridional HYPOTHESIS: name, status,
%         rhs, attainable, lhsRequested, lhsGenerated, residualRequested,
%         residualGenerated, passRequested, passGenerated. Tolerance: left >=
%         right (1 - 1e-9), as before.
% No iteration.
st = inlet.state;
T0r = st.T1 + st.W1m^2/(2*gas.cp);
L.W1 = st.W1m;  L.Cm1 = st.Cm1;
L.aStar = sqrt((gas.gamma - 1)*gas.cp*2*T0r/(gas.gamma + 1));
L.Mw1   = st.W1m/sqrt(gas.gamma*gas.R*st.T1);
b1 = st.alpha1p_bar + i1;                       % requested mean blade angle
L.sinBeta1   = cos(b1);
L.printed    = bound(1.2*L.W1/L.aStar,  L.sinBeta1, st.alpha1p_bar);
L.printed.status    = 'published, as printed';
L.meridional = bound(1.2*L.Cm1/L.aStar, L.sinBeta1, st.alpha1p_bar);
L.meridional.status = 'HYPOTHESIS (meridional velocity), not published';
if nargin < 4 || isempty(betaGen), betaGen = NaN; end
L.check = [sides('printed (W1)', L.printed, L.sinBeta1, cos(betaGen)), ...
           sides('meridional (Cm1), HYPOTHESIS', L.meridional, L.sinBeta1, cos(betaGen))];
end

function c = sides(name, b, req, gen)
c = struct('name', name, 'status', b.status, 'rhs', b.bound, 'attainable', b.attainable, ...
           'lhsRequested', req, 'lhsGenerated', gen, ...
           'residualRequested', req - b.bound, 'residualGenerated', gen - b.bound, ...
           'passRequested', req >= b.bound*(1 - 1e-9), 'passGenerated', gen >= b.bound*(1 - 1e-9));
end

function b = bound(x, s, a1p)
b.bound = x;  b.attainable = x <= 1;  b.met = s >= x*(1 - 1e-9);
if b.attainable, b.i1_required = -acos(x) - a1p; else, b.i1_required = NaN; end
end
