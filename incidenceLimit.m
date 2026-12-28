function L = incidenceLimit(inlet, i1, gas)
% INCIDENCELIMIT  Aungier's incidence constraint for flow range to choke,
% evaluated at the inlet mean radius.
%
%   L = incidenceLimit(inlet, i1, gas)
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
% INPUT   inlet struct from impellerDesign; i1 requested mean incidence
%         [rad], positive = blade less tangential than the flow; gas struct
% OUTPUT  L.W1, L.Cm1, L.aStar [m/s]; L.sinBeta1 (tangent angle, from the
%         requested incidence); L.printed and L.meridional, each with
%         bound [-], attainable, met, i1_required [rad] (NaN if unattainable)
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
end

function b = bound(x, s, a1p)
b.bound = x;  b.attainable = x <= 1;  b.met = s >= x*(1 - 1e-9);
if b.attainable, b.i1_required = -acos(x) - a1p; else, b.i1_required = NaN; end
end
