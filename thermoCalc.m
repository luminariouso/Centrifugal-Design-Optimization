function [Tt2, Pt2, ht] = thermoCalc(Pt1, Tt1, PR, eta, gas)
% THERMOCALC  Cycle duty: total-to-total compression of a perfect gas.
%
% Given the inlet stagnation state, a target total pressure ratio and an
% assumed isentropic efficiency, returns the exit stagnation state and the
% required specific work.
%
%   Tt2s = Tt1 * PR^((gamma-1)/gamma)      isentropic exit temperature
%   Tt2  = Tt1 + (Tt2s - Tt1)/eta          actual, from the eta definition
%   ht   = cp*(Tt2 - Tt1)                  specific work (adiabatic)
%
% Inputs
%   Pt1, Tt1   inlet stagnation pressure [Pa] and temperature [K]
%   PR         target total pressure ratio [-]
%   eta        isentropic efficiency, FRACTION in (0,1] -- not percent
%   gas        (optional) struct from gasProperties(). If omitted, air is
%              used, so existing 4-argument callers keep working.
%
% NOTE ON ASSUMPTIONS: perfect gas with constant cp and gamma. At the exit
% temperatures reached here (430-480 K) real air's cp has risen ~1-1.5%,
% so the work is under-predicted by about that much. Negligible against
% the cycle/correlation mismatch, but it is the error floor of this stage.

if nargin < 5 || isempty(gas)
    gas = gasProperties('air');
end
gamma = gas.gamma;
cp    = gas.cp;

if eta <= 0 || eta > 1
    error('thermoCalc: eta must be a fraction in (0,1], got %g. (Percent?)', eta);
end
if PR <= 1
    error('thermoCalc: PR must exceed 1, got %g.', PR);
end

Tt2s = Tt1 * PR^((gamma-1)/gamma);     % isentropic total temperature
Tt2  = Tt1 + (Tt2s - Tt1)/eta;         % actual total temperature
Pt2  = Pt1 * PR;                       % exit total pressure
ht   = cp * (Tt2 - Tt1);               % specific work
end
