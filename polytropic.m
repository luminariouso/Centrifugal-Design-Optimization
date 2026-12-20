function y = polytropic(op, a, b, gas, relation)
% POLYTROPIC  Single source for the efficiency <-> pressure-ratio relation
% of a perfect gas, total-to-total, between inlet state 0_1 and any later
% station x. Every module that turns an efficiency into a pressure (or the
% reverse) goes through here, so the relation cannot drift between them.
%
%   PR  = polytropic('PR',  tau, eta_p, gas)   pressure ratio  P0x/P01
%   eta = polytropic('eta', PR,  tau,   gas)   polytropic efficiency
%   tau = polytropic('tau', PR,  eta_p, gas)   temperature ratio T0x/T01
%
% tau = T0x/T01 = 1 + I*U2^2/(cp*T01) is set by the WORK, eta_p by the
% LOSSES. The optional 5th argument selects the relation:
%
%  'polytropic' (default) -- the true polytropic path of a perfect gas,
%       P0x/P01 = tau^(eta_p*gamma/(gamma-1))
%     This is what Aungier's polytropic head IS: his eq (2-13) (Mallen &
%     Saville path, Tds/dT = const) reduces for a perfect gas with constant
%     cp to the pv^n path, whose head is eta_p*cp*(T0x - T01) (Casey &
%     Robinson eqs 4.22-4.24; their stage-stacking Table 18.2 uses exactly
%     pt2 = pt1*tau^(eta_p*gamma/(gamma-1))). mu_p in eqs (6-1)/(6-2) is
%     defined on that head, so this is the relation that matches the
%     correlations.
%
%  'thesis' -- Schiff eq (3.17) as printed,
%       P0x/P01 = (1 + eta_p*(tau - 1))^(gamma/(gamma-1))
%     i.e. the polytropic head is treated as if it were an ISENTROPIC
%     enthalpy rise. That makes eta_p behave as an isentropic efficiency and
%     over-predicts the pressure ratio for a given head: +5% at the JetCat
%     P500 point, growing with PR. Kept only to reproduce the pre-2026-11-24
%     numbers.

if nargin < 4 || isempty(gas), gas = gasProperties('air'); end
if nargin < 5 || isempty(relation), relation = 'polytropic'; end
k = gas.gamma/(gas.gamma - 1);

switch lower(relation)
    case 'polytropic'
        switch lower(op)
            case 'pr',  tau = a; eta = b;  y = tau.^(eta*k);
            case 'eta', PR  = a; tau = b;  y = log(PR)./(k*log(tau));
            case 'tau', PR  = a; eta = b;  y = PR.^(1./(k*eta));
            otherwise, error('polytropic: op must be ''PR'', ''eta'' or ''tau''.');
        end
    case 'thesis'
        switch lower(op)
            case 'pr',  tau = a; eta = b;  y = (1 + eta.*(tau - 1)).^k;
            case 'eta', PR  = a; tau = b;  y = (PR.^(1/k) - 1)./(tau - 1);
            case 'tau', PR  = a; eta = b;  y = 1 + (PR.^(1/k) - 1)./eta;
            otherwise, error('polytropic: op must be ''PR'', ''eta'' or ''tau''.');
        end
    otherwise
        error('polytropic: relation must be ''polytropic'' or ''thesis'' (got ''%s'').', relation);
end
end
