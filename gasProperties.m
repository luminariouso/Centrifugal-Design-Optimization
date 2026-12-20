function gas = gasProperties(name)
% GASPROPERTIES  Single source of truth for working-fluid properties.
%
% Replaces the four independent definitions of gamma/R/cp currently spread
% across Meanline_V4.m, thermoCalc.m, and the inputParser defaults of
% impellerOuterLoop.m and vanelessDiffuser.m. Those copies can silently
% diverge; this cannot.
%
% Usage:
%   gas = gasProperties('air');      % then pass gas through the pipeline
%
% Returned struct fields:
%   name    fluid identifier
%   gamma   ratio of specific heats [-]
%   R       specific gas constant [J/(kg K)]
%   cp      specific heat at constant pressure [J/(kg K)]
%   cv      specific heat at constant volume [J/(kg K)]   (derived)
%   muRef   Sutherland reference viscosity [Pa s]
%   TRef    Sutherland reference temperature [K]
%   Cs      Sutherland constant [K]
%   mu      function handle mu(T) -- Sutherland's law, eq (2.11)
%
% The Sutherland fields are carried here so vanelessDiffuser.m stops
% defining its own; its 'muRef'/'TRef'/'Cs' options become overrides of
% these defaults rather than a second source.

if nargin < 1 || isempty(name), name = 'air'; end

switch lower(name)
    case 'air'
        gas.name  = 'air';
        gas.gamma = 1.4;
        gas.R     = 287.0;
        gas.cp    = 1005.0;
        gas.muRef = 1.716e-5;    % at 273.15 K
        gas.TRef  = 273.15;
        gas.Cs    = 110.4;
    otherwise
        error('gasProperties: unknown fluid "%s".', name);
end

gas.cv = gas.cp - gas.R;
gas.mu = @(T) gas.muRef*((gas.TRef + gas.Cs)./(T + gas.Cs)).*(T./gas.TRef).^1.5;

% Consistency guard: gamma, R and cp are not independent. The long-standing
% hardcoded trio (1.4 / 287 / 1005) is internally inconsistent by ~0.02% --
% harmless, but worth catching if anyone edits one value and not the others.
gamma_implied = gas.cp/gas.cv;
if abs(gamma_implied - gas.gamma)/gas.gamma > 1e-3
    warning(['gasProperties: gamma = %.4f is inconsistent with cp/(cp-R) = %.4f ' ...
             'for "%s". Check the property set.'], gas.gamma, gamma_implied, gas.name);
end
end
