function q = incidenceSetting(cfg, inlet)
% INCIDENCESETTING  How the mean incidence of a design was set.
%
%   q = incidenceSetting(cfg, inlet)      inlet from impellerChain
%
% PURPOSE
%   The loss model has no incidence-loss term. Efficiencies may therefore
%   be compared only between designs with the same incidence setting. This
%   function states the setting from the switches and inputs of the case;
%   efficiencyComparison.m compares the settings of a set of designs.
%
% REFERENCE PROCEDURE (decision of 28 December 2026, docs/12)
%   Zero incidence means zero REQUESTED mean incidence, i = beta - alpha'
%   with beta linear in radius, Schiff (2.20), p. 15, and (3.54), p. 31. The
%   blade that is generated has another mean incidence, reported beside it.
%
% OUTPUT q
%   quantity    'requested' | 'generated': the angle that was prescribed
%   source      'input'     a number in cfg
%               'D7 bound'  solved from the meridional reading of Aungier
%                           (1995) eq (12): HYPOTHESIS, not published
%   value_deg   the mean incidence that was prescribed or solved [deg]
%   law         'linear' (Schiff 3.54) | 'generated' (derivation, docs/12):
%               the blade-angle law the inlet was sized with
%   declared    'reference value'  zero, the default
%               'independent'      cfg.opts.inlet.i1_basis says so
%               'named'            i1_basis names an origin
%               'not declared'     a non-zero input with an empty i1_basis
%               'switch'           set by a D7 or experiment switch
%   isReference requested, input, zero, linear law, no named origin
%   text        one line for reports and tables
%
% The origin is read from the switches and from i1_basis. It is NOT
% inferred from the size of the number.
x = cfg.opts.experiment;  basis = strtrim(cfg.opts.inlet.i1_basis);
q = struct('quantity', 'requested', 'source', 'input', 'value_deg', cfg.opts.inlet.i1_bar_deg, ...
           'law', lower(x.inletAngleLaw), 'declared', '', 'isReference', false, 'text', '');
switch lower(x.generatedTarget)
    case 'prescribed', q.quantity = 'generated';  q.value_deg = x.generatedIncidence_deg;
    case 'd7bound',    q.quantity = 'generated';  q.source = 'D7 bound';
                       q.value_deg = NaN;
                       if isfield(inlet, 'experiment'), q.value_deg = inlet.experiment.target_deg; end
    otherwise
        if strcmpi(cfg.opts.source.incidenceLimit, 'meridionalHypothesis')
            q.source = 'D7 bound';  q.value_deg = inlet.i1_bar_deg;
        end
end
if ~strcmpi(x.generatedTarget, 'off') || strcmp(q.source, 'D7 bound'), q.declared = 'switch';
elseif strcmpi(basis, 'independent'), q.declared = 'independent';
elseif ~isempty(basis),               q.declared = 'named';
elseif q.value_deg == 0,              q.declared = 'reference value';
else,                                 q.declared = 'not declared';
end
q.isReference = strcmp(q.quantity, 'requested') && strcmp(q.source, 'input') && q.value_deg == 0 && ...
                strcmp(q.law, 'linear') && ~strcmp(q.declared, 'named');
q.text = sprintf('%s mean incidence %+.4g deg', q.quantity, q.value_deg);
if strcmp(q.source, 'D7 bound'), q.text = [q.text ', set by the D7 bound (HYPOTHESIS)'];
elseif strcmp(q.declared, 'reference value'), q.text = [q.text ', reference procedure'];
elseif strcmp(q.declared, 'named'), q.text = [q.text ', manual, basis: ' basis];
elseif strcmp(q.declared, 'switch'), q.text = [q.text ', prescribed (EXPERIMENT)'];
else, q.text = [q.text ', manual, origin ' ifelse_(strcmp(q.declared, 'independent'), 'declared independent of D7', 'not declared')];
end
if strcmp(q.law, 'generated'), q.text = [q.text '; inlet sized with generated angles (derivation)']; end
end

function s = ifelse_(c, a, b), if c, s = a; else, s = b; end, end
