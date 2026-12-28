function C = efficiencyComparison(settings, sweptPath)
% EFFICIENCYCOMPARISON  May the efficiencies of these designs be ranked?
%
%   C = efficiencyComparison(settings)              cell array of incidence
%   C = efficiencyComparison(settings, sweptPath)   settings, one per design
%
% PURPOSE
%   A design can pass every check and still not be comparable with another
%   one for a given objective. The package has no incidence-loss term, so
%   the computed efficiency hardly reacts to incidence. Sorting designs with
%   different incidence by efficiency would present that gap as a result.
%
% RULE. Efficiencies are comparable, as far as incidence goes, only if every
%   point of the study has the same incidence setting (incidenceSetting.m):
%   same prescribed quantity, same source, same angle law, same value within
%   1e-6 deg. All solved points count, not only the accepted ones, and so
%   does the swept input itself, because a point that failed to solve has no
%   setting. A study at one fixed incidence, zero or not, is comparable.
%
% NOT covered: different pressure ratio, thickness basis or blade count.
%   sensitivityStudy notes unequal PR separately.
%
% INPUT   settings{k} struct from incidenceSetting.m, [] where the solve
%         failed; sweptPath cfg path that the study varies, '' for none
% OUTPUT  C.allowed  logical
%         C.reason   why not, or at which setting the comparison holds
%         C.varies   what differs: cell array of text
C = struct('allowed', true, 'reason', '', 'varies', {{}});
if nargin < 2, sweptPath = ''; end
prefix = {'opts.inlet.i1_', 'opts.experiment.', 'opts.source.incidencelimit'};
if numel(settings) > 1 && any(cellfun(@(p) strncmpi(sweptPath, p, numel(p)), prefix))
    C.varies{end+1} = ['the swept input is an incidence setting (' sweptPath ')'];
end
s = settings(~cellfun(@isempty, settings));
if numel(s) > 1
    s = [s{:}];  v = [s.value_deg];
    f = {'quantity', 'prescribed quantity'; 'source', 'source of the incidence'; 'law', 'inlet angle law'};
    for k = 1:size(f, 1)
        u = unique({s.(f{k,1})});
        if numel(u) > 1, C.varies{end+1} = [f{k,2} ': ' strjoin(u, ' and ')]; end
    end
    if ~(max(v) - min(v) <= 1e-6)                        % written so that a NaN counts as different
        C.varies{end+1} = sprintf('mean incidence from %+.4g to %+.4g deg', min(v), max(v));
    end
    s = s(1);
elseif numel(s) == 1
    s = s{1};
end
C.allowed = isempty(C.varies);
if ~C.allowed
    C.reason = ['not ranked, the incidence setting varies (' strjoin(C.varies, '; ') ...
                ') and the model has no incidence loss, so efficiency cannot show an optimum'];
elseif isempty(s)
    C.reason = 'no solved design';
else
    C.reason = ['comparable at one incidence setting only: ' s.text];
end
end
