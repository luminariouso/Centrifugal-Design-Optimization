function a = sourceOptions(varargin)
% SOURCEOPTIONS  Name/value pairs for the named decisions.
%   a = sourceOptions('legacy')          the five forms used as defaults up to dab6c51
%   a = sourceOptions('thesis')          D1 to D4 together
%   a = sourceOptions('legacy', 'D1')    one change, counted from the legacy forms
%   a = sourceOptions('thesis', 'D6')    D1 to D4 with another item
%   d = meanlineSolve(meanlineConfig(1, 'model', 'jetcat', a{:}));
%
% RULE  Five fields of cfg.opts.source belong to the two formulations:
%                      legacy         thesis
%     shroudStations   rotatedX       arcLength    D1 (F1)
%     midArea          gross          net          D1 (F6)
%     camberLength     fixedRatio     geometry     D2
%     exitW2           alongBlade     triangle     D3
%     tipDistortion    area           work         D4
%   The result sets either all five or none of them. sourceOptions('D1')
%   alone is an error: the other three fields would depend on whatever the
%   package defaults are that day. formulationOf.m reads the forms back from a finished
%   configuration.
%
%   F1 and F6 are the two halves of D1. 'D1','D2','D3','D4' = 'thesis'.
%   D5 total pressure held at the tip transition ('massAngMom')
%   D6 SENSITIVITY CASE. Blade thickness in the passage 0.03 r2 at the hub and
%      0.01 r2 at the shroud: Casey & Robinson (2021) p. 649, an example in a
%      stress chapter. The leading edge at HALF of it is an ASSUMPTION of
%      this project. For r2 = 63.5 mm the blade at the shroud is 0.635 mm in
%      the passage and 0.3175 mm at the leading edge (blade thickness, not a
%      casing wall). No structural, vibration or manufacturing approval.
%      Uses the JetCat radius; 'D6', r2 for another one.
%   D7 meridional reading of Aungier (1995) eq (12): HYPOTHESIS
%   D5, D6 and D7 touch none of the five and may stand alone.
F = {'shroudStations', 'rotatedX',   'arcLength'
     'midArea',        'gross',      'net'
     'camberLength',   'fixedRatio', 'geometry'
     'exitW2',         'alongBlade', 'triangle'
     'tipDistortion',  'area',       'work'};
on = nan(1, 5);                                 % NaN not set, 0 legacy, 1 thesis
a = {};  q = 1;
while q <= numel(varargin)
    switch upper(varargin{q})
        case 'LEGACY', on(:) = 0;
        case 'THESIS', on(:) = 1;
        case 'F1', on(1) = 1;
        case 'F6', on(2) = 1;
        case 'D1', on(1:2) = 1;
        case 'D2', on(3) = 1;
        case 'D3', on(4) = 1;
        case 'D4', on(5) = 1;
        case 'D5', a = [a, {'opts.compat.diffuserInlet', 'massAngMom'}];
        case 'D6'
            r2 = 0.0635;
            if q < numel(varargin) && isnumeric(varargin{q+1}), r2 = varargin{q+1}; q = q + 1; end
            a = [a, {'opts.geom.ThicknessLaw', 'tapered', 'opts.geom.TaperRatio', 1/3, ...
                     'opts.inlet.tB1', 0.015*r2, 'opts.geom.tB2', 0.03*r2, ...
                     'opts.geom.thickness_basis', ['D6 SENSITIVITY CASE: passage values from a stress example (Casey & Robinson 2021, p. 649), ' ...
                                                   'leading edge at half of them is an assumption']}];
        case 'D7', a = [a, {'opts.source.incidenceLimit', 'meridionalHypothesis'}];
        otherwise, error('sourceOptions: unknown item %s', varargin{q});
    end
    q = q + 1;
end
if any(isnan(on)) && ~all(isnan(on))
    error('sourceOptions:base', ['sourceOptions: name the base first, for example sourceOptions(''legacy'', ''D1''). ' ...
          'Not set: %s.'], strjoin(F(isnan(on),1).', ', '));
end
if all(isnan(on)), return; end
s = cell(1, 10);
for k = 1:5, s{2*k-1} = ['opts.source.' F{k,1}];  s{2*k} = F{k, 2 + on(k)}; end
a = [s, a];
end
