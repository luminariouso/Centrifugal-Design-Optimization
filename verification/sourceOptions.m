function a = sourceOptions(varargin)
% SOURCEOPTIONS  Name/value pairs that switch decisions on, by name.
%   a = sourceOptions('D1','D2','D3','D4')
%   a = sourceOptions('thesis')   the same four: candidate formulation of the thesis
%   D1 = F1 + F6 (stations, net mid area); F1 and F6 alone are accepted too.
%   D5 total pressure held at the tip transition ('massAngMom')
%   D6 SENSITIVITY CASE. Blade thickness in the passage 0.03 r2 at the hub and
%      0.01 r2 at the shroud: Casey & Robinson (2021) p. 649, an example in a
%      stress chapter. The leading edge at HALF of it is an ASSUMPTION of
%      this project. For r2 = 63.5 mm the blade at the shroud is 0.635 mm in
%      the passage and 0.3175 mm at the leading edge (blade thickness, not a
%      casing wall). No structural, vibration or manufacturing approval.
%      Uses the JetCat radius; 'D6', r2 for another one.
%   D7 meridional reading of Aungier (1995) eq (12): HYPOTHESIS
a = {};  q = 1;
while q <= numel(varargin)
    switch upper(varargin{q})
        case 'THESIS', a = [a, sourceOptions('D1', 'D2', 'D3', 'D4')];                                                                   %#ok<AGROW>
        case 'F1', a = [a, {'opts.source.shroudStations', 'arcLength'}];
        case 'F6', a = [a, {'opts.source.midArea', 'net'}];
        case 'D1', a = [a, {'opts.source.shroudStations', 'arcLength', 'opts.source.midArea', 'net'}];
        case 'D2', a = [a, {'opts.source.camberLength', 'geometry'}];
        case 'D3', a = [a, {'opts.source.exitW2', 'triangle'}];
        case 'D4', a = [a, {'opts.source.tipDistortion', 'work'}];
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
end
