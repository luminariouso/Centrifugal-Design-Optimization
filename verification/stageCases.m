function [designs, names] = stageCases(names)
% STAGECASES  The solved wheels of docs/22 and docs/23, all at 0.90 kg/s,
% 73576 rpm and 127 mm with the source forms of sourceOptions('thesis').
%
%   [designs, names] = stageCases();                 all five
%   [designs, names] = stageCases({'64/8', '64/8 vaned'});
%
% Names: inlet flow angle / requested incidence [deg]. 'vaned': the package's
% existing option diffuserType = 'vaned' sizes the wheel, which gives another
% blade (diagnostic only). Nothing is exported.
if nargin < 1, names = {'62/8', '64/8', '62/10', '64/14', '64/8 vaned'}; end
s = sourceOptions('thesis');  ws = warning('off', 'all');  designs = cell(size(names));
for q = 1:numel(names)
    a = sscanf(names{q}, '%f/%f');  b = {'model', 'jetcat', 'N', 73576.15382, 'opts.inlet.alpha1p_bar_deg', a(1), 'opts.inlet.i1_bar_deg', a(2), ...
         'opts.export.writeCSV', false, 'opts.export.writeBladeGen', false, 'opts.export.writeSurfaces', false};
    if ~isempty(strfind(names{q}, 'vaned')), b = [b, {'diffuserType', 'vaned'}]; end %#ok<STREMP,AGROW>
    d = [];  evalc('d = meanlineSolve(meanlineConfig(1, b{:}, s{:}));');  designs{q} = d;
end
warning(ws);
end
