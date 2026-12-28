function n = compareRevisions(task, a, b, outFile)
% COMPAREREVISIONS  Bit comparison of the results of two package folders.
%
%   compareRevisions('run', pkg, matFile)              solve seven JetCat cases with the code in pkg, save them
%   n = compareRevisions('compare', oldMat, newMat)    compare two such files, print to the screen
%   n = compareRevisions('compare', oldMat, newMat, outFile)
%
% Use one Octave or MATLAB session per 'run': no function of the other
% revision can then be left in memory. Compared is every numeric field of
% the inlet, outer loop, geometry, throat, stage, size correction,
% diffuser and tip transition that the old result has. No tolerance: one
% differing bit counts, NaN equals NaN. Fields that only the new code has
% are not differences. n = number of differing fields. This is a
% regression check between revisions, not a validation. Example:
%   git worktree add ../old c85c6a1
%   octave-cli --eval "addpath('verification'); compareRevisions('run', '../old', '/tmp/old.mat');"
%   octave-cli --eval "addpath('verification'); compareRevisions('run', pwd, '/tmp/new.mat');"
%   octave-cli --eval "addpath('verification'); compareRevisions('compare', '/tmp/old.mat', '/tmp/new.mat');"
n = [];
C = {'mode 1, defaults', 1, {}; 'mode 1, D1-D4', 1, {'D1','D2','D3','D4'}; ...
     'mode 1, D1-D5', 1, {'D1','D2','D3','D4','D5'}; 'mode 1, D1-D4 + D6', 1, {'D1','D2','D3','D4','D6'}; ...
     'mode 1, D1-D4 + D6, D7', 1, {'D1','D2','D3','D4','D6','D7'}; ...
     'mode 3, defaults', 3, {}; 'mode 3, D1-D4 + D6, D7', 3, {'D1','D2','D3','D4','D6','D7'}};
if strcmpi(task, 'run')
    [R, info] = runAll(a, C); %#ok<ASGLU>
    save('-v7', b, 'R', 'info');
    return
end
A = load(a);  B = load(b);
fid = 1;  if nargin > 3, fid = fopen(outFile, 'w'); end
fprintf(fid, 'old: %s\nnew: %s\n', describe(A.info), describe(B.info));
n = 0;
for k = 1:size(C, 1)
    [d, m, txt] = compareStruct(A.R{k}, B.R{k}, 'design');
    fprintf(fid, '%-26s %6d fields compared, %d differ\n%s', C{k,1}, m, d, txt);
    n = n + d;
end
fprintf(fid, 'total: %d differing fields\n', n);
if fid ~= 1, fclose(fid); end
end

function [R, info] = runAll(pkg, C)
h = pwd;  cd(pkg);  pkg = pwd;  v = fullfile(pkg, 'verification');  addpath(pkg);  addpath(v);     % the current folder wins over the path
if ~strcmp(fileparts(which('meanlineSolve')), pkg), error('compareRevisions:path', 'meanlineSolve is not taken from %s', pkg); end
q = {'opts.export.writeCSV', false, 'opts.export.writeBladeGen', false, 'opts.export.writeSurfaces', false};
w = warning('off', 'all');
R = cell(size(C, 1), 1);
for k = 1:size(C, 1)
    s = sourceOptions(C{k,3}{:}); d = []; %#ok<NASGU>
    if C{k,2} == 1, evalc('d = meanlineSolve(meanlineConfig(1, ''model'', ''jetcat'', q{:}, s{:}));');
    else, evalc('d = meanlineSolve(meanlineConfig(3, ''m_dot'', 0.9, ''PR'', 3.6, ''opts.designPoint.r2max'', 0.0635, q{:}, s{:}));'); end
    R{k} = struct('N', d.cfg.N, 'inlet', d.inlet, 'outer', d.outer, 'geom', d.geom, 'throat', d.throat, 'stage', d.stage, ...
                  'corr', d.corr, 'diffuser', d.diffuser, 'tipTransition', d.tipTransition);
end
[x, rev] = system('git rev-parse HEAD');  if x ~= 0, rev = 'no git revision'; end
info = struct('revision', strtrim(rev), 'hasHypotheses', isfield(d, 'hypotheses'), 'topFields', numel(fieldnames(d)));
warning(w);  cd(h);
end

function t = describe(i)
t = sprintf('%s, design has %d top-level fields, field "hypotheses" %d', i.revision, i.topFields, i.hasHypotheses);
end

function [n, m, txt] = compareStruct(a, b, name)
n = 0;  m = 0;  txt = '';
if isstruct(a)
    f = fieldnames(a);
    for i = 1:numel(f)
        if ~isstruct(b) || ~isfield(b, f{i}) || numel(a) ~= numel(b), n = n + 1;  m = m + 1;  txt = [txt sprintf('  %s.%s missing\n', name, f{i})]; continue; end %#ok<AGROW>
        for k = 1:numel(a)
            [d, q, t] = compareStruct(a(k).(f{i}), b(k).(f{i}), [name '.' f{i}]);
            n = n + d;  m = m + q;  txt = [txt t]; %#ok<AGROW>
        end
    end
elseif isnumeric(a) || islogical(a)
    m = 1;
    same = isequal(size(a), size(b)) && all(a(:) == b(:) | (isnan(a(:)) & isnan(b(:))));
    if ~same, n = 1;  txt = sprintf('  %s differs\n', name); end
end
end
