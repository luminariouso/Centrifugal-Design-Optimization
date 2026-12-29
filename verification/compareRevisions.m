function n = compareRevisions(task, a, b, outFile)
% COMPAREREVISIONS  Exact numerical comparison of the results of two package folders.
%
%   compareRevisions('run', pkg, matFile)              solve ten JetCat cases with the code in pkg, save them
%   n = compareRevisions('compare', oldMat, newMat)    compare two such files, print to the screen
%   n = compareRevisions('compare', oldMat, newMat, outFile)
%
% THREE PARTS, kept apart:
%   1 the same configuration in both revisions. Every case names its
%     formulation (all five fields), so a change of defaults plays no part.
%   2 the ordinary defaults of each revision against the named case of the
%     OTHER revision that has the same effective options.
%   3 deliberate differences of the defaults: which options changed, and what the default
%     design then becomes. Listed, not counted.
% n = differing fields in parts 1 and 2. A default with no named
% counterpart counts as one difference. In parts 1 and 2 the finished
% options (cfg.opts) must be equal too, except the free text of labels.
%
% Compared is every numeric field of the inlet, outer loop, geometry,
% throat, stage, size correction, diffuser and tip transition that the old
% result has. EXACT NUMERICAL AGREEMENT is tested: ==, no tolerance, NaN
% equals NaN. Binary representations are not compared: -0 equals 0 here,
% and one NaN pattern equals another.
% Fields that only the new code has are not differences. This is a
% regression check between revisions, not a validation.
% Use one Octave or MATLAB session per 'run': no function of the other
% revision can then be left in memory. Example:
%   git worktree add ../old dab6c51
%   octave-cli --eval "addpath('verification'); compareRevisions('run', '../old', '/tmp/old.mat');"
%   octave-cli --eval "addpath('verification'); compareRevisions('run', pwd, '/tmp/new.mat');"
%   octave-cli --eval "addpath('verification'); compareRevisions('compare', '/tmp/old.mat', '/tmp/new.mat');"
n = [];
% Written out here, because older revisions do not know the names.
L = {'opts.source.shroudStations', 'rotatedX', 'opts.source.midArea', 'gross', 'opts.source.camberLength', 'fixedRatio', ...
     'opts.source.exitW2', 'alongBlade', 'opts.source.tipDistortion', 'area'};
T = {'opts.source.shroudStations', 'arcLength', 'opts.source.midArea', 'net', 'opts.source.camberLength', 'geometry', ...
     'opts.source.exitW2', 'triangle', 'opts.source.tipDistortion', 'work'};
C = {'mode 1, ordinary defaults', 1, {}, {}; 'mode 3, ordinary defaults', 3, {}, {}; ...
     'mode 1, legacy', 1, L, {};             'mode 3, legacy', 3, L, {}; ...
     'mode 1, D1-D4', 1, T, {};              'mode 3, D1-D4', 3, T, {}; ...
     'mode 1, D1-D4 + D5', 1, T, {'D5'};     'mode 1, D1-D4 + D6', 1, T, {'D6'}; ...
     'mode 1, D1-D4 + D6, D7', 1, T, {'D6','D7'}; 'mode 3, D1-D4 + D6, D7', 3, T, {'D6','D7'}};
if strcmpi(task, 'run')
    [R, info] = runAll(a, C); %#ok<ASGLU>
    save('-v7', b, 'R', 'info');
    return
end
A = load(a);  B = load(b);
fid = 1;  if nargin > 3, fid = fopen(outFile, 'w'); end
fprintf(fid, 'old: %s\nnew: %s\n', describe(A.info), describe(B.info));
fprintf(fid, '\n1 THE SAME NAMED CONFIGURATION IN BOTH REVISIONS\n');
n = 0;
for k = 3:size(C, 1), n = n + pair(fid, A.R{k}, B.R{k}, C{k,1}, C{k,1}); end
fprintf(fid, '\n2 ORDINARY DEFAULTS AGAINST THE NAMED CONFIGURATION WITH THE SAME OPTIONS\n');
for k = 1:2
    n = n + other(fid, A.R{k}, B.R, C, k, 'old', 'new');
    n = n + other(fid, B.R{k}, A.R, C, k, 'new', 'old');
end
fprintf(fid, 'total of parts 1 and 2: %d differing fields\n', n);
fprintf(fid, '\n3 DELIBERATE DIFFERENCES OF THE DEFAULTS (not counted above)\n');
x = optDiff(A.R{1}.opts, B.R{1}.opts, 'opts');
if isempty(x), fprintf(fid, '  no option differs\n'); else, fprintf(fid, '  %s\n', x{:}); end
q = {'speed [rpm]', '%.1f', @(d) d.N; 'blades', '%d', @(d) d.outer.ZI_round; 'blade loading BL', '%.4f', @(d) d.outer.BL; ...
     'stage PR', '%.4f', @(d) d.stage.PR_stage; 'exit width [mm]', '%.4f', @(d) 1e3*d.geom.b2geo; 'exit blade angle [deg]', '%.3f', @(d) d.outer.beta2*180/pi; ...
     'mean incidence, requested [deg]', '%+.3f', @(d) d.note.i_req*180/pi; 'mean incidence, generated [deg]', '%+.3f', @(d) d.note.i_gen*180/pi; ...
     'geometric margin [%]', '%+.2f', @(d) 100*d.throat.margin_geo; 'C_r A_th/A*, sizing angles', '%.4f', @(d) d.throat.CrRatio; ...
     'C_r A_th/A*, generated blade', '%.4f', @(d) d.note.CrGen; ...
     'eta_p stage', '%.5f', @(d) d.stage.eta_p_stage; 'eta_s stage', '%.5f', @(d) d.stage.eta_s_stage};
for k = 1:2
    [d, m] = compareStruct(res(A.R{k}), res(B.R{k}), 'design');
    fprintf(fid, '%s: %d of %d fields differ\n  %-32s %12s %12s\n', C{k,1}, d, m, 'quantity', 'old', 'new');
    for i = 1:size(q, 1), fprintf(fid, '  %-32s %12s %12s\n', q{i,1}, sprintf(q{i,2}, q{i,3}(A.R{k})), sprintf(q{i,2}, q{i,3}(B.R{k}))); end
    for z = {'old', A.R{k}.note; 'new', B.R{k}.note}.', fprintf(fid, '  status %s: %s | fails: %s\n', z{1}, z{2}.status, strjoin(z{2}.fails, '; ')); end
end
if fid ~= 1, fclose(fid); end
end

function d = pair(fid, x, y, nx, ny)
% One comparison: results by ==, and the finished options.
[d, m, txt] = compareStruct(res(x), res(y), 'design');
o = optDiff(x.opts, y.opts, 'opts');  t = nx;  if ~strcmp(nx, ny), t = [nx '  =  ' ny]; end
fprintf(fid, '%-62s %5d fields compared, %d differ; options: %d differ\n%s', t, m, d, numel(o), txt);
if ~isempty(o), fprintf(fid, '  %s\n', o{:}); end
d = d + numel(o);
end

function d = other(fid, x, R, C, k, me, you)
% The named case of the other revision with the options of these defaults.
for j = 3:size(C, 1)
    if C{j,2} == C{k,2} && isempty(optDiff(x.opts, R{j}.opts, 'opts'))
        d = pair(fid, x, R{j}, [C{k,1} ' (' me ')'], [C{j,1} ' (' you ')']);  return
    end
end
d = 1;  fprintf(fid, '%s (%s): no named configuration of the %s revision has these options\n', C{k,1}, me, you);
end

function r = res(x), r = rmfield(x, {'opts', 'note'}); end

function [R, info] = runAll(pkg, C)
h = pwd;  cd(pkg);  pkg = pwd;  v = fullfile(pkg, 'verification');  addpath(pkg);  addpath(v);     % the current folder wins over the path
if ~strcmp(fileparts(which('meanlineSolve')), pkg), error('compareRevisions:path', 'meanlineSolve is not taken from %s', pkg); end
q = {'opts.export.writeCSV', false, 'opts.export.writeBladeGen', false, 'opts.export.writeSurfaces', false};
w = warning('off', 'all');
R = cell(size(C, 1), 1);
for k = 1:size(C, 1)
    s = C{k,3};  if ~isempty(C{k,4}), s = [s, sourceOptions(C{k,4}{:})]; end, d = []; %#ok<AGROW,NASGU>
    if C{k,2} == 1, evalc('d = meanlineSolve(meanlineConfig(1, ''model'', ''jetcat'', q{:}, s{:}));');
    else, evalc('d = meanlineSolve(meanlineConfig(3, ''m_dot'', 0.9, ''PR'', 3.6, ''opts.designPoint.r2max'', 0.0635, q{:}, s{:}));'); end
    R{k} = struct('N', d.cfg.N, 'inlet', d.inlet, 'outer', d.outer, 'geom', d.geom, 'throat', d.throat, 'stage', d.stage, ...
                  'corr', d.corr, 'diffuser', d.diffuser, 'tipTransition', d.tipTransition, 'opts', d.cfg.opts);
    i = d.checks.leadingEdge.station(2);  t = designStatus(d);
    R{k}.note = struct('i_req', i.i_req, 'i_gen', i.i_real, 'CrGen', d.checks.CrRatio_real, 'status', t.label, 'fails', {d.accept.failed});   % for the table of part 3
end
[x, rev] = system('git rev-parse HEAD');  if x ~= 0, rev = 'no git revision'; end
[x, t] = system('git status --porcelain --untracked-files=no');  c = NaN;  if x == 0, c = sum(t == sprintf('\n')); end
info = struct('revision', strtrim(rev), 'changed', c);
warning(w);  cd(h);
end

function t = describe(i), t = sprintf('%s, tracked files changed: %g', i.revision, i.changed); end

function x = optDiff(a, b, name)
% Options that differ, as text. thickness_basis and i1_basis are labels.
x = {};  f = union(fieldnames(a), fieldnames(b));
for i = 1:numel(f)
    n = [name '.' f{i}];
    if any(strcmp(f{i}, {'thickness_basis', 'i1_basis'})), continue; end
    if ~isfield(a, f{i}), x{end+1} = [n ': only in the new revision']; continue; end %#ok<AGROW>
    if ~isfield(b, f{i}), x{end+1} = [n ': only in the old revision']; continue; end %#ok<AGROW>
    u = a.(f{i});  v = b.(f{i});
    if isstruct(u) && isstruct(v), x = [x, optDiff(u, v, n)]; %#ok<AGROW>
    elseif ~isequal(class(u), class(v)) || ~(isequal(u, v) || (isnumeric(u) && isequal(size(u), size(v)) && all(u(:) == v(:) | (isnan(u(:)) & isnan(v(:))))))
        x{end+1} = sprintf('%s: %s -> %s', n, txtOf(u), txtOf(v)); %#ok<AGROW>
    end
end
end

function t = txtOf(v), if ischar(v), t = v; elseif isnumeric(v) || islogical(v), t = mat2str(v); else, t = class(v); end, end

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
