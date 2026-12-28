function S = matlabEvidence(outDir)
% MATLABEVIDENCE  Run the three test suites and store the evidence.
%
%   matlabEvidence()               logs in verification/results/matlab
%   matlabEvidence('some/folder')
%
% PURPOSE
%   Everything so far was run in GNU Octave. This script makes the evidence
%   for native MATLAB with one call (Octave works too, for a dry run). It
%   changes no code, no default and no baseline: every suite runs with its
%   full default options, and 'Update' is never passed.
%
% WRITES  one log per suite and summary.txt with
%   program, version, platform, Git commit, number of uncommitted files,
%   counts of pass, FAIL, skip and MISS (four different things: MISS is a
%   finding about a design, not a failed test), the two known failures by
%   name, any OTHER failure, whether ER-18 (string keys, MATLAB only) ran,
%   and whether the five baseline files are byte for byte unchanged.
% OUTPUT  struct S with the same content.
%
% The two known failures are 'DESIGN: flow passes geometric throat' for the
% JetCat and for the NASA preset: both choke with the package defaults.
here = fileparts(mfilename('fullpath'));  root = fileparts(here);
if nargin < 1 || isempty(outDir), outDir = fullfile(here, 'results', 'matlab'); end
if ~exist(outDir, 'dir'), mkdir(outDir); end
old = pwd;  back = onCleanup(@() cd(old)); %#ok<NASGU>
cd(outDir);  outDir = pwd;  cd(root);                    % the suites read their files from the current folder
isOct = exist('OCTAVE_VERSION', 'builtin') ~= 0;
S.program  = pick(isOct, 'GNU Octave', 'MATLAB');  S.version = version();  S.platform = computer();
S.date     = datestr(now, 'yyyy-mm-dd HH:MM:SS'); %#ok<TNOW1,DATST>
[x, t] = system('git rev-parse HEAD');       S.commit = pick(x == 0, strtrim(t), 'unknown: git not available');
[x, t] = system('git status --porcelain');   S.uncommitted = NaN;  if x == 0, S.uncommitted = sum(t == sprintf('\n')); end
files  = dir('testReference*.mat');  b0 = arrayfun(@(f) bytes(f.name), files, 'UniformOutput', false);
known  = {'jetcat: DESIGN: flow passes geometric throat (margin > 0)', 'nasa: DESIGN: flow passes geometric throat (margin > 0)'};
suites = {'runTests', 'testSourceForms', 'testInletChecks'};  other = {};  seen = {};
for k = 1:numel(suites)
    t0 = clock();  txt = ''; %#ok<CLOCK,NASGU>
    fprintf('%s ...\n', suites{k});
    txt = evalc(['try, ' suites{k} '(); catch stop_, fprintf(''\n  STOPPED %s\n'', stop_.message); end']);    % keeps the text up to a stop
    err = regexp(txt, '^  STOPPED (.*)$', 'tokens', 'once', 'lineanchors', 'dotexceptnewline');
    if isempty(err), err = ''; else, err = err{1}; end
    r = struct('name', suites{k}, 'seconds', etime(clock(), t0), 'error', err, ...
               'pass', tally(txt, 'pass'), 'fail', tally(txt, 'FAIL'), 'skip', tally(txt, 'skip'), 'miss', tally(txt, 'MISS')); %#ok<CLOCK,DETIM>
    S.suite(k) = r;
    L = strsplit(txt, sprintf('\n'));  cs = '';
    for q = 1:numel(L)
        h = regexp(L{q}, '^\[(jetcat|nasa)\]\s*$', 'tokens', 'once');  if ~isempty(h), cs = lower(h{1}); end
        f = regexp(L{q}, '^\s*FAIL\s+(.*)$', 'tokens', 'once');
        if ~isempty(f)
            nm = strtrim(f{1});  if ~isempty(cs) && strncmp(nm, 'DESIGN:', 7), nm = [cs ': ' nm]; end
            if any(strcmp(nm, known)), seen{end+1} = nm; else, other{end+1} = [suites{k} ': ' nm]; end %#ok<AGROW>
        end
    end
    if ~isempty(err), other{end+1} = [suites{k} ' stopped: ' err]; end %#ok<AGROW>
    if k == 1
        if ~isempty(regexp(txt, '^\s*pass\s+ER-18', 'once', 'lineanchors')),     S.ER18 = 'executed, pass';
        elseif ~isempty(regexp(txt, '^\s*FAIL\s+ER-18', 'once', 'lineanchors')), S.ER18 = 'executed, FAIL';
        else, S.ER18 = 'NOT executed (needs MATLAB string class)'; end
    end
    fid = fopen(fullfile(outDir, [suites{k} '.txt']), 'w');
    fprintf(fid, '# %s %s, %s, commit %s, uncommitted files %g, %s, %.0f s\n# %s();   full default options, no baseline update\n%s', ...
            S.program, S.version, S.platform, S.commit, S.uncommitted, S.date, r.seconds, suites{k}, txt);
    fclose(fid);
end
b1 = arrayfun(@(f) bytes(f.name), files, 'UniformOutput', false);
S.knownFailures = seen;  S.newFailures = other;  S.baselinesUnchanged = isequal(b0, b1);  S.baselineFiles = numel(files);
fid = fopen(fullfile(outDir, 'summary.txt'), 'w');
for f = [1 fid]
    fprintf(f, '%s %s, %s\ncommit %s, uncommitted files %g\n%s\n\n', S.program, S.version, S.platform, S.commit, S.uncommitted, S.date);
    for r = S.suite, fprintf(f, '%-18s pass %4d   FAIL %2d   skip %2d   MISS %2d (design findings)   %.0f s  %s\n', r.name, r.pass, r.fail, r.skip, r.miss, r.seconds, r.error); end
    fprintf(f, '\nER-18 string keys    : %s\n', S.ER18);
    fprintf(f, 'known failures       : %d of 2\n', numel(seen));  if ~isempty(seen), fprintf(f, '   %s\n', seen{:}); end
    fprintf(f, 'NEW failures         : %d\n', numel(other));      if ~isempty(other), fprintf(f, '   %s\n', other{:}); end
    fprintf(f, 'baseline files       : %d, %s\n', numel(files), pick(S.baselinesUnchanged, 'byte for byte unchanged', 'CHANGED'));
end
fclose(fid);
end

function n = tally(t, w), n = numel(regexp(t, ['^\s*' w '\s'], 'match', 'lineanchors')); end

function b = bytes(f), fid = fopen(f, 'r');  b = fread(fid, Inf, '*uint8');  fclose(fid); end

function s = pick(c, a, b), if c, s = a; else, s = b; end, end
