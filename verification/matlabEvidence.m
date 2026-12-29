function S = matlabEvidence(outDir)
% MATLABEVIDENCE  Run the three test suites and store the evidence.
%
%   matlabEvidence()               a fresh folder verification/results/matlab_<time>
%   matlabEvidence('some/folder')  must be new or empty: runs are never mixed
%
% PURPOSE
%   Everything so far was run in GNU Octave. This script makes the evidence
%   for native MATLAB with one call (Octave works too, for a dry run). It
%   changes no code, no default and no baseline: every suite runs with its
%   full default options, and 'Update' is never passed.
%
% WRITES  one log per suite, manifest.txt (SHA-256 of every package file)
%   and summary.txt with
%   program, version, platform, Git commit, changed and untracked files,
%   whether the files are those of the recorded candidate, file by file
%   (packageManifest.m with candidate_manifest.txt; works without Git),
%   counts of pass, FAIL, skip and MISS (four different things: MISS is a
%   finding about a design, not a failed test), each against the expected
%   number; whether each suite printed its last line; the skipped tests by
%   name; each known failure exactly once, and any OTHER failure
%   (suiteEvidence.m holds the expected values and is itself tested);
%   whether ER-18 (string keys, MATLAB only) ran, and the seven baseline
%   files by name and content, before and after (baselineCheck.m finds
%   missing, added and changed files).
%   At the end: the conditions for the default migration, each met or not.
%   Counts are not evidence of the revision; only the commit and the file
%   list are.
% OUTPUT  struct S with the same content.
%
% The two known failures are 'DESIGN: flow passes geometric throat' for the
% JetCat and for the NASA preset: both choke with the package defaults.
here = fileparts(mfilename('fullpath'));  root = fileparts(here);
if nargin < 1 || isempty(outDir), outDir = fullfile(here, 'results', ['matlab_' datestr(now, 'yyyymmdd_HHMMSS')]); end %#ok<TNOW1,DATST>
d = dir(outDir);                                          % empty if there is no such folder
if any(~ismember({d.name}, {'.', '..'}))
    error('matlabEvidence: %s is not empty. Give a new folder, so that files of two runs are never mixed.', outDir);
end
if ~exist(outDir, 'dir'), mkdir(outDir); end
old = pwd;  back = onCleanup(@() cd(old)); %#ok<NASGU>
addpath(here);  cd(outDir);  outDir = pwd;  cd(root);     % the suites read their files from the current folder
isOct = exist('OCTAVE_VERSION', 'builtin') ~= 0;
S.program  = pick(isOct, 'GNU Octave', 'MATLAB');  S.version = version();  S.platform = computer();
S.date     = datestr(now, 'yyyy-mm-dd HH:MM:SS'); %#ok<TNOW1,DATST>
[x, t] = system('git rev-parse HEAD');       S.commit = pick(x == 0, strtrim(t), headFile(root));
[S.fingerprint, S.fingerprintFiles] = packageFingerprint(root);
[x, t] = system('git status --porcelain --untracked-files=no');  S.uncommitted = NaN;  S.untracked = NaN;
if x == 0
    S.uncommitted = sum(t == sprintf('\n'));  [~, t] = system('git ls-files --others --exclude-standard');  S.untracked = sum(t == sprintf('\n'));
end
packageManifest('write', fullfile(outDir, 'manifest.txt'), root);  S.candidate = {'no candidate_manifest.txt in this package'};
if exist(fullfile(here, 'candidate_manifest.txt'), 'file') == 2, [~, S.candidate] = packageManifest('check', fullfile(here, 'candidate_manifest.txt'), root); end
[b0, S.baselinesBefore] = baselineCheck(root);
suites = {'runTests', 'testSourceForms', 'testInletChecks'};  other = {};  seen = {};  miss = {};  skipped = {};  problems = {};
tag = @(k, c) cellfun(@(t) [suites{k} ': ' t], c, 'UniformOutput', false);
for k = 1:numel(suites)
    t0 = clock();  txt = ''; %#ok<CLOCK,NASGU>
    fprintf('%s ...\n', suites{k});
    txt = evalc(['try, ' suites{k} '(); catch stop_, fprintf(''\n  STOPPED %s\n'', stop_.message); end']);    % keeps the text up to a stop
    err = regexp(txt, '^  STOPPED (.*)$', 'tokens', 'once', 'lineanchors', 'dotexceptnewline');
    if isempty(err), err = ''; else, err = err{1}; end
    R = suiteEvidence(txt, suites{k}, isOct);
    if ~isempty(err), R.other{end+1} = ['stopped: ' err];  R.problems{end+1} = ['stopped: ' err]; end
    r = struct('name', suites{k}, 'seconds', etime(clock(), t0), 'error', err, 'complete', R.complete, ...
               'pass', R.pass, 'fail', R.fail, 'skip', R.skip, 'miss', R.miss); %#ok<CLOCK,DETIM>
    S.suite(k) = r;  seen = [seen, tag(k, R.known)];  other = [other, tag(k, R.other)];  miss = [miss, tag(k, R.findings)]; %#ok<AGROW>
    skipped = [skipped, tag(k, R.skipped)];  problems = [problems, tag(k, R.problems)]; %#ok<AGROW>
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
[b1, S.baselinesAfter, B] = baselineCheck(root);
S.knownFailures = seen;  S.newFailures = other;  S.findings = miss;  S.skipped = skipped;  S.problems = problems;  S.baselinesOK = b0 && b1;  S.baselineFiles = numel(B);
S.conditions = {'native MATLAB', ~isOct
                'package files are those of the recorded candidate', isempty(S.candidate)
                'all three suites printed their last line, none stopped', all([S.suite.complete]) && all(cellfun(@isempty, {S.suite.error}))
                'counts, skipped tests and failures are exactly the expected ones', isempty(problems)
                'ER-18 executed and passed', strcmp(S.ER18, 'executed, pass')
                'seven baselines present and unchanged, no other, before and after', S.baselinesOK
                'each known throat failure exactly once, no other failure', isempty(other) && numel(seen) == 2 && numel(unique(seen)) == 2};
fid = fopen(fullfile(outDir, 'summary.txt'), 'w');
for f = [1 fid]
    fprintf(f, '%s %s, %s\n%s\ncommit %s\ntracked files changed %g, untracked files %g\n%d package files, fingerprint %d (packageFingerprint.m)\n', ...
            S.program, S.version, S.platform, S.date, S.commit, S.uncommitted, S.untracked, S.fingerprintFiles, S.fingerprint);
    fprintf(f, 'recorded candidate   : %s\n', pick(isempty(S.candidate), 'every package file is the same (SHA-256)', sprintf('%d differences', numel(S.candidate))));
    if ~isempty(S.candidate), fprintf(f, '   %s\n', S.candidate{:}); end
    fprintf(f, '\n');
    for r = S.suite, fprintf(f, '%-18s pass %4d   FAIL %2d   skip %2d   MISS %2d (design findings)   %.0f s  %s\n', r.name, r.pass, r.fail, r.skip, r.miss, r.seconds, r.error); end
    fprintf(f, '\nER-18 string keys    : %s\n', S.ER18);
    fprintf(f, 'known failures       : %d of 2\n', numel(seen));  if ~isempty(seen), fprintf(f, '   %s\n', seen{:}); end
    fprintf(f, 'skipped tests        : %d\n', numel(skipped));    if ~isempty(skipped), fprintf(f, '   %s\n', skipped{:}); end
    fprintf(f, 'NEW failures         : %d\n', numel(other));      if ~isempty(other), fprintf(f, '   %s\n', other{:}); end
    fprintf(f, 'not as expected      : %d (suiteEvidence.m)\n', numel(problems));  if ~isempty(problems), fprintf(f, '   %s\n', problems{:}); end
    fprintf(f, 'MISS, design findings: %d\n', numel(miss));       if ~isempty(miss), fprintf(f, '   %s\n', miss{:}); end
    fprintf(f, 'baseline files       : %d, %s\n', S.baselineFiles, pick(S.baselinesOK, 'the expected seven, unchanged before and after', 'NOT as expected'));
    if ~b0, fprintf(f, '   before: %s\n', S.baselinesBefore{:}); end
    if ~b1, fprintf(f, '   after : %s\n', S.baselinesAfter{:}); end
    fprintf(f, '\nconditions of the default migration (docs/13); the merge stays a human decision\n');
    for q = 1:size(S.conditions, 1), fprintf(f, '   %-8s %s\n', pick(S.conditions{q,2}, 'met', 'NOT MET'), S.conditions{q,1}); end
end
fclose(fid);
fprintf('\nwritten to %s\n', outDir);
if nargout == 0, clear S; end
end


function c = headFile(root)
% Commit from the files in .git, for a clone on a machine where MATLAB does
% not find the git program. A ZIP download has no .git folder.
c = 'unknown: no git program and no .git folder (see the fingerprint)';  g = fullfile(root, '.git');
if exist(fullfile(g, 'HEAD'), 'file') ~= 2, return; end
h = strtrim(fileread(fullfile(g, 'HEAD')));
if strncmp(h, 'ref: ', 5)
    ref = h(6:end);  f = fullfile(g, strrep(ref, '/', filesep));  k = fullfile(g, 'packed-refs');  h = '';
    if exist(f, 'file') == 2, h = strtrim(fileread(f));
    elseif exist(k, 'file') == 2
        t = regexp(fileread(k), ['^([0-9a-f]{40}) ' regexptranslate('escape', ref) '\s*$'], 'tokens', 'once', 'lineanchors');
        if ~isempty(t), h = t{1}; end
    end
end
if ~isempty(regexp(h, '^[0-9a-f]{40}$', 'once')), c = [h ' (read from .git; local changes not checked)']; end
end

function s = pick(c, a, b), if c, s = a; else, s = b; end, end
