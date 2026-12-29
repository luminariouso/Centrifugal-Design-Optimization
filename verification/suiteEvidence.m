function R = suiteEvidence(txt, suite, isOct)
% SUITEEVIDENCE  Does the printed text of a test suite show what it should?
%
%   R = suiteEvidence(txt, suite, isOct)
%
% Reads text only; runs nothing. Absence of an error is not evidence that a
% suite ran to its end, and a low number of failures can hide tests that
% never ran. Therefore every point is compared with an EXPECTED value:
%   completion   the last line is 'COMPLETED <suite>', exactly once
%   counts       pass, FAIL, skip and MISS as in the table below
%   skips        exactly the named ones: ER-18 in Octave, none in MATLAB
%   failures     each known failure exactly once, no other
% The table belongs to this revision. Whoever adds a test changes the count
% here in the same commit and says why. MISS is a design finding, not a failed test.
%
% OUTPUT R  counts pass, fail, skip, miss; complete; known, other, skipped,
%   findings (cell arrays of names); problems (empty if all is as expected).
T = {'runTests',        162, 2, 1, 0                                    % GNU Octave: pass, FAIL, skip, MISS
     'testSourceForms',  49, 0, 0, 1
     'testInletChecks',  99, 0, 0, 3};
want = [T{strcmp(T(:,1), suite), 2:5}];  skips = {};
if isempty(want), error('suiteEvidence: unknown suite %s', suite); end
if strcmp(suite, 'runTests')
    if isOct, skips = {'ER-18 string-key test (MATLAB only; Octave has no string class)'};
    else, want = want + [1 0 -1 0]; end                                 % MATLAB runs ER-18 instead of skipping it
end
known = {};
if strcmp(suite, 'runTests')
    known = {'jetcat: DESIGN: flow passes geometric throat (margin > 0)', 'nasa: DESIGN: flow passes geometric throat (margin > 0)'};
end
R = struct('pass', 0, 'fail', 0, 'skip', 0, 'miss', 0, 'complete', false, 'known', {{}}, 'other', {{}}, 'skipped', {{}}, 'findings', {{}}, 'problems', {{}});
L = strtrim(strsplit(strrep(txt, char(13), ''), char(10)));  L = L(~cellfun(@isempty, L));  cs = '';
for q = 1:numel(L)
    h = regexp(L{q}, '^\[(jetcat|nasa)\]$', 'tokens', 'once');  if ~isempty(h), cs = h{1}; end
    t = regexp(L{q}, '^(pass|FAIL|skip|MISS)\s+(.*)$', 'tokens', 'once');
    if isempty(t), continue; end
    switch t{1}
        case 'pass', R.pass = R.pass + 1;
        case 'skip', R.skip = R.skip + 1;  R.skipped{end+1} = t{2};
        case 'MISS', R.miss = R.miss + 1;  R.findings{end+1} = t{2};
        case 'FAIL'
            R.fail = R.fail + 1;  n = t{2};  if ~isempty(cs) && strncmp(n, 'DESIGN:', 7), n = [cs ': ' n]; end
            if any(strcmp(n, known)), R.known{end+1} = n; else, R.other{end+1} = n; end
    end
end
mark = ['COMPLETED ' suite];
R.complete = ~isempty(L) && strcmp(L{end}, mark) && sum(strcmp(L, mark)) == 1;
p = {};
if ~R.complete, p{end+1} = 'did not reach its last line'; end
have = [R.pass R.fail R.skip R.miss];  n = {'pass', 'FAIL', 'skip', 'MISS'};
for k = 1:4, if have(k) ~= want(k), p{end+1} = sprintf('%s %d, expected %d', n{k}, have(k), want(k)); end, end %#ok<AGROW>
for k = 1:numel(known)
    c = sum(strcmp(R.known, known{k}));  if c ~= 1, p{end+1} = sprintf('known failure seen %d times, expected once: %s', c, known{k}); end %#ok<AGROW>
end
for k = 1:numel(R.other), p{end+1} = ['NEW failure: ' R.other{k}]; end %#ok<AGROW>
if ~isequal(sort(R.skipped), sort(skips)), p{end+1} = ['skipped tests are not the expected ones: ' strjoin([R.skipped, {'(end)'}], '; ')]; end
R.problems = p;
end
