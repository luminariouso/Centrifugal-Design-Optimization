function result = verifySprint1Native()
% VERIFYSPRINT1NATIVE  Record the two native MATLAB suites and check D7.
% Open the repository root as the current folder. Put this file on the
% MATLAB path or in that folder. Run result = verifySprint1Native()
% Intended checkout c85c6a19dd4be0e0dd7f2c0023906cb1949e9c99
% The unchanged runTests suite includes the repository's existing presets.
% The two extra design runs use only the JetCat settings in solverVerification.

if exist('OCTAVE_VERSION', 'builtin') ~= 0
    error('verifySprint1Native:Runtime', 'This check requires native MATLAB.')
end
root = pwd;
needed = {'runTests.m', 'testSourceForms.m', 'meanlineConfig.m', ...
    'meanlineSolve.m', fullfile('verification', 'sourceOptions.m'), ...
    'testReference.mat', 'testReference_2026-12-05.mat', ...
    'testReference_2026-11-24.mat', 'testReference_legacy.mat', ...
    'testReference_sourceForms.mat'};
for k = 1:numel(needed)
    if exist(fullfile(root, needed{k}), 'file') ~= 2
        error('verifySprint1Native:Missing', ...
            'Open the complete checkout as the current folder. Missing %s', needed{k})
    end
end
if strcmpi(get(0, 'Diary'), 'on')
    error('verifySprint1Native:Diary', 'Finish the active MATLAB diary first.')
end
oldPath = path;
oldWarnings = warning;
oldDiary = get(0, 'DiaryFile');
result.log = [tempname '.txt'];
diary(result.log)
guard = onCleanup(@() restoreSession(root, oldPath, oldWarnings, oldDiary)); %#ok<NASGU>
addpath(fullfile(root, 'verification'), '-begin')
fprintf('Native MATLAB %s, %s, %s\n', version, computer, datestr(now, 31))
fprintf('Log file %s\n', result.log)
result.expected = 'c85c6a19dd4be0e0dd7f2c0023906cb1949e9c99';
fprintf('Intended checkout %s\n', result.expected)
result.revision = 'unverified';
if exist(fullfile(root, '.git'), 'dir') || exist(fullfile(root, '.git'), 'file')
    [rc, sha] = system('git rev-parse HEAD');
    if rc == 0
        result.revision = strtrim(sha);
        [st, changes] = system('git status --porcelain --untracked-files=no');
        if st ~= 0 || ~isempty(strtrim(changes))
            fprintf('WARNING  Tracked changes exist or Git status could not be checked.\n')
            fprintf('%s\n', changes)
        end
    end
end
fprintf('Local checkout %s\n', result.revision)
if ~strcmp(result.revision, result.expected)
    fprintf('WARNING  The intended revision could not be confirmed.\n')
end
for k = 1:5
    [~, name] = fileparts(needed{k});
    if ~strcmpi(which(name), fullfile(root, needed{k}))
        error('verifySprint1Native:Path', 'Unexpected MATLAB path for %s. Check which -all.', name)
    end
end

% Keep an ordinary false return distinct from an exception. Do not
% short-circuit after the first suite. No fixture update is requested.
suites = {'runTests', 'testSourceForms'};
for k = 1:numel(suites)
    name = suites{k};
    fprintf('\n=== %s ===\n', name)
    try
        ok = feval(name, 'Update', false);
        result.(name) = logical(ok);
        fprintf('Returned %d\n', ok)
    catch err
        result.(name) = [];
        result.([name 'Error']) = getReport(err, 'extended', 'hyperlinks', 'off');
        fprintf('ERROR  %s\n', result.([name 'Error']))
    end
    cd(root)
    warning(oldWarnings)
end
for mode = [1 3]
    name = sprintf('mode%d', mode);
    fprintf('\n=== JetCat Mode %d, D1-D4 + D6 + D7 hypothesis ===\n', mode)
    try
        result.(name) = checkIncidence(mode);
        disp(result.(name))
    catch err
        result.(name) = [];
        result.([name 'Error']) = getReport(err, 'extended', 'hyperlinks', 'off');
        fprintf('ERROR  %s\n', result.([name 'Error']))
    end
end
fprintf('\nReview both suite logs and both incidence checks. Log file %s\n', result.log)
end

function q = checkIncidence(mode)
opt = sourceOptions('D1', 'D2', 'D3', 'D4', 'D6', 'D7');
b = {'opts.export.writeCSV', false, 'opts.export.writeBladeGen', false, ...
    'opts.export.writeSurfaces', false};
if mode == 1
    b = [b, {'model', 'jetcat'}];
else
    b = [b, {'m_dot', 0.9, 'PR', 3.6, 'opts.designPoint.r2max', 0.0635}];
end
d = meanlineSolve(meanlineConfig(mode, b{:}, opt{:}));
st = designStatus(d);
L = d.checks.incidenceLimit;
le = d.checks.leadingEdge;
mid = le.station(2);
q.converged = d.converged.all;
q.packageAccepted = st.accepted;
q.rpm = d.cfg.N;
q.blades = d.outer.ZI_round;
q.stagePR = d.stage.PR_stage;
q.throatMarginPct = 100*d.throat.margin_geo;
q.requestedDeg = mid.i_req*180/pi;
q.generatedDeg = mid.i_real*180/pi;
q.printedBound = L.printed.bound;
q.hypothesisBound = L.meridional.bound;
q.requestedLHS = L.sinBeta1;
q.generatedLHS = cos(mid.beta_real);
q.requestedResidual = q.requestedLHS - q.hypothesisBound;
q.generatedResidual = q.generatedLHS - q.hypothesisBound;
q.areaResidualPct = 100*(le.metal.A_real/le.metal.A_need - 1);
if ~all(cellfun(@(x) isscalar(x) && isreal(x) && isfinite(x), struct2cell(q)))
    error('verifySprint1Native:Nonfinite', 'A reported quantity is nonfinite.')
end
q.requestedMeetsD7 = q.requestedLHS >= q.hypothesisBound*(1-1e-9);
q.generatedMeetsD7 = q.generatedLHS >= q.hypothesisBound*(1-1e-9);
fprintf('Hypothetical limit %.9f, requested %.9f, generated %.9f\n', ...
    q.hypothesisBound, q.requestedLHS, q.generatedLHS)
fprintf('The D7 diagnostics are separate from the geometric throat test.\n')
end

function restoreSession(root, oldPath, oldWarnings, oldDiary)
diary off
set(0, 'DiaryFile', oldDiary)
cd(root)
path(oldPath)
warning(oldWarnings)
end
