function pass = testInletChecks(varargin)
% TESTINLETCHECKS  Tests of the inlet checks, of the separated status and of
% the baseline comparison (docs/12).
%
%   pass = testInletChecks()                       about 5 minutes in Octave
%   pass = testInletChecks('Mode3', false)         without the mode 3 case
%   pass = testInletChecks('Integration', false)   without the two runs of the
%                                                  other suites on damaged copies
%
% Uses no stored numbers of its own. Damaged baselines are temporary copies;
% the five real files are read only, and their bytes are compared before
% and after. Lines marked MET or MISS are findings about a design, not tests.
p = inputParser;
p.addParameter('Mode3', true);
p.addParameter('Integration', true);
p.parse(varargin{:});
here = fileparts(mfilename('fullpath'));  addpath(here);  addpath(fullfile(here, 'verification'));
ws = warning('off', 'all');
files = {'testReference.mat', 'testReference_2026-11-24.mat', 'testReference_2026-12-05.mat', ...
         'testReference_legacy.mat', 'testReference_sourceForms.mat'};
before = cellfun(@(f) bytes(fullfile(here, f)), files, 'UniformOutput', false);
pass = true;  deg = pi/180;
S  = sourceOptions('D1', 'D2', 'D3', 'D4', 'D6');                       % the published forms with the D6 taper
z14 = {'opts.outer.Zforce', 14};
fprintf('\n=== INLET, STATUS AND BASELINE TESTS ===\n');

% ------------------------------------------ requested against generated --
fprintf('\n[requested and generated incidence]\n');
dC = run_(1, [S, z14]);                                                  % control, D7 off
d1 = run_(1, [S, sourceOptions('D7'), z14]);
set = {'control, mode 1, D7 off', dC; 'D7, mode 1', d1};
if p.Results.Mode3
    d3 = run_(3, [S, sourceOptions('D7')]);  set(3,:) = {'D7, mode 3, PR 3.600', d3};
end
for q = 1:size(set, 1)
    d = set{q,2};  ck = d.checks.incidenceLimit.check;  le = d.checks.leadingEdge.station(2);  st = d.inlet.state;
    % right sides again from the flow state, by hand
    T0r = st.T1 + st.W1m^2/(2*d.gas.cp);  a = sqrt((d.gas.gamma - 1)*d.gas.cp*2*T0r/(d.gas.gamma + 1));
    lhs = [cos(-d.cfg.opts.inlet.alpha1p_bar_deg*deg + d.inlet.i1_bar_deg*deg), cos(le.beta_real)];
    rhs = 1.2*[st.W1m, st.Cm1]/a;  ok = abs(le.r - d.inlet.r1m) < 1e-15;
    for k = 1:2
        ok = ok && abs(ck(k).rhs - rhs(k)) < 1e-12 && abs(ck(k).lhsRequested - lhs(1)) < 1e-12 && abs(ck(k).lhsGenerated - lhs(2)) < 1e-12 && ...
             abs(ck(k).residualRequested - (lhs(1) - rhs(k))) < 1e-12 && abs(ck(k).residualGenerated - (lhs(2) - rhs(k))) < 1e-12 && ...
             ck(k).passRequested == (lhs(1) >= rhs(k)*(1 - 1e-9)) && ck(k).passGenerated == (lhs(2) >= rhs(k)*(1 - 1e-9));
    end
    pass = check(pass, [set{q,1} ': both sides, residuals and flags equal a hand calculation'], ok);
    pass = check(pass, [set{q,1} ': printed bound above 1 stays visible as unattainable'], ck(1).rhs > 1 && ~ck(1).attainable && ~ck(1).passRequested && ~ck(1).passGenerated);
    fprintf('  %s  %s, generated blade: %.5f against %.5f, residual %+.5f, geometric margin %+.3f %%\n', pick(ck(2).passGenerated, 'MET ', 'MISS'), ...
            set{q,1}, ck(2).lhsGenerated, ck(2).rhs, ck(2).residualGenerated, 100*d.throat.margin_geo);
end
pass = check(pass, 'D7 on: requested angle meets the hypothetical bound', d1.checks.incidenceLimit.check(2).passRequested);
sC = designStatus(dC);
pass = check(pass, 'D7 off: a missed bound changes neither the gate nor the status (no universal constraint)', ...
             ~sC.incidence(2).passRequested && ~any(strcmp({dC.accept.items.kind}, 'hypothesis')) && isempty(sC.hypotheses) && ...
             ~any(~cellfun(@isempty, strfind(sC.violations, 'bound'))));

% ------------------------------------------------ status and its spread --
fprintf('\n[status, sweeps, reports, exports]\n');
s1 = designStatus(d1);
pass = check(pass, 'status: converged, throat open, exploratory, not accepted, not rankable', ...
             s1.converged && s1.throatOK && s1.exploratory && ~s1.accepted && ~s1.rankable && isnan(s1.eta_p_rank) && isfinite(s1.eta_p_exploratory));
pass = check(pass, 'status: the label of the earlier rules is kept for old results', strcmp(s1.labelBefore, 'accepted') && strcmp(s1.label, 'exploratory, rests on a HYPOTHESIS'));
pass = check(pass, 'gate: requested and generated are two separate items, outside the ordinary verdict', ...
             d1.accept.ok && ~d1.accept.hypothesisOK && numel(d1.accept.hypothesisFailed) == 1 && sum(strcmp({d1.accept.items.kind}, 'hypothesis')) == 2);
open12 = [S, z14, {'opts.inlet.i1_bar_deg', 12}];                        % ordinary design with an open throat: a plain manual input
dO = run_(1, open12);  sO = designStatus(dO);
pass = check(pass, 'control: a plain manual incidence with an open throat is accepted and rankable', sO.accepted && sO.rankable && sO.eta_p_rank == dO.stage.eta_p_stage);
i7 = d1.inlet.i1_bar_deg;
sA = designStatus(run_(1, [S, z14, {'opts.inlet.i1_bar_deg', round(100*i7)/100}]));
pass = check(pass, 'copied D7 angle, rounded, origin not declared: recognised, not rankable', sA.exploratory && ~sA.rankable && ~isempty(sA.hypotheses));
sB = designStatus(run_(1, [S, z14, {'opts.inlet.i1_bar_deg', 8.98, 'opts.inlet.i1_basis', 'D7 bound, frozen target'}]));
pass = check(pass, 'copied D7 angle, origin declared: origin visible, not rankable', ~sB.rankable && ~isempty(strfind(sB.hypotheses{1}, 'frozen target')));
dI = run_(1, [S, z14, {'opts.inlet.i1_bar_deg', i7, 'opts.inlet.i1_basis', 'independent'}]);  sI = designStatus(dI);
pass = check(pass, 'same angle declared independent: rankable, with a notice', sI.rankable && numel(dI.notices) == 1);

b7 = [{'model', 'jetcat', 'opts.export.writeSurfaces', false}, S, sourceOptions('D7'), z14];
W = [];  evalc('W = sweep(''opts.diffuser.k'', [0.009 0.010], ''Plot'', false, ''Verbose'', false, ''Base'', b7);');
pass = check(pass, 'sweep: hypothesis designs never carry a ranking value', all(isnan(W.eta_p_rank)) && ~any(W.accepted) && ~any(W.rankable));
pass = check(pass, 'sweep: exploratory list is separate, labelled and complete', ...
             all(W.exploratory) && all(isfinite(W.eta_p_exploratory)) && all(cellfun(@numel, W.restsOn) == 1) && all(W.i1_generated < W.i1_requested - 2));
bO = [{'model', 'jetcat', 'opts.export.writeSurfaces', false}, S, z14];
% one list of points: an ordinary open design and the D7 angle copied into it
csv = [tempname() '.csv'];  R = [];
evalc('R = sensitivityStudy(''opts.inlet.i1_bar_deg'', [i7 12], ''Plot'', false, ''CSV'', csv, ''Quiet'', true, ''Base'', bO);');
pass = check(pass, 'sensitivityStudy: ranking holds the ordinary design only, exploratory one listed apart', isequal(R.rank, 2) && isequal(R.rank_exploratory, 1));
t = fileread(csv);  delete(csv);
pass = check(pass, 'sensitivityStudy: CSV names the hypothesis and the ranking eligibility', ...
             ~isempty(strfind(t, 'rankable,exploratory,rests_on')) && ~isempty(strfind(t, 'exploratory, rests on a HYPOTHESIS')));
t = '';  t = evalc('meanlineReport(d1, ''Sections'', {''checks'', ''accept''})');
pass = check(pass, 'report: exploratory, not accepted, not eligible, both angles shown', ...
             ~isempty(strfind(t, 'EXPLORATORY, NOT ACCEPTED')) && ~isempty(strfind(t, 'eligible for ranking no')) && ...
             ~isempty(strfind(t, 'requested +5.83, generated blade +3.06')) && ~isempty(strfind(t, 'unattainable')));

xd = tempname();
out = {'opts.export.dir', xd, 'opts.export.writeCSV', true, 'opts.export.writeBladeGen', true};
dX = run_(1, [S, sourceOptions('D7'), z14, out]);
note = fullfile(xd, 'EXPLORATORY_impeller', 'EXPLORATORY_reasons.txt');
pass = check(pass, 'export: exploratory geometry goes to EXPLORATORY_<name> only, with the reasons', ...
             dX.exportExploratory && ~dX.exportRejected && exist(note, 'file') == 2 && exist(fullfile(xd, 'impeller.rtzt'), 'file') ~= 2 && ...
             exist(fullfile(xd, 'EXPLORATORY_impeller', 'impeller.rtzt'), 'file') == 2);
t = '';  if exist(note, 'file') == 2, t = fileread(note); end
pass = check(pass, 'export: the note names the hypothesis and both angles', ~isempty(strfind(t, 'HYPOTHESIS: incidence set by')) && ~isempty(strfind(t, 'of the generated blade +3.06')));
dN = run_(1, [S, sourceOptions('D7'), z14, out, {'opts.export.dir', [xd '_n'], 'opts.accept.onFail', 'none'}]);
pass = check(pass, 'export: onFail = none writes nothing for an exploratory design', dN.exportSuppressed && exist([xd '_n'], 'dir') ~= 7);
dG = run_(1, [open12, out, {'opts.export.dir', [xd '_g']}]);
pass = check(pass, 'export: control, an accepted design goes to the ordinary folder', ~dG.exportExploratory && exist(fullfile([xd '_g'], 'impeller.rtzt'), 'file') == 2);
for f = {xd, [xd '_g']}, if exist(f{1}, 'dir') == 7, rmtree(f{1}); end, end

% ---------------------------------------------------- inlet experiment --
fprintf('\n[inlet experiment, off by default]\n');
c0 = meanlineConfig(1, 'model', 'jetcat');  x = c0.opts.experiment;
pass = check(pass, 'experiment is off by default', strcmp(x.inletAngleLaw, 'linear') && strcmp(x.generatedTarget, 'off') && isnan(x.generatedIncidence_deg) && isempty(c0.opts.inlet.i1_basis));
in = dC.inlet;  st = in.state;
ruled = @(f, bh, bs, r) atan(((1-f).*tan(bh) + f.*r.*tan(bs))./((1-f) + f.*r));
le = dC.checks.leadingEdge;  f = (in.r1m - in.r1h)/(in.r1s - in.r1h);  r = le.sPrime(2)/le.sPrime(1);
pass = check(pass, 'generated tangent = slope- and length-weighted mean of the end tangents (0.01 deg)', abs(ruled(f, in.beta1h, in.beta1s, r) - le.station(2).beta_real) < 0.01*deg);
pass = check(pass, 'hub and shroud: incidence ratio 0.25 kept (Schiff 3.55, Aungier 1995 p. 4)', abs(in.i1s/in.i1h - 0.25) < 1e-12);
E0 = [S, z14, {'opts.experiment.generatedTarget', 'prescribed', 'opts.experiment.generatedIncidence_deg', 0}];
dP = run_(1, E0);                    dQ = run_(1, [E0, {'opts.experiment.inletAngleLaw', 'generated'}]);
e = dP.inlet.experiment;  g = dQ.inlet.experiment;
pass = check(pass, 'prescribed generated incidence reached (1e-8 deg), requested one differs', ...
             e.converged && g.converged && abs(dP.checks.leadingEdge.station(2).i_real) < 1e-8*deg && abs(dQ.checks.leadingEdge.station(2).i_real) < 1e-8*deg && e.i1_requested_deg > 1);
pass = check(pass, 'every ratio kept: i1s/i1h = 0.25 in the experiment too', abs(dQ.inlet.i1s/dQ.inlet.i1h - 0.25) < 1e-12);
k = dQ.checks.leadingEdge.continuity;  j = dP.checks.leadingEdge.continuity;
pass = check(pass, 'inlet sized with the generated angles: angle-law part of the continuity residual gone (2e-5)', abs(k.angleLaw) < 2e-5 && abs(j.angleLaw) > 1e-3);
pass = check(pass, 'and the equal-area radius of the generated blade is the design mean radius (2e-6 m)', abs(k.r1m_real - k.r1m) < 2e-6 && abs(j.r1m_real - j.r1m) > 1e-5);
% independent: integrate the net area of that inlet with quadrature
in = dQ.inlet;  st = in.state;  r = g.q;  tk = @(f) in.tB1*(1 + (in.taperRatio - 1)*f);
A = quadgk(@(y) 2*pi*y - 14*tk((y - in.r1h)/(in.r1s - in.r1h))./cos(ruled((y - in.r1h)/(in.r1s - in.r1h), in.beta1h, in.beta1s, r)), in.r1h, in.r1s);
fineQ = run_(1, [E0, {'opts.experiment.inletAngleLaw', 'generated', 'opts.inlet.Nslice', 640}]);
pass = check(pass, 'continuity closes by independent quadrature, residual falls with the slice count', ...
             abs(st.rho1*st.Cm1*A/0.9 - 1) < 1e-3 && abs(fineQ.checks.leadingEdge.continuity.total) < 0.2*abs(k.total));
dU = run_(1, [S, z14, {'opts.experiment.generatedTarget', 'D7bound'}]);  ck = dU.checks.incidenceLimit.check(2);  sU = designStatus(dU);
pass = check(pass, 'updated D7 target: generated blade meets the bound of its own final state, still a hypothesis', ...
             ck.passGenerated && abs(ck.residualGenerated) < 1e-9 && ~isempty(sU.hypotheses) && ~sU.rankable);
pass = check(pass, 'updated target differs from the frozen one', abs(dU.inlet.experiment.target_deg - i7) > 0.01);
sP = designStatus(run_(1, [E0(1:end-1), {9}]));
pass = check(pass, 'prescribed target, throat open: exploratory EXPERIMENT, not rankable', sP.exploratory && ~sP.rankable && ~isempty(sP.experiments));
% failure handling
dF = run_(1, [E0, {'opts.experiment.maxPass', 2}]);  cF = dF.bladeCount.candidates;  sF = designStatus(dF);
pass = check(pass, 'exhausted: reported as not converged with the reason and residual, not ranked', ...
             ~sF.converged && isnan(sF.eta_p_rank) && strcmp(cF.reason, 'generated-incidence iteration exhausted') && abs(dF.inlet.experiment.resInc) > 1e-10);
dF = run_(1, [E0(1:end-1), {26}]);  sF = designStatus(dF);
pass = check(pass, 'target out of reach: stopped at the +-25 deg guard, reported', ~sF.converged && ~isempty(strfind(dF.bladeCount.candidates.reason, 'left +-25 deg')));
dF = run_(1, [S, {'opts.experiment.generatedTarget', 'D7bound', 'opts.inlet.alpha1p_bar_deg', 40, 'opts.outer.Zforce', 14}]);  sF = designStatus(dF);
pass = check(pass, 'hypothetical bound above 1: reported unattainable, not clipped', ~sF.converged && ~isempty(strfind(dF.bladeCount.candidates.reason, 'not attainable')));
bad = 0;  wrong = {{'opts.experiment.generatedTarget', 'prescribed'}, {'opts.experiment.generatedIncidence_deg', 0}, {'opts.experiment.inletAngleLaw', 'typo'}, ...
                   {'opts.experiment.generatedTarget', 'D7bound', 'opts.source.incidenceLimit', 'meridionalHypothesis'}};
for q = 1:numel(wrong), try, meanlineConfig(1, 'model', 'jetcat', S{:}, wrong{q}{:}); catch, bad = bad + 1; end, end
try, meanlineConfig(1, 'model', 'jetcat', 'opts.experiment.inletAngleLaw', 'generated'); catch, bad = bad + 1; end
pass = check(pass, 'incomplete, misspelt or conflicting experiment settings are rejected', bad == 5);

% ------------------------------------------------- damaged baselines --
fprintf('\n[baseline comparison]\n');
w = struct('a', struct('x', 1, 'y', 2), 'b', struct('x', 3, 'y', 4));  rq = struct('a', {{'x', 'y'}}, 'b', {{'x', 'y'}});
cmp = @(g, w) compareReference(g, w, rq, 1e-6, {});
pass = check(pass, 'identical values pass, a change above the tolerance fails', cmp(w, w) && ~cmp(setf(w, 'a', 'x', 1 + 2e-6), w) && cmp(setf(w, 'a', 'x', 1 + 5e-7), w));
v = {NaN, Inf, -Inf, 1i, [1 2], [], 'text'};  nm = {'NaN', 'Inf', '-Inf', 'complex', 'vector', 'empty', 'text'};  ok = true(2, numel(v));
for q = 1:numel(v), ok(1,q) = ~cmp(setf(w, 'b', 'y', v{q}), w);  ok(2,q) = ~cmp(w, setf(w, 'b', 'y', v{q})); end
pass = check(pass, ['caught in the results: ' strjoin(nm, ', ')], all(ok(1,:)));
pass = check(pass, 'the same caught in the baseline', all(ok(2,:)));
m = setf(w, 'b', 'y', NaN);
pass = check(pass, 'NaN on both sides is not agreement', ~cmp(m, m));
m = w;  m.b = rmfield(m.b, 'y');
pass = check(pass, 'missing field caught on either side', ~cmp(m, w) && ~cmp(w, m));
pass = check(pass, 'missing case caught on either side', ~cmp(rmfield(w, 'b'), w) && ~cmp(w, rmfield(w, 'b')));
m = setf(w, 'a', 'old', 7);
pass = check(pass, 'extra value in the baseline: error unless it is a named exception', ~cmp(w, m) && compareReference(w, m, rq, 1e-6, {'old'}));
[ref, why] = loadReference(fullfile(tempdir(), 'no_such_baseline.mat'));
pass = check(pass, 'missing file: reported, nothing created', isempty(ref) && ~isempty(strfind(why, 'MISSING')) && exist(fullfile(tempdir(), 'no_such_baseline.mat'), 'file') ~= 2);
if p.Results.Integration
    fd = tempname();  mkdir(fd);
    for q = 2:5, copyfile(fullfile(here, files{q}), fd); end             % testReference.mat stays missing
    damage(fullfile(fd, files{2}), @(r) setf(r, 'jetcat', 'P02', NaN));
    damage(fullfile(fd, files{3}), @(r) setf(r, 'nasa', 'K', []));
    damage(fullfile(fd, files{4}), @(r) setf(r, 'jetcat', 'A_th', Inf));
    damage(fullfile(fd, files{5}), @(r) setf(r, 'D14', 'eta_p_stage', NaN));
    old = pwd();  cd(here);  t1 = '';  t2 = '';                          % runTests reads its files from the current folder
    try
        t1 = evalc('r1 = runTests(''FixtureDir'', fd, ''Mode3'', false);');  t2 = evalc('r2 = testSourceForms(''FixtureDir'', fd);');
    catch err
        fprintf('  %s\n', err.message);
    end
    cd(old);
    has = @(t, x) ~isempty(strfind(t, x));
    pass = check(pass, 'runTests on damaged copies: NaN, empty value, Inf and missing file all FAIL', ...
                 has(t1, '[jetcat] P02 in the baseline is not a finite') && has(t1, 'FAIL  [jetcat] corrections off') && ...
                 has(t1, '[nasa] K in the baseline is not a finite') && has(t1, 'FAIL  [nasa] all compat legacy') && ...
                 has(t1, '[jetcat] A_th in the baseline is not a finite') && has(t1, 'FAIL  [jetcat] legacy switches') && ...
                 has(t1, 'baseline file MISSING') && has(t1, 'FAIL  reference comparison'));
    pass = check(pass, 'undamaged cases of the same files still pass', has(t1, 'pass  [nasa] corrections off') && has(t1, 'pass  [jetcat] all compat legacy') && has(t1, 'pass  [nasa] legacy switches'));
    pass = check(pass, 'a comparison run creates no baseline', exist(fullfile(fd, files{1}), 'file') ~= 2);
    pass = check(pass, 'testSourceForms on a damaged copy: NaN FAILS', has(t2, '[D14] eta_p_stage in the baseline is not a finite') && has(t2, 'FAIL  source-form baseline'));
    rmtree(fd);
else
    fprintf('  skip  runs of the other suites on damaged copies (Integration = false)\n');
end
after = cellfun(@(f) bytes(fullfile(here, f)), files, 'UniformOutput', false);
pass = check(pass, 'the five real baseline files are byte for byte unchanged', isequal(before, after));
warning(ws);
fprintf('\n=== %s ===\n\n', pick(pass, 'ALL INLET, STATUS AND BASELINE TESTS PASS', 'FAILURES ABOVE'));
end

% ======================================================================
function d = run_(mode, x)
b = {'opts.export.writeCSV', false, 'opts.export.writeBladeGen', false, 'opts.export.writeSurfaces', false};
if mode == 1, b = [b, {'model', 'jetcat'}]; else, b = [b, {'m_dot', 0.9, 'PR', 3.6, 'opts.designPoint.r2max', 0.0635}]; end
d = [];  evalc('d = meanlineSolve(meanlineConfig(mode, b{:}, x{:}));');
end

function b = bytes(f)
fid = fopen(f, 'r');  if fid < 0, b = [];  return; end
b = fread(fid, Inf, 'uint8=>uint8');  fclose(fid);
end

function s = setf(s, c, f, v), s.(c).(f) = v; end

function damage(f, fun)
S = load(f);  reference = fun(S.reference);                             %#ok<NASGU>
if exist('OCTAVE_VERSION', 'builtin') ~= 0, save('-mat7-binary', f, 'reference'); else, save(f, 'reference', '-v7'); end
end

function rmtree(d)
if exist('OCTAVE_VERSION', 'builtin') ~= 0, confirm_recursive_rmdir(false, 'local'); end
rmdir(d, 's');
end

function pass = check(pass, nm, ok)
if ok, fprintf('  pass  %s\n', nm); else, fprintf('  FAIL  %s\n', nm);  pass = false; end
end

function s = pick(c, a, b), if c, s = a; else, s = b; end, end
