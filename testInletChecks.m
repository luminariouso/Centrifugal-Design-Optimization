function pass = testInletChecks(varargin)
% TESTINLETCHECKS  Tests of the inlet checks, of the two terms of the
% requested incidence, of the separated status, of the rule that keeps
% efficiencies of different incidence out of a ranking, of the throat
% ratios, and of the baseline comparison (docs/12).
%
%   pass = testInletChecks()                       about 6 minutes in Octave
%   pass = testInletChecks('Mode3', false)         without the mode 3 case
%   pass = testInletChecks('Integration', false)   without the two runs of the
%                                                  other suites on damaged copies
%
% Uses no stored numbers of its own. Damaged baselines are temporary copies;
% the seven real files are read only. Their names and contents are checked
% before and after (verification/baselineCheck.m: missing, added, changed).
% Lines marked MET or MISS are findings about a design, not tests.
p = inputParser;
p.addParameter('Mode3', true);
p.addParameter('Integration', true);
p.parse(varargin{:});
here = fileparts(mfilename('fullpath'));  addpath(here);  addpath(fullfile(here, 'verification'));
ws = warning('off', 'all');
files = {'testReference.mat', 'testReference_2026-11-24.mat', 'testReference_2026-12-05.mat', ...
         'testReference_legacy.mat', 'testReference_sourceForms.mat', 'testReference_thesis.mat', 'testReference_mode3.mat'};
[ok0, before] = baselineCheck(here);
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

% ------------------------------------- the two terms of the incidence --
fprintf('\n[identity: requested incidence = endwall term + flow-angle term]\n');
dA = run_(1, [sourceOptions('thesis'), z14]);                            % D1-D4, zero requested
dW = run_(1, [sourceOptions('thesis'), z14, {'alpha1_deg', 15}]);        % with prewhirl: another curved flow angle
T = {'D1-D4, 0 deg requested', dA; 'D1-D4 + D6, D7', d1; 'D1-D4, prewhirl 15 deg', dW};
for q = 1:size(T, 1)
    in = T{q,2}.inlet;  le = T{q,2}.checks.leadingEdge.station(2);  st = in.state;
    t = incidenceTerms(in, in.r1m);
    pass = check(pass, [T{q,1} ': holds at the mean radius (1e-9 deg)'], abs(t.endwall + t.flow - le.i_req) < 1e-9*deg && abs(t.i_req - in.i1_bar_deg*deg) < 1e-9*deg);
    % interior station away from the mean, against the marched blade angles of the solver itself
    f = (in.r_span - in.r1h)/(in.r1s - in.r1h);  [~, j] = min(abs(f - 0.25));  fm = (in.r1m - in.r1h)/(in.r1s - in.r1h);
    iS = in.beta1_span(j) - atan((st.Cu1 - st.U1m/in.r1m*in.r_span(j))/st.Cm1);  s = incidenceTerms(in, in.r_span(j));
    pass = check(pass, sprintf('%s: holds at f = %.3f (mean at %.3f), against beta1_span', T{q,1}, f(j), fm), abs(f(j) - fm) > 0.2 && abs(s.i_req - iS) < 1e-9*deg);
    pass = check(pass, [T{q,1} ': NEGATIVE CONTROL, without the flow-angle term it fails at both'], abs(t.endwall - le.i_req) > deg && abs(s.endwall - iS) > deg);
    e = incidenceTerms(in, [in.r1h, in.r1s]);
    pass = check(pass, [T{q,1} ': the flow-angle term vanishes at hub and shroud'], all(abs(e.flow) < 1e-14) && abs(e.endwall(2) - 0.25*e.endwall(1)) < 1e-14);
end
% endwallIncidence alone, invented flow angles, no solver
aH = -30*deg;  aS = -68*deg;  fb = 0.6;  ch = (1-fb)*aH + fb*aS;  ok = true;  neg = true;
for k = [0.25 0.5 4]
    [ih, is] = endwallIncidence(aH, aS, -57*deg, 2*deg, 0, 1, fb, 'k', k);
    ok  = ok && abs(ih*(1 + fb*(k-1)) + (ch + 57*deg) - 2*deg) < 1e-12 && abs(is - k*ih) < 1e-14;
    neg = neg && abs(ih*(1 + fb*(k-1)) - 2*deg) > deg;
end
pass = check(pass, 'curved flow angle, three ratios k: endwallIncidence solves the full identity', ok);
pass = check(pass, 'the same: NEGATIVE CONTROL, the endwall term alone misses the request', neg);
ih = endwallIncidence(aH, aS, ch, 2*deg, 0, 1, fb);
pass = check(pass, 'straight flow angle: only then the endwall term alone is right', abs(ih*(1 - 0.75*fb) - 2*deg) < 1e-12);
[ih, is, bh, bs] = endwallIncidence(aH, aS, -57*deg, ch + 57*deg, 0, 1, fb);
in = dA.inlet;  st = in.state;  a = @(r) atan((st.Cu1 - st.U1m/in.r1m*r)/st.Cm1);  in.beta1h = a(in.r1h);  in.beta1s = a(in.r1s);
t = incidenceTerms(in, in.r1m);
pass = check(pass, 'hub incidence zero: no division by it, the flow-angle term remains', ...
             all(isfinite([ih is bh bs])) && abs(ih) < 1e-12 && t.endwall == 0 && isfinite(t.i_req) && abs(t.i_req) > deg);
le = dA.checks.leadingEdge;
pass = check(pass, 'generated = requested + (surface tangent - linear law), another effect than the flow-angle term', ...
             abs(le.station(2).i_real - le.station(2).i_req - (le.station(2).beta_real - le.station(2).beta_req)) < 1e-14 && le.gap_mean < -deg);

% ------------------------------------------------ status and its spread --
fprintf('\n[status, sweeps, reports, exports]\n');
s1 = designStatus(d1);
pass = check(pass, 'status: converged, throat open, exploratory, not accepted, not rankable', ...
             s1.converged && s1.throatOK && s1.exploratory && ~s1.accepted && ~s1.rankable && isnan(s1.eta_p_rank) && isfinite(d1.stage.eta_p_stage));
pass = check(pass, 'status: the label of the earlier rules is kept for old results', strcmp(s1.labelBefore, 'accepted') && strcmp(s1.label, 'exploratory, rests on a HYPOTHESIS'));
pass = check(pass, 'gate: requested and generated are two separate items, outside the ordinary verdict', ...
             d1.accept.ok && ~d1.accept.hypothesisOK && numel(d1.accept.hypothesisFailed) == 1 && sum(strcmp({d1.accept.items.kind}, 'hypothesis')) == 2);
open12 = [S, z14, {'opts.inlet.i1_bar_deg', 12}];                        % ordinary design with an open throat: a plain manual input
dO = run_(1, open12);  sO = designStatus(dO);  d6 = run_(1, [S, z14, {'opts.inlet.i1_bar_deg', 6}]);  s6 = designStatus(d6);
% EXPECTATION CHANGED 2026-12-28. Until then: '+12 deg is accepted AND rankable'.
pass = check(pass, 'manual +6 and +12 deg, no label: pass the checks and are accepted, but NOT rankable', ...
             dO.accept.ok && d6.accept.ok && sO.accepted && s6.accepted && ~sO.rankable && ~s6.rankable && isnan(sO.eta_p_rank) && isnan(s6.eta_p_rank));
pass = check(pass, 'the same: raw efficiency kept, reason given, origin shown as not declared', isfinite(dO.stage.eta_p_stage) && ...
             has_(sO.rankNote, 'no incidence loss') && strcmp(sO.incidenceSetting.declared, 'not declared') && numel(dO.notices) == 1 && isempty(sO.hypotheses));
x = dC;  x.throat.margin_geo = 0.05;  for q = 1:numel(x.accept.items), x.accept.items(q).ok = true; end,  x.accept.ok = true;  sR = designStatus(x);
pass = check(pass, 'zero requested, no label (throat opened by hand): reference setting, accepted and rankable', ...
             sR.incidenceSetting.isReference && sR.accepted && sR.rankable && sR.eta_p_rank == dC.stage.eta_p_stage && isempty(dC.notices));
i7 = d1.inlet.i1_bar_deg;
% EXPECTATION CHANGED 2026-12-28. Until then the closeness alone made it a hypothesis.
dA = run_(1, [S, z14, {'opts.inlet.i1_bar_deg', round(100*i7)/100}]);  sA = designStatus(dA);
pass = check(pass, 'copied D7 angle, rounded, no label: held as exploratory, NOT called a hypothesis, asks for the origin', sA.exploratory && ~sA.accepted && ~sA.rankable && ...
             isempty(sA.hypotheses) && numel(sA.undeclared) == 1 && has_(sA.label, 'NOT DECLARED') && has_(sA.undeclared{1}, 'chance or a copy'));
sB = designStatus(run_(1, [S, z14, {'opts.inlet.i1_bar_deg', 8.98, 'opts.inlet.i1_basis', 'D7 bound, frozen target'}]));
pass = check(pass, 'copied D7 angle, origin declared: origin visible, not rankable', ~sB.rankable && ~isempty(strfind(sB.hypotheses{1}, 'frozen target')));
dI = run_(1, [S, z14, {'opts.inlet.i1_bar_deg', i7, 'opts.inlet.i1_basis', 'independent'}]);  sI = designStatus(dI);
% EXPECTATION CHANGED 2026-12-28. Until then: 'rankable'.
pass = check(pass, 'same angle declared independent: accepted with a notice, not rankable by itself', sI.accepted && ~sI.rankable && numel(dI.notices) == 1 && ...
             strcmp(sI.incidenceSetting.declared, 'independent') && isempty(sI.undeclared));

b7 = [{'model', 'jetcat', 'opts.export.writeSurfaces', false}, S, sourceOptions('D7'), z14];
W = [];  evalc('W = sweep(''opts.diffuser.k'', [0.009 0.010], ''Plot'', false, ''Verbose'', false, ''Base'', b7);');
pass = check(pass, 'sweep: hypothesis designs never carry a ranking value', all(isnan(W.eta_p_rank)) && ~any(W.accepted) && ~any(W.rankable));
pass = check(pass, 'sweep: exploratory list is separate, labelled and complete', ...
             all(W.exploratory) && all(isfinite(W.eta_p_exploratory)) && all(cellfun(@numel, W.restsOn) == 1) && all(W.i1_generated < W.i1_requested - 2));
bO = [{'model', 'jetcat', 'opts.export.writeSurfaces', false}, S, z14];

fprintf('\n[efficiency is not compared across incidence settings]\n');
W = [];  evalc('W = sweep(''opts.inlet.i1_bar_deg'', [0 6 12], ''Plot'', false, ''Verbose'', false, ''Base'', bO);');
pass = check(pass, 'sweep 0, +6, +12 deg: two points accepted, none rankable, no ranking value', ...
             isequal(W.accepted', [false true true]) && ~any(W.rankable) && ~W.comparison.allowed && all(isnan([W.eta_p_rank; W.eta_s_rank; W.eta_p_exploratory; W.eta_s_exploratory])));
raw = {'eta_p_stage', 'eta_s_stage', 'PR_stage', 'Z', 'BL', 'i1_requested', 'i1_generated', 'i1h_generated', 'i1s_generated', 'throat_margin', 'throat_ratio', ...
       'capacity', 'capacity_generated', 'capacity_valid', 'nWarn'};
pass = check(pass, 'the same: every raw value kept, with provenance and warning names', all(cellfun(@(f) all(isfinite(W.(f))), raw)) && ...
             has_(W.provenance{1}, 'reference procedure') && has_(W.provenance{2}, 'not declared') && all(cellfun(@numel, W.warnNames) == W.nWarn));
pass = check(pass, 'the same: raw efficiency falls by less than 0.02 points over 12 deg, which is why no ranking is given', ...
             W.eta_p_stage(1) > W.eta_p_stage(3) && W.eta_p_stage(1) - W.eta_p_stage(3) < 2e-4);
W = [];  evalc('W = sweep(''N'', [79000 80000], ''Plot'', false, ''Verbose'', false, ''Base'', b7);');
pass = check(pass, 'D7 on, speed swept: the solved incidence moves, so the exploratory list is not sorted either', all(W.exploratory) && ~W.comparison.allowed && all(isnan(W.eta_p_exploratory)));
% one list of points: an ordinary open design and the D7 angle copied into it
csv = [tempname() '.csv'];  R = [];
evalc('R = sensitivityStudy(''opts.inlet.i1_bar_deg'', [i7 12], ''Plot'', false, ''CSV'', csv, ''Quiet'', true, ''Base'', bO);');
% EXPECTATION CHANGED 2026-12-28. Until then: rank = 2 (the +12 deg design), rank_exploratory = 1.
pass = check(pass, 'sensitivityStudy over incidence: no best design in either list, the copied angle marked', isempty(R.rank) && isempty(R.rank_exploratory) && ...
             isequal(R.accepted, [false true]) && isequal(R.exploratory, [true false]) && any(cellfun(@(x) has_(x, 'No best design'), R.notes)));
t = fileread(csv);  delete(csv);
pass = check(pass, 'sensitivityStudy: CSV carries setting, origin, thickness basis, three throat ratios and the restriction', ...
             has_(t, 'rankable,exploratory,rests_on') && has_(t, 'incidence_setting,thickness_basis,warnings,efficiency_comparable,comparison') && has_(t, 'NOT DECLARED') && ...
             has_(t, 'throat_ratio_geometric,throat_ratio_contracted_sizing,throat_ratio_contracted_generated,contraction_valid') && has_(t, 'D6 SENSITIVITY CASE') && has_(t, 'not ranked, the incidence setting varies'));
R = [];  evalc('R = sensitivityStudy(''k_fric'', [0.011 0.009], ''Plot'', false, ''CSV'', '''', ''Quiet'', true, ''Base'', [bO, {''opts.inlet.i1_bar_deg'', 6}]);');
pass = check(pass, 'CONTROL, friction varied at one fixed incidence (+6 deg): ranked as before', R.comparison.allowed && isequal(R.rank, [2 1]) && all(R.rankable) && has_(R.comparison.reason, 'one incidence setting only'));
R = [];  evalc('R = sensitivityStudy(''k_fric'', [0.011 0.009], ''Plot'', false, ''CSV'', '''', ''Quiet'', true, ''Base'', bO);');
pass = check(pass, 'CONTROL, friction varied at zero requested incidence: comparable (both points choke, so none is accepted)', R.comparison.allowed && isempty(R.rank) && ~any(R.accepted));
R = [];  evalc('R = sensitivityStudy(''k_fric'', [0.011 0.009], ''Plot'', false, ''CSV'', '''', ''Quiet'', true, ''Base'', b7(3:end));');
pass = check(pass, 'exploratory list IS sorted by efficiency when the incidence is the same at every point', isempty(R.rank) && isequal(R.rank_exploratory, [2 1]));
p0 = dC.provenance.incidence;  p6 = d6.provenance.incidence;  pD = d1.provenance.incidence;  pL = p0;  pL.law = 'generated';  pN = p6;  pN.value_deg = NaN;
f = @(varargin) getfield(efficiencyComparison(varargin{:}), 'allowed');                                    %#ok<GFLD>
pass = check(pass, 'rule by itself: value, source, angle law, NaN and a failed point each block it; equal settings do not', ...
             f({p6, p6}) && f({p0}) && f({p0, []}, 'N') && ~f({p0, p6}) && ~f({p6, pD}) && ~f({p0, pL}) && ~f({pN, pN}) && ~f({p6, []}, 'opts.inlet.i1_bar_deg'));

fprintf('\n[thickness basis and throat ratios]\n');
dT = run_(1, [sourceOptions('thesis'), z14]);
dK = run_(1, [sourceOptions('thesis'), z14, {'opts.geom.ThicknessLaw', 'tapered', 'opts.geom.TaperRatio', 1/3, 'opts.inlet.tB1', 0.015*0.0635, 'opts.geom.tB2', 0.03*0.0635}]);
sT = designStatus(dT);  sK = designStatus(dK);
pass = check(pass, 'D6 is named as a sensitivity case; the same numbers without a label are not taken for it', ...
             has_(sC.thickness, 'D6 SENSITIVITY CASE') && has_(sT.thickness, 'package default') && has_(sK.thickness, 'basis not declared') && dK.stage.eta_p_stage == dC.stage.eta_p_stage);
pass = check(pass, 'no thickness is called a production choice', all(cellfun(@(x) has_(x, 'not a production choice'), {sC.thickness, sT.thickness, sK.thickness})));
dV = run_(1, [sourceOptions('thesis'), z14, {'opts.experiment.generatedTarget', 'D7bound', 'opts.experiment.inletAngleLaw', 'generated'}]);
L = {dT, dC, d1, dV};  ok = true;
for q = 1:numel(L)
    d = L{q};  th = d.throat;  t = d.checks.throatRatios;  xg = d.checks.leadingEdge.metal.ALE_real/th.A_th;  cr = @(x) min(sqrt(x), 1 - (x - 1)^2);
    ok = ok && abs(t.geometric - (1 + th.margin_geo)) < 1e-12 && t.contractedSizing == th.CrRatio && abs(t.contractedGenerated - cr(xg)*t.geometric) < 1e-12 && ...
         abs(t.contractedSizing - cr(th.x_contraction)*t.geometric) < 1e-12 && t.validSizing && t.validGenerated;
end
pass = check(pass, 'three ratios: one A_th and one A*, contraction recomputed, inside its range', ok);
t = dV.checks.throatRatios;  sV = designStatus(dV);
pass = check(pass, 'the geometric ratio governs: case V, D1-D4, passes the gate with a contracted ratio below 1', ...
             t.geometric > 1 && t.contractedSizing < 1 && dV.accept.ok && has_(t.governs, 'geometric') && sV.exploratory && ~sV.accepted);
dY = run_(1, [sourceOptions('thesis'), z14, {'opts.experiment.generatedTarget', 'D7bound', 'opts.experiment.inletAngleLaw', 'generated', 'opts.accept.choke', 'aungier'}]);
pass = check(pass, 'the 1.1 loss-onset threshold acts only if the user selects it', ~dY.accept.ok && has_(dY.checks.throatRatios.governs, '1.1') && isequal(dY.stage.eta_p_stage, dV.stage.eta_p_stage));

fprintf('\n[report and export]\n');
t = '';  t = evalc('meanlineReport(dO, ''Sections'', {''throat'', ''checks'', ''accept''})');
pass = check(pass, 'report, manual +12 deg: accepted, not eligible, origin not declared, three throat ratios', has_(t, ': ACCEPTED ---') && has_(t, 'eligible for ranking no (passes the checks') && ...
             has_(t, 'manual, origin not declared') && has_(t, 'contracted, generated surface') && has_(t, 'flow-angle term'));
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
dQ = run_(1, [S, z14, out, {'opts.export.dir', [xd '_q'], 'opts.inlet.i1_bar_deg', round(100*i7)/100}]);  t = '';
note = fullfile([xd '_q'], 'EXPLORATORY_impeller', 'EXPLORATORY_reasons.txt');  if exist(note, 'file') == 2, t = fileread(note); end
pass = check(pass, 'export: a copied D7 angle without a label goes to the EXPLORATORY folder and asks for its origin', dQ.exportExploratory && has_(t, 'NOT DECLARED: manual incidence') && isempty(regexp(t, '^HYPOTHESIS: ', 'once', 'lineanchors')));
dN = run_(1, [S, sourceOptions('D7'), z14, out, {'opts.export.dir', [xd '_n'], 'opts.accept.onFail', 'none'}]);
pass = check(pass, 'export: onFail = none writes nothing for an exploratory design', dN.exportSuppressed && exist([xd '_n'], 'dir') ~= 7);
dG = run_(1, [open12, out, {'opts.export.dir', [xd '_g']}]);
pass = check(pass, 'export: control, an accepted design goes to the ordinary folder', ~dG.exportExploratory && exist(fullfile([xd '_g'], 'impeller.rtzt'), 'file') == 2);
for f = {xd, [xd '_g'], [xd '_q']}, if exist(f{1}, 'dir') == 7, rmtree(f{1}); end, end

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
dF = run_(1, [sourceOptions('thesis'), {'opts.inlet.Relax', 1e-4, 'opts.throat.enabled', false}]);  sF = designStatus(dF);     % the case of runTests, ER-03, with D1-D4
pass = check(pass, 'D1-D4, inlet that cannot converge: reported as not converged, no stop with an index error', ...
             ~dF.converged.inlet && ~dF.converged.all && ~dF.accept.ok && strcmp(sF.label, 'not converged'));
bad = 0;  wrong = {{'opts.experiment.generatedTarget', 'prescribed'}, {'opts.experiment.generatedIncidence_deg', 0}, {'opts.experiment.inletAngleLaw', 'typo'}, ...
                   {'opts.experiment.generatedTarget', 'D7bound', 'opts.source.incidenceLimit', 'meridionalHypothesis'}};
for q = 1:numel(wrong), try, meanlineConfig(1, 'model', 'jetcat', S{:}, wrong{q}{:}); catch, bad = bad + 1; end, end
o = sourceOptions('legacy');                                           % the experiment needs D2, the legacy forms have none
try, meanlineConfig(1, 'model', 'jetcat', o{:}, 'opts.experiment.inletAngleLaw', 'generated'); catch, bad = bad + 1; end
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
% ------------------------------ the files themselves, on temporary copies --
fprintf('\n[baseline files]\n');
tf = tempname();  mkdir(tf);  f = fullfile(tf, 'x');
put(f, 'abc');  a = sha256File(f, false, true);  put(f, '');  e = sha256File(f, false, true);
pass = check(pass, 'SHA-256: the published values for ''abc'' and for an empty file (FIPS 180-4)', ...
             strcmp(a, 'ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad') && strcmp(e, 'e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855'));
put(f, char([97 13 10 98 13 99]));  a = sha256File(f);  e = sha256File(f, true);  put(f, char([97 10 98 13 99]));
pass = check(pass, 'SHA-256: exact form sees CR LF, text form counts it as LF, a lone CR stays', ~strcmp(a, e) && strcmp(e, sha256File(f)));
delete(f);
for q = 1:numel(files), if exist(fullfile(here, files{q}), 'file') == 2, copyfile(fullfile(here, files{q}), tf); end, end
g = fullfile(tf, files{1});  h = fullfile(tf, files{5});  [c0, m0] = baselineCheck(tf);
movefile(g, fullfile(tf, 'aside'));             [~, m1] = baselineCheck(tf);
copyfile(h, g);                                 [~, m2] = baselineCheck(tf);
delete(g);  movefile(fullfile(tf, 'aside'), g);
copyfile(h, fullfile(tf, 'testReference_new.mat'));  [~, m3] = baselineCheck(tf);
delete(fullfile(tf, 'testReference_new.mat'));  [c4, m4] = baselineCheck(tf);
pass = check(pass, 'missing, changed and added baseline each found by name', has_(strjoin(m1, '|'), ['MISSING ' files{1}]) && ...
             has_(strjoin(m2, '|'), ['CHANGED ' files{1}]) && has_(strjoin(m3, '|'), 'ADDED testReference_new.mat') && ...
             isequal(numel([m1 m2 m3]), 3*numel(m0) + 3));
pass = check(pass, 'a restored folder counts as unchanged again', isequal(c0, c4) && isequal(m0, m4));
a = sha256File(g);  bad = false;
try, writeReference(g, w); catch, bad = true; end
writeReference(fullfile(tf, 'fresh.mat'), w);
pass = check(pass, 'writeReference: refuses an existing file and leaves it as it was; a new file reads back', ...
             bad && strcmp(a, sha256File(g)) && isequal(loadReference(fullfile(tf, 'fresh.mat')), w));
rmtree(tf);
% ------------------------------ the Mode 3 comparison, on changed values --
fprintf('\n[mode 3 baseline]\n');
f = fullfile(here, files{7});  V = loadReference(f);
if isempty(V), pass = check(pass, 'mode 3: the stored file can be read', false); else
C = @(c, n, k) mode3Reference('compare', setf(V, c, n, V.(c).(n)*k), f);
pass = check(pass, 'mode 3: the stored values agree with themselves', mode3Reference('compare', V, f));
pass = check(pass, 'mode 3: speed, blades, width, PR and efficiency off by 2e-6 are found in both formulations', ...
             ~any(cellfun(@(n) C('thesis', n, 1 + 2e-6) || C('legacy', n, 1 + 2e-6), {'N', 'Z', 'b2geo', 'PR_stage', 'eta_p_stage', 'eta_s_stage'})));
q = {'BL', 'i_hub', 'i_mean', 'i_shroud', 'A_th', 'margin_geo', 'CrRatio', 'CrReal'};
pass = check(pass, 'mode 3: loading, incidence and capacity off by 3e-5 are found, 1e-5 is within the search tolerance', ...
             ~any(cellfun(@(n) C('thesis', n, 1 + 3e-5) || C('legacy', n, 1 + 3e-5), q)) && all(cellfun(@(n) C('thesis', n, 1 + 1e-5), q)));
a = setf(V, 'thesis', 'i_mean', NaN);  b = V;  b.legacy = rmfield(b.legacy, 'N');
pass = check(pass, 'mode 3: NaN, a missing value, a missing case and a missing file all fail', ...
             ~mode3Reference('compare', a, f) && ~mode3Reference('compare', b, f) && ~mode3Reference('compare', rmfield(V, 'legacy'), f) && ...
             ~mode3Reference('compare', V, fullfile(here, 'no_such_file.mat')));
end
% ------------------------------ the evidence reader, on made-up text --
fprintf('\n[evidence reader]\n');
nl = char(10);  D = '  FAIL  DESIGN: flow passes geometric throat (margin > 0)';  sk = '  skip  ER-18 string-key test (MATLAB only; Octave has no string class)';
mk = @(n, x) [repmat(['  pass  x' nl], 1, n) x nl '=== end ===' nl nl 'COMPLETED runTests' nl];
g = ['[jetcat]' nl D nl '[nasa]' nl D nl];  r = suiteEvidence(mk(1, [g sk]), 'runTests', true);
n = sscanf(r.problems{1}, 'pass %*d, expected %d');                      % the expected count, read from the reader itself
E = @(x, o) numel(getfield(suiteEvidence(x, 'runTests', o), 'problems')); %#ok<GFLD>
t = mk(n, [g sk]);
pass = check(pass, 'evidence: a complete text is accepted, in Octave with ER-18 skipped, in MATLAB with it run', ...
             numel(r.problems) == 1 && E(t, true) == 0 && E(mk(n + 1, g), false) == 0 && E(t, false) > 0);
pass = check(pass, 'evidence: a missing last line, one test fewer, another skip, a new failure are all found', ...
             E(strrep(t, 'COMPLETED', ''), true) == 1 && E(mk(n - 1, [g sk]), true) == 1 && E(strrep(t, 'ER-18', 'ER-19'), true) == 1 && ...
             E(mk(n, [g sk nl '  FAIL  other']), true) == 2 && E([t 'text after the end'], true) == 1);
pass = check(pass, 'evidence: a known failure that is absent, doubled or under the wrong preset is found', ...
             E(mk(n, ['[jetcat]' nl D nl sk]), true) == 2 && E(mk(n, ['[jetcat]' nl D nl D nl sk]), true) == 2 && E(mk(n, [g D nl sk]), true) == 2);
if p.Results.Integration
    fd = tempname();  mkdir(fd);
    for q = 1:5, copyfile(fullfile(here, files{q}), fd); end             % testReference_thesis.mat and _mode3.mat stay missing
    damage(fullfile(fd, files{1}), @(r) rmfield(r, 'nasa'));
    damage(fullfile(fd, files{2}), @(r) setf(r, 'jetcat', 'P02', NaN));
    damage(fullfile(fd, files{3}), @(r) setf(r, 'nasa', 'K', []));
    damage(fullfile(fd, files{4}), @(r) setf(r, 'jetcat', 'A_th', Inf));
    damage(fullfile(fd, files{5}), @(r) setf(r, 'D14', 'eta_p_stage', NaN));
    h0 = sums(fd);
    old = pwd();  cd(here);  t1 = '';  t2 = '';                          % runTests reads its files from the current folder
    try
        t1 = evalc('r1 = runTests(''FixtureDir'', fd, ''Mode3'', false);');  t2 = evalc('r2 = testSourceForms(''FixtureDir'', fd);');
    catch err
        fprintf('  %s\n', err.message);
    end
    cd(old);
    has = @(t, x) ~isempty(strfind(t, x));
    pass = check(pass, 'runTests on damaged copies: missing case, NaN, empty value, Inf and missing file all FAIL', ...
                 has(t1, '[nasa] case MISSING in the baseline') && has(t1, 'FAIL  [nasa] legacy formulation == testReference.mat') && ...
                 has(t1, '[jetcat] P02 in the baseline is not a finite') && has(t1, 'FAIL  [jetcat] corrections off') && ...
                 has(t1, '[nasa] K in the baseline is not a finite') && has(t1, 'FAIL  [nasa] all compat legacy') && ...
                 has(t1, '[jetcat] A_th in the baseline is not a finite') && has(t1, 'FAIL  [jetcat] legacy switches') && ...
                 has(t1, 'baseline file MISSING') && has(t1, 'FAIL  reference comparison'));
    pass = check(pass, 'undamaged cases of the same files still pass', has(t1, 'pass  [jetcat] legacy formulation == testReference.mat') && has(t1, 'pass  [nasa] corrections off') && has(t1, 'pass  [jetcat] all compat legacy') && has(t1, 'pass  [nasa] legacy switches'));
    pass = check(pass, 'a comparison run creates no baseline and changes none', exist(fullfile(fd, files{6}), 'file') ~= 2 && exist(fullfile(fd, files{7}), 'file') ~= 2 && isequal(h0, sums(fd)));
    pass = check(pass, 'testSourceForms on a damaged copy: NaN FAILS', has(t2, '[D14] eta_p_stage in the baseline is not a finite') && has(t2, 'FAIL  source-form baseline'));
    rmtree(fd);
else
    fprintf('  skip  runs of the other suites on damaged copies (Integration = false)\n');
end
[ok1, after] = baselineCheck(here);
if ~(ok0 && ok1), fprintf('  before: %s\n', strjoin([before, {'end of list'}], '; '));  fprintf('  after: %s\n', strjoin([after, {'end of list'}], '; ')); end
pass = check(pass, 'the real folder: the expected seven baseline files, no other, contents as recorded, before and after', ok0 && ok1);
warning(ws);
fprintf('\n=== %s ===\n\nCOMPLETED testInletChecks\n', pick(pass, 'ALL INLET, STATUS AND BASELINE TESTS PASS', 'FAILURES ABOVE'));
end

% ======================================================================
function d = run_(mode, x)
b = {'opts.export.writeCSV', false, 'opts.export.writeBladeGen', false, 'opts.export.writeSurfaces', false};
if mode == 1, b = [b, {'model', 'jetcat'}]; else, b = [b, {'m_dot', 0.9, 'PR', 3.6, 'opts.designPoint.r2max', 0.0635}]; end
d = [];  evalc('d = meanlineSolve(meanlineConfig(mode, b{:}, x{:}));');
end

function put(f, t), fid = fopen(f, 'w');  fwrite(fid, uint8(t));  fclose(fid); end

function s = sums(d)
% Names and contents of a folder, for a comparison before and after.
L = dir(d);  L = sort({L(~[L.isdir]).name});  s = [L; cellfun(@(f) sha256File(fullfile(d, f)), L, 'UniformOutput', false)];
end

function s = setf(s, c, f, v), s.(c).(f) = v; end

function y = has_(t, x), y = ~isempty(strfind(t, x)); end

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
