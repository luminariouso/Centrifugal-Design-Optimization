function pass = testSourceForms(varargin)
% TESTSOURCEFORMS  Tests of the source formulations D1-D4, D7 and of the
% checks added for the Sprint 1 solver verification (docs/11).
%
%   pass = testSourceForms()                 % about 1 minute in Octave
%   pass = testSourceForms('Update', true)   % write the source-form baseline, only
%                                            % if the file does not exist
%   A comparison run never writes; a missing file or value is a failure.
%
% D1 to D4 are the package defaults since the migration of docs/13. Here
% they are named explicitly, so this file tests the formulation itself. The
% stored values, testReference_sourceForms.mat, are older than the
% migration and did not change with it. They are
% explained in docs/11, section 9. Agreement with it is regression, not
% validation. The Schiff example compares with PUBLISHED program output; it
% verifies the implementation of his method, not the method against a test.

p = inputParser;
p.addParameter('Update', false);
p.addParameter('Tol', 1e-6);
p.addParameter('FixtureDir', '');      % read the baseline from another folder (testInletChecks)
p.parse(varargin{:});
here = fileparts(mfilename('fullpath'));
addpath(here);  addpath(fullfile(here, 'verification'));
ws = warning('off', 'all');
pass = true;  deg = pi/180;
quiet = {'model', 'jetcat', 'opts.export.writeCSV', false, 'opts.export.writeBladeGen', false, 'opts.export.writeSurfaces', false};
fprintf('\n=== SOURCE FORMULATION TESTS ===\n');

% ------------------------------------------------------------ defaults --
c = meanlineConfig(1, 'model', 'jetcat');  s = c.opts.source;
thesis = {'arcLength', 'net', 'geometry', 'triangle', 'work'};  legacy = {'rotatedX', 'gross', 'fixedRatio', 'alongBlade', 'area'};
five   = @(s) {s.shroudStations, s.midArea, s.camberLength, s.exitW2, s.tipDistortion};
pass = check(pass, 'defaults: D1 to D4 on, all five fields', isequal(five(s), thesis));
pass = check(pass, 'defaults kept: mixed out, k 0.010, D7 off, no forced count, zero requested incidence, geometric acceptance', ...
    strcmp(c.opts.compat.diffuserInlet, 'mixedOut') && c.opts.diffuser.k == 0.010 && strcmp(s.incidenceLimit, 'off') && ...
    isnan(c.opts.outer.Zforce) && c.opts.inlet.i1_bar_deg == 0 && strcmp(c.opts.accept.choke, 'geometric'));
eff = @(varargin) getfield(getfield(meanlineConfig(1, 'model', 'jetcat', varargin{:}), 'opts'), 'source');      %#ok<GFLD>
o = sourceOptions('legacy');  t = sourceOptions('thesis');  o1 = sourceOptions('legacy', 'D1');
pass = check(pass, 'named options: legacy and thesis set all five fields, on any defaults', ...
    numel(o) == 10 && numel(t) == 10 && isequal(five(eff(o{:})), legacy) && isequal(five(eff(t{:})), thesis) && isequal(five(eff(t{:}, o{:})), legacy));
pass = check(pass, 'legacy + D1: D1 on, D2 to D4 off', isequal(five(eff(o1{:})), [thesis(1:2), legacy(3:5)]) && strcmp(formulationOf(meanlineConfig(1, 'model', 'jetcat', o1{:})), 'D1'));
bad = false;
try, sourceOptions('D1'); catch, bad = true; end
pass = check(pass, 'a list that leaves some of the five to the defaults is rejected', bad);
F = [];  evalc('F = solverVerification(''forms'');');  ok = numel(F) == 75;  q = strcmp({F.name}, 'D1');
for k = 1:numel(F)                                                      % expected fields from the name, not from sourceOptions
    n = strsplit(F(k).name, '+');  w = legacy;  on = [any(ismember(n, {'D1','F1'})), any(ismember(n, {'D1','F6'})), ismember({'D2','D3','D4'}, n)];
    w(on) = thesis(on);  ok = ok && isequal(five(F(k).source), w);
end
pass = check(pass, 'solverVerification: its D1-only case has D2 to D4 off', sum(q) == 1 && isequal(five(F(q).source), [thesis(1:2), legacy(3:5)]));
pass = check(pass, 'solverVerification: every one of its 75 single-change cases has the fields its name says', ok);
bad = false;
try, meanlineConfig(1, 'model', 'jetcat', 'opts.source.exitW2', 'typo'); catch, bad = true; end
pass = check(pass, 'a misspelt source option is rejected', bad);

% ----------------------------------------------- D1: arc-length stations --
c45 = cos(45*deg);
rotF = @(P) [(P(1)+P(2))*c45, (P(2)-P(1))*c45];  irotF = @(Q) [(Q(1)-Q(2))*c45, (Q(1)+Q(2))*c45];
P1 = [0 0.047];  P2 = [0.027 0.052];  P3 = [0.035 0.0635];
[ptsA, ~, angA, fr] = clampedSpline3(P1, P2, P3, 0, 90*deg, rotF, irotF, 101, deg, 'corrected', 'arcLength');
[ptsX, ~, angX, fX] = clampedSpline3(P1, P2, P3, 0, 90*deg, rotF, irotF, 4001, deg, 'corrected', 'rotatedX');
sX = [0; cumsum(hypot(diff(ptsX(:,1)), diff(ptsX(:,2))))];             % fine polyline, independent of arcTable
xi = @(P) P(:,1) + P(:,2);  eta = @(P) P(:,2) - P(:,1);                 % 45 deg axes: single valued up to the tip, z is not
sA = interp1(xi(ptsX), sX, xi(ptsA))/sX(end);
pass = check(pass, 'arcLength: points at equal fractions of the true arc length (1e-6)', max(abs(sA - fr)) < 1e-6);
pass = check(pass, 'arcLength: points lie on the same spline (1e-8 m)', ...
             max(abs(interp1(xi(ptsX), eta(ptsX), xi(ptsA)) - eta(ptsA))) < 1e-8);
pass = check(pass, 'arcLength: tangent belongs to the same station (1e-3 rad vs finite difference)', ...
             max(abs(interp1(fX, angX, fr(2:end-1)) - angA(2:end-1))) < 1e-3 && ...
             abs(angA(1)) < 1e-9 && abs(angA(end) - 90*deg) < 1e-9);
[ptsD, ~] = clampedSpline3(P1, P2, P3, 0, 90*deg, rotF, irotF, 101, deg, 'corrected', 'rotatedX');
sD = [0; cumsum(hypot(diff(ptsD(:,1)), diff(ptsD(:,2))))];
pass = check(pass, 'rotatedX (legacy) stations are NOT equal fractions (finding F1 stays visible)', ...
             max(abs(sD/sD(end) - (0:100).'/100)) > 0.02);

% ------------------------------ App. C and (3.61) against closed forms --
% Straight annular duct with a constant blade angle: everything is known.
n = 51;  rh = 0.02;  rs = 0.05;  L = 0.04;  b = -40*deg;  Zc = 11;  tc = 1e-3;
g = struct('hub_z', linspace(0, L, n).', 'hub_r', rh*ones(n,1), 'shr_z', linspace(0, L, n).', 'shr_r', rs*ones(n,1), ...
           'beta_h', b*ones(n,1), 'beta_s', b*ones(n,1), 'thick_hub', tc*ones(n,1), 'thick_shr', tc*ones(n,1));
th = @(r) tan(b)/r*g.hub_z;
g.camber3D_hub = [rh*cos(th(rh)), rh*sin(th(rh)), g.hub_z];  g.camber3D_shr = [rs*cos(th(rs)), rs*sin(th(rs)), g.shr_z];
ms = meanStreamline(g, Zc);
pass = check(pass, 'App. C: L_B of a constant-angle annular duct = L/cos(beta)', abs(ms.LB - L/cos(b)) < 1e-12);
Aex = pi*(rs^2 - rh^2) - Zc*tc/cos(b)*(rs - rh);
pass = check(pass, '(3.61)/(C.8): net annulus = gross - Z t h/cos(beta)', max(abs(ms.A_ann - Aex)) < 1e-15);
k = Zc*tc/(2*pi*cos(b));  rmx = k + sqrt((rh - k)^2 + 0.5*((rs - k)^2 - (rh - k)^2));     % half of int(2 pi r - 2 pi k)dr
pass = check(pass, 'App. C: mean streamline halves the net area (interpolation 1e-6 m)', max(abs(ms.r - rmx)) < 2e-6);
g2 = g;  g2.beta_h(:) = -20*deg;  e = zeros(1, 3);
for q = 1:3, m2 = meanStreamline(g2, Zc, 'Nchi', 20*2^(q-1));  e(q) = m2.A_ann(1); end
pass = check(pass, '(3.61): midpoint sum converges with second order', abs((e(1)-e(2))/(e(2)-e(3)) - 4) < 0.1);

% ------------------------------------------------- D1-D4 on the JetCat --
S = sourceOptions('D1', 'D2', 'D3', 'D4');
d = run_(quiet, S);  o = d.outer;  cfg = d.cfg;
e = run_(quiet, {});  ok = isequaln(e.cfg.opts, d.cfg.opts);
for f = {'inlet', 'outer', 'geom', 'throat', 'stage', 'corr', 'diffuser', 'tipTransition'}, ok = ok && isequaln(e.(f{1}), d.(f{1})); end
pass = check(pass, 'the ordinary defaults give the design of the explicit D1 to D4, exact numerical agreement (mode 1)', ok && strcmp(formulationOf(d.cfg), 'thesis'));
pass = check(pass, 'D3: W2 closes the tip velocity triangle', abs(o.W2 - hypot(o.Cm2, d.duty.U2 - o.Cu2)) < 1e-9);
pass = check(pass, 'D4: mass flow = rho2 Cm2 A2 with the MEAN velocity, core = lambda x mean', ...
             abs(o.rho2*o.Cm2*o.A2/cfg.m_dot - 1) < 1e-12 && abs(o.Cm2_core/o.Cm2 - o.lambda) < 1e-12);
pass = check(pass, 'D4: Aungier (1995) eq (17) returns I_B', ...
             abs(o.sigma*(1 + o.lambda*o.Cm2*tan(o.beta2)/d.duty.U2) - d.coeff.I_B) < 1e-6);
pass = check(pass, 'D4: only blade metal is left to mix, Q = 2 pi r2 b2/A2', ...
             abs(d.tipTransition.Q_in - 2*pi*cfg.r2*d.geom.b2geo/o.A2) < 1e-9);
fit = d.geom.shroudFit;
pass = check(pass, 'D1: mid-passage net area on target, rake coupling converged', ...
             fit.converged && fit.coupling.converged && abs(d.checks.camber.A_ann(51) - fit.A_target) < 2e-7);
pass = check(pass, 'D2: L_B used = L_B of the generated blade (1e-8 m)', abs(d.checks.camber.LB - o.LB) < 1e-8);
cd = d.bladeCount.candidates;
z  = o.ZI_round;  prev = cd([cd.Z] == z - 1);
pass = check(pass, 'D2: selected count converged, BL <= 0.90; next lower count tested and above 0.90', ...
             d.bladeCount.converged && o.BL <= 0.9 && numel(prev) == 1 && prev.converged && prev.BL > 0.9);
pass = check(pass, 'D2: loading recomputed from the final W1, W2, L_B equals the reported BL', ...
             abs(2*4*pi*cfg.r2*o.Cu2/(z*d.checks.camber.LB)/(d.inlet.state.W1m + o.W2) - o.BL) < 1e-7);
d2 = run_(quiet, [S, {'opts.outer.LBratio', 1.8, 'opts.outer.Z0', 7, 'opts.inlet.ZI_guess', 25}]);
pass = check(pass, 'D2: result independent of the starting values', d2.outer.ZI_round == z && abs(d2.outer.LB - o.LB) < 1e-8);
r = [];  evalc('r = sensitivityStudy(''LBratio'', [0.9 1.1], ''Plot'', false, ''CSV'', '''', ''Quiet'', true);');
pass = check(pass, 'D2: a study of L_B/r2 with the defaults says that it is only a starting value', ...
             ~isempty(strfind(strjoin(r.notes, ' '), 'only the starting value')) && abs(diff(r.PR_stage)) < 1e-7); %#ok<STREMP>
d3 = run_(quiet, [S, {'opts.outer.MaxIter', 2}]);  s3 = designStatus(d3);
pass = check(pass, 'exhausted iteration: every failed count visible with its reason, design not converged, not ranked', ...
             ~s3.converged && isnan(s3.eta_p_rank) && ~any([d3.bladeCount.candidates.converged]) && ...
             all(~cellfun(@isempty, {d3.bladeCount.candidates.reason})) && numel(d3.bladeCount.candidates) == 3);
d4 = run_(quiet, [S, {'opts.outer.LBmaxPass', 1}]);  s4 = designStatus(d4);  c4 = d4.bladeCount.candidates;
pass = check(pass, 'blade-length loop exhausted: all counts FAILED with that reason, not ranked', ...
             ~s4.converged && isnan(s4.eta_p_rank) && ~any([c4.converged]) && ...
             all(strcmp({c4.reason}, 'camber length iteration exhausted')));
d5 = run_(quiet, [S, {'opts.outer.LBrelax', 2.0, 'opts.outer.Zforce', z}]);  c5 = d5.bladeCount.candidates;
pass = check(pass, 'blade-length loop driven into oscillation: detected, damped, same answer', ...
             c5.oscillated && c5.converged && abs(d5.outer.LB - o.LB) < 1e-8);
d13 = run_(quiet, [S, {'opts.outer.Zforce', z - 1}]);  s13 = designStatus(d13);
pass = check(pass, 'forced lower count: solved, BL > 0.90 reported, rejected, not ranked', ...
             d13.outer.ZI_round == z - 1 && d13.outer.BL > 0.9 && ~d13.bladeCount.BLok && ~s13.accepted && isnan(s13.eta_p_rank));

% ---------------------------------------------------- incidence, metal --
le = d.checks.leadingEdge;
pass = check(pass, 'incidence: requested mean equals the input', abs(le.station(2).i_req) < 1e-9);
fine = run_(quiet, [S, {'opts.geom.Npts', 401, 'opts.outer.Zforce', z}]);
f1 = abs([le.station.beta_real] - [le.station.formula]);  lf = fine.checks.leadingEdge.station;
f2 = abs([lf.beta_real] - [lf.formula]);
pass = check(pass, 'incidence: surface tangent = tangent-weighted mean, gap closes with the grid', ...
             max(f1) < 1e-3 && max(f2) < 0.2*max(f1));
pass = check(pass, 'incidence: ruled blade is more tangential at the mean radius than requested (finding F9)', le.gap_mean < -0.02);
pass = check(pass, 'metal: same leading-edge thickness in the inlet sizing and in the blade', le.metal.consistent);
dm = run_(quiet, {'opts.geom.tB1', 1.0e-3});
pass = check(pass, 'metal: a blade thinner than its inlet sizing is caught by the gate', ...
             ~dm.checks.leadingEdge.metal.consistent && any(strncmp(dm.accept.failed, 'leading-edge metal', 18)));

% ------------------------------------------------- D7 incidence bound --
L = d.checks.incidenceLimit;
pass = check(pass, 'D7: printed bound is above 1 and flagged unattainable, input incidence untouched', ...
             L.printed.bound > 1 && ~L.printed.attainable && isnan(L.printed.i1_required) && d.inlet.i1_bar_deg == 0);
d7 = run_(quiet, [S, sourceOptions('D7')]);  L7 = d7.checks.incidenceLimit;  s7 = designStatus(d7);
pass = check(pass, 'D7: hypothesis met exactly when switched on, and named in the status', ...
             abs(L7.sinBeta1/L7.meridional.bound - 1) < 1e-8 && numel(s7.hypotheses) == 1 && isempty(d.hypotheses));
% The line above tests the REQUESTED angle. The built blade is another matter.
b7 = d7.checks.leadingEdge.station(2).beta_real;  c7 = L7.check(2);
pass = check(pass, 'D7: generated angle checked separately at the same station and state', ...
             abs(c7.lhsGenerated - cos(b7)) < 1e-15 && c7.passRequested && ...
             c7.passGenerated == (cos(b7) >= L7.meridional.bound*(1 - 1e-9)));
fprintf('  %s  D7 on the generated blade: left %.5f, right %.5f, residual %+.5f (a finding, not a code test)\n', ...
        pick(c7.passGenerated, 'MET ', 'MISS'), c7.lhsGenerated, c7.rhs, c7.residualGenerated);
pass = check(pass, 'D7: never accepted or ranked', ~s7.accepted && ~s7.rankable && isnan(s7.eta_p_rank));

% -------------------------------------------------- loss trace, J & D --
for q5 = {'mixedOut', 'massAngMom'}
    dt = run_(quiet, [S, {'opts.compat.diffuserInlet', q5{1}, 'opts.outer.Zforce', z}]);  lt = dt.lossTrace;
    pass = check(pass, sprintf('loss trace closes on the stage efficiency and pressure (%s)', q5{1}), ...
                 lt.closure < 1e-12 && abs(lt.P0out(end)/dt.diffuser.P05 - 1) < 1e-12);
end
gas = d.gas;  gas.cp = gas.gamma*gas.R/(gas.gamma - 1);                 % consistent constants: exact limit
u = struct('Cm2', 9, 'Cu2', 15, 'T2', 300, 'P2', 1e5);  u.C2 = hypot(u.Cm2, u.Cu2);  u.rho2 = u.P2/(gas.R*u.T2);
u.T02 = u.T2 + u.C2^2/(2*gas.cp);  u.P02 = u.P2*(u.T02/u.T2)^(gas.gamma/(gas.gamma-1));  u.alpha2 = 0;
AR = 0.8;  A = 2*pi*0.0635*0.006;
tt = impellerTipTransition(u, 0.006, 0.0635, u.rho2*u.Cm2*AR*A, gas, 'mixedOut');
jd = 0.5*tt.rho*tt.Cm^2*((1-AR)/AR)^2;
pass = check(pass, 'mixedOut -> Johnston & Dean (1966) eq (26) at low Mach number (0.5 %)', abs((u.P02 - tt.P02)/jd - 1) < 5e-3);

% ------------------------------------------------------ Schiff example --
R = [];  evalc('R = schiffExample();');
e = @(nm) R.value(strcmp(R.names, nm))/R.printed(strcmp(R.names, nm)) - 1;
exact = {'Inlet flow coefficient', 'Tip total pressure', 'Tip total temperature', 'Tip absolute flow angle', ...
         'Tip relative flow angle', 'Tip absolute velocity', 'Tip relative velocity', 'Tip speed', ...
         'Impeller internal efficiency', 'Number of blades', 'Power required'};
pass = check(pass, 'Schiff fig 8.9: closed-form quantities to the printed digits (1e-5)', all(cellfun(@(x) abs(e(x)), exact) < 1e-5));
conv = {'Inlet absolute velocity', 'Inlet mean relative velocity', 'Inlet width hub to shroud', 'Tip width hub to shroud', ...
        'Tip blade angle', 'Zero flow slip factor', 'Blade loading', 'Blade aspect ratio b2/L_B', 'Mean streamline length'};
pass = check(pass, 'Schiff fig 8.9: iterated quantities within 0.5 %', all(cellfun(@(x) abs(e(x)), conv) < 5e-3));

pass = check(pass, 'Schiff example: thesis relation and no size correction in the reproduction, both on in the ordinary run', ...
             strcmp(R.design.cfg.opts.loss.headRelation, 'thesis') && ~R.design.cfg.opts.corr.enabled && ...
             strcmp(R.ordinary_design.cfg.opts.loss.headRelation, 'polytropic') && R.ordinary_design.cfg.opts.corr.enabled);
col = {R.design, 'thesis', 'thesis', false; R.legacy_design, 'legacy', 'thesis', false; ...
       R.ordinary_design, 'thesis', 'polytropic', true; R.ordinaryLegacy_design, 'legacy', 'polytropic', true};  ok = true;
for q = 1:4, k = col{q,1}.cfg;  ok = ok && strcmp(formulationOf(k), col{q,2}) && strcmp(k.opts.loss.headRelation, col{q,3}) && k.opts.corr.enabled == col{q,4}; end
pass = check(pass, 'Schiff example: each of its four columns has the formulation and the pair of pressure and size settings it names', ok);
pass = check(pass, 'Schiff example, reproduction: tip width 14.2187 mm legacy, 12.1859 mm D1 to D4 (1e-5, the digits quoted)', ...
             all(abs(1e3*[R.legacy_design.geom.b2geo, R.design.geom.b2geo]./[14.2187 12.1859] - 1) < 1e-5));
% ---------------------------------------------------- new baseline --
cases = {'D14', S; 'D14_D6', [S, sourceOptions('D6')]};
for q = 1:2
    dq = run_(quiet, cases{q,2});
    got.(cases{q,1}) = struct('ZI', dq.outer.ZI, 'BL', dq.outer.BL, 'LB', dq.outer.LB, 'beta2', dq.outer.beta2, ...
        'lambda', dq.outer.lambda, 'b2geo', dq.geom.b2geo, 'K', dq.geom.K, 'r1s', dq.inlet.r1s, 'A_th', dq.throat.A_th, ...
        'margin_geo', dq.throat.margin_geo, 'CrRatio', dq.throat.CrRatio, 'i_real', dq.checks.leadingEdge.station(2).i_real, ...
        'PR_stage', dq.stage.PR_stage, 'eta_p_stage', dq.stage.eta_p_stage, 'eta_s_stage', dq.stage.eta_s_stage);
end
got.schiff = struct('LB', R.design.outer.LB, 'beta2', R.design.outer.beta2, 'b2geo', R.design.geom.b2geo, 'BL', R.design.outer.BL);
fv = {'ZI', 'BL', 'LB', 'beta2', 'lambda', 'b2geo', 'K', 'r1s', 'A_th', 'margin_geo', 'CrRatio', 'i_real', ...
      'PR_stage', 'eta_p_stage', 'eta_s_stage'};
req = struct('D14', {fv}, 'D14_D6', {fv}, 'schiff', {{'LB', 'beta2', 'b2geo', 'BL'}});
if isempty(p.Results.FixtureDir), fd = here; else, fd = p.Results.FixtureDir; end
fn = fullfile(fd, 'testReference_sourceForms.mat');
if p.Results.Update
    [ok, msg] = compareReference(got, got, req, p.Results.Tol, {});       % complete and finite?
    if ~ok || ~isempty(p.Results.FixtureDir)
        fprintf('  %s\n', msg{:});
        error('testSourceForms: results incomplete or not finite, or FixtureDir given; no baseline was written.');
    end
    writeReference(fn, got);
    fprintf('  source-form baseline written to %s\n', fn);
else
    [ref, why] = loadReference(fn);
    if isempty(why), [ok, msg] = compareReference(got, ref, req, p.Results.Tol, {}); else, ok = false;  msg = {why}; end
    if ~ok, fprintf('  %s\n', msg{:}); end
    pass = check(pass, 'source-form baseline unchanged (regression, not validation)', ok);
end
warning(ws);
fprintf('\n=== %s ===\n\nCOMPLETED testSourceForms\n', pick(pass, 'ALL SOURCE FORMULATION TESTS PASS', 'FAILURES ABOVE'));
end

function d = run_(quiet, x)                                             %#ok<INUSD>
evalc('d = meanlineSolve(meanlineConfig(1, quiet{:}, x{:}));');
end

function pass = check(pass, nm, ok)
if ok, fprintf('  pass  %s\n', nm); else, fprintf('  FAIL  %s\n', nm);  pass = false; end
end

function s = pick(c, a, b), if c, s = a; else, s = b; end, end
