function pass = testImpellerAnalysis(varargin)
% TESTIMPELLERANALYSIS  Tests of the optional analysis impellerAnalysis.m
% (docs/21). The reference numbers come from an independent solution in
% Python, verification/impeller_analysis_check.py, on the same geometry.
% No measurement is involved.
%
%   pass = testImpellerAnalysis()                 solves four designs, about 3 minutes in Octave
%   pass = testImpellerAnalysis('Designs', D)     D: struct with the solved designs a, b, c, e (names below)
%
% a: 62 deg / +8 deg    passes the throat screen; the exit closes only with the actual state
% b: 64 deg / +8 deg    both readings close
% c: 64 deg / +14 deg   no choking loss
% e: 54.23 deg / 0 deg  reference inlet, throat too small
p = inputParser;  p.addParameter('Designs', []);  p.parse(varargin{:});
here = fileparts(mfilename('fullpath'));  addpath(here);  addpath(fullfile(here, 'verification'));
fprintf('\n=== OPTIONAL IMPELLER ANALYSIS, AUNGIER (2000) ===\n');
D = p.Results.Designs;  pass = true;
if isempty(D), D = struct('a', point(62, 8), 'b', point(64, 8), 'c', point(64, 14), 'e', point(54.2304065909, 0)); end
A = impellerAnalysis(D.a);  B = impellerAnalysis(D.b);  C = impellerAnalysis(D.c);  E = impellerAnalysis(D.e);  An = impellerAnalysis(D.a, 'Choking', false);
near = @(x, y, tol) all(abs(x(:)./y(:) - 1) < tol);

fprintf('\n[opt-in: nothing else in the package knows the analysis]\n');
L = dir(fullfile(here, '*.m'));  hit = {};
own = {'impellerAnalysis.m', 'testImpellerAnalysis.m', 'stageAnalysis.m', 'exitGeometry.m', 'exitAnalysis.m', 'vanedAnalysis.m', 'cascadeAnalysis.m', 'testStageAnalysis.m'};  % the optional files, docs/21 to 23
for i = 1:numel(L)
    if ~any(strcmp(L(i).name, own)) && ~isempty(strfind(fileread(fullfile(here, L(i).name)), 'impellerAnalysis')), hit{end+1} = L(i).name; end %#ok<AGROW,STREMP>
end
pass = check(pass, 'no file outside the optional ones calls or mentions impellerAnalysis', isempty(hit));
pass = check(pass, 'the configuration has no option for it', ~isfield(D.a.cfg.opts, 'analysis') && ~isfield(D.a, 'analysis'));

fprintf('\n[regression against the independent solution]\n');
pass = check(pass, '62/+8: throat passes, 1.01289',                               strcmp(A.flags.throatScreen, 'pass') && near(A.throat.ratio, 1.012888, 2e-6));
pass = check(pass, '62/+8, entropy preserved: NO root, peak 0.99052 of the duty', strcmp(A.flags.exitClosure.entropy, 'no root') && ~A.entropy.root && near(A.entropy.peak.massRatio, 0.9905229, 1e-6) && isnan(A.entropy.PR));
pass = check(pass, '62/+8, actual state: root, PR 3.29147, peak 1.04959',         A.actual.root && near([A.actual.PR A.actual.peak.massRatio], [3.291470 1.0495869], 1e-6));
pass = check(pass, '62/+8: the flag says that the answer depends on the reading', strcmp(A.flags.readingsAgree, 'no') && strcmp(B.flags.readingsAgree, 'yes') && strcmp(C.flags.readingsAgree, 'yes'));
pass = check(pass, '62/+8 without choking loss: PR 3.77585 and 3.86564',          near([An.entropy.PR An.actual.PR], [3.775847 3.865640], 2e-6) && ~An.choking);
pass = check(pass, '64/+8: PR 3.64437 and 3.76597',                               near([B.entropy.PR B.actual.PR], [3.644366 3.765967], 1e-6));
pass = check(pass, '64/+14: PR 3.70743 and 3.81631',                              near([C.entropy.PR C.actual.PR], [3.707433 3.816309], 1e-6));

fprintf('\n[two readings of (5-25)]\n');
ok = true;  sec = true;
for q = {B, C, An}
    x = q{1};  f = 1 - x.inlet.P1/x.inlet.P01_rel;  Le = f*x.entropy.sumOfCoefficients;  La = f*x.actual.sumOfCoefficients;
    ok = ok && near([x.entropy.retained x.entropy.dsR], [1 - Le, -log(1 - Le)], 1e-12) && near([x.actual.retained x.actual.dsR], [1/(1 + La), log(1 + La)], 1e-12);
    sec = sec && x.actual.PR > x.entropy.PR && x.actual.dsR < x.entropy.dsR;
end
pass = check(pass, 'entropy preserved: y = 1 - L, ds/R = -ln(1 - L);  actual: y = 1/(1 + L), ds/R = ln(1 + L)', ok);
pass = check(pass, 'the actual state always gives less entropy and more pressure', sec);

fprintf('\n[conservation and limits]\n');
r = [];  for q = {A.actual, B.entropy, B.actual, C.entropy, C.actual, An.entropy}, r = [r; cell2mat(struct2cell(q{1}.residual))]; end %#ok<AGROW>
pass = check(pass, sprintf('mass, rothalpy, Euler work, entropy from the end states: largest residual %.1e', max(abs(r))), max(abs(r)) < 1e-12);
Z0 = impellerAnalysis(D.b, 'Losses', false);  k = D.b.gas.gamma/(D.b.gas.gamma - 1);
pass = check(pass, 'zero coefficients: isentropic from the inlet total state, both readings identical', ...
             Z0.entropy.dsR == 0 && Z0.actual.dsR == 0 && isequal(Z0.entropy.PR, Z0.actual.PR) && near(Z0.entropy.P2/D.b.cfg.P0_1, (Z0.entropy.T2/D.b.cfg.T0_1)^k, 1e-12) && Z0.entropy.PR > B.actual.PR);
pass = check(pass, 'the root lies below the peak, and a root exists exactly where the peak reaches the duty', ...
             B.entropy.Cm2 < B.entropy.peak.Cm2 && A.actual.Cm2 < A.actual.peak.Cm2 && (B.entropy.peak.massRatio >= 1) == B.entropy.root && (A.entropy.peak.massRatio >= 1) == A.entropy.root);
W = impellerAnalysis(D.b, 'CmRange', [0.3 0.75]);
pass = check(pass, 'another search range gives the same root and peak', near([W.entropy.Cm2 W.entropy.peak.massRatio], [B.entropy.Cm2 B.entropy.peak.massRatio], 1e-9));
pass = check(pass, 'a range without the peak stops with an error, not with a wrong answer', fails(@() impellerAnalysis(D.b, 'CmRange', [0.3 0.4]), 'peak'));

fprintf('\n[throat too small]\n');
pass = check(pass, 'reference inlet: throat screen fails, exit not evaluated, no numbers', strcmp(E.flags.throatScreen, 'fail') && strcmp(E.flags.exitClosure.entropy, 'not evaluated') && ...
             strcmp(E.flags.exitClosure.actual, 'not evaluated') && isnan(E.entropy.PR) && isnan(E.actual.PR) && isnan(E.throat.Wth) && isnan(E.entropy.peak.massRatio));
pass = check(pass, 'values that do not exist are reported as not evaluated, neither pass nor fail', strcmp(E.flags.inducerStall, 'not evaluated') && strcmp(E.flags.readingsAgree, 'not evaluated') && ...
             strcmp(E.flags.bladeStall, 'not evaluated') && strcmp(A.flags.bladeStall, 'not evaluated') && strcmp(B.flags.bladeStall, 'no') && strcmp(C.flags.inducerStall, 'no') && C.throat.W1s_Wth < 1.75);

fprintf('\n[inlet, throat and losses by hand, 64/+8]\n');
d = D.b;  i = B.inlet;  w = @(v) (v(1) + 10*v(2) + v(3))/12;  om = d.duty.omega;  t = d.geom.thick_hub(1)*ones(1, 3);
pass = check(pass, 'continuity on the net annulus of the generated blade', near(i.rho1*i.Cm1*d.checks.leadingEdge.metal.A_real, d.cfg.m_dot, 1e-12) && i.Cm1 > i.Cm1_sizing);
pass = check(pass, '(5-26) OMITTED: the same Cm1 at hub, mean and shroud', near(sqrt(i.W1.^2 - (om*i.r).^2), i.Cm1*[1 1 1], 1e-10));
hand = w(0.8*(1 - i.Cm1./(i.W1.*cos(i.beta))).^2 + (B.blade.Z*t./(2*pi*i.r.*cos(i.beta))).^2);
pass = check(pass, '(5-27): metal term outside the factor 0.8, weights 1:10:1 on the coefficients', near(coef(B.entropy, 'incidence'), hand, 1e-12) && d.geom.thick_hub(1) == d.geom.thick_shr(1));
X = 11 - 10*B.throat.ratio;  pass = check(pass, '(5-32): X = 11 - 10 Cr Ath/A*; zero at 64/+14', near(coef(B.entropy, 'choking'), 0.5*(0.05*X + X^7), 1e-12) && coef(C.entropy, 'choking') == 0 && C.flags.chokingLossZero);
ms = d.checks.camber;  pass = check(pass, 'meridional length and camber length belong to the same mean streamline', near(B.blade.L, sum(hypot(diff(ms.z), diff(ms.r))), 1e-14) && near(B.blade.LB, d.outer.LB, 1e-6) && B.blade.L < B.blade.LB);
pass = check(pass, 'slip factor and exit area equal those of the design', near([B.blade.sigma B.blade.A2], [d.outer.sigma d.outer.A2], 1e-6));
pass = check(pass, 'lambda = 1/(1 - B2), larger than the sizing value (6-5)', near(B.entropy.lambda, 1/(1 - B.entropy.B2), 1e-12) && B.entropy.lambda > d.outer.lambda);
l = B.entropy.losses;  tau = B.entropy.T02/d.cfg.T0_1;
pass = check(pass, 'eleven losses, none negative; their entropy adds up to the total', numel(l.name) == 11 && all(l.coefficient >= 0) && near(sum(l.dsR), B.entropy.dsR, 1e-12) && near(sum(l.points), 100*B.entropy.dsR/(k*log(tau)), 1e-12));

fprintf('\n[statements that must accompany a result]\n');
a = B.assumptions;  j = find(strcmp({a.kind}, 'omitted'));
pass = check(pass, 'the omission of (5-26) is part of every result', numel(j) == 1 && ~isempty(strfind(a(j).equation, '(5-26)')) && ~isempty(strfind(a(j).text, 'CURVATURE'))); %#ok<STREMP>
pass = check(pass, 'the discharge state is declared an interpretation', any(strcmp({a.kind}, 'interpretation') & strcmp({a.equation}, '(5-25)')));
pass = check(pass, 'pressure ratio 3.6 is marked as above the detailed validation', B.flags.evidence.phiInside && ~isempty(strfind(B.flags.evidence.pressureRatio, 'above detailed'))); %#ok<STREMP>
txt = evalc('impellerAnalysis(D.a, ''Verbose'', true);');
pass = check(pass, 'the print names the missing root and the omission', ~isempty(strfind(txt, 'NO ROOT')) && ~isempty(strfind(txt, 'DEPENDS ON THE READING')) && ~isempty(strfind(txt, 'CURVATURE CORRECTION NOT APPLIED'))); %#ok<STREMP>

fprintf('\n[refusals]\n');
x = D.b;  x.cfg.impellerType = 'shrouded';  pass = check(pass, 'covered impeller', fails(@() impellerAnalysis(x), 'open impellers'));
x = D.b;  x.inlet.state.Cu1 = 10;           pass = check(pass, 'swirl at the inlet', fails(@() impellerAnalysis(x), 'axial inflow'));
x = D.b;  x.throat.capBinding = true;       pass = check(pass, 'throat search ended at its limit', fails(@() impellerAnalysis(x), 'throat'));
pass = check(pass, 'incomplete design', fails(@() impellerAnalysis(rmfield(D.b, 'throat')), 'throat'));

if pass, fprintf('\nALL TESTS PASSED\n'); else, fprintf('\nSOME TESTS FAILED\n'); end
end

function d = point(a, i)
s = sourceOptions('thesis');  ws = warning('off', 'all');  d = [];
b = {'model', 'jetcat', 'N', 73576.15382, 'opts.inlet.alpha1p_bar_deg', a, 'opts.inlet.i1_bar_deg', i, 'opts.export.writeCSV', false, 'opts.export.writeBladeGen', false, 'opts.export.writeSurfaces', false};
evalc('d = meanlineSolve(meanlineConfig(1, b{:}, s{:}));');  warning(ws);
end

function c = coef(r, n), c = r.losses.coefficient(strcmp(r.losses.name, n)); end

function y = fails(f, word)
y = false;
try, f(); catch e, y = ~isempty(strfind(e.message, word)); end %#ok<STREMP>
end

function pass = check(pass, nm, ok)
if ok, fprintf('  pass  %s\n', nm); else, fprintf('  FAIL  %s\n', nm);  pass = false; end
end
