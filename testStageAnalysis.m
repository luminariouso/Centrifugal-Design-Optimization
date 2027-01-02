function pass = testStageAnalysis(varargin)
% TESTSTAGEANALYSIS  Tests of the optional functions stageAnalysis.m,
% exitGeometry.m, exitAnalysis.m, vanedAnalysis.m and cascadeAnalysis.m
% (docs/22, docs/23). Reference numbers: the independent assessment of
% 1 January 2027 and verification/stage_analysis_check.py. No measurement of
% this compressor is involved.
%
%   pass = testStageAnalysis()                 solves five designs, about 3 minutes in Octave
%   pass = testStageAnalysis('Designs', D)     D: struct with the solved designs a, b, c, e, v
%
% a: 62/+8     exit closes only with the actual state      c: 64/+14   no choking loss in the impeller
% b: 64/+8     both readings close                         e: 54.23/0  reference inlet, throat too small
% v: 64/+8, wheel sized for a vaned diffuser (existing option, diagnostic)
p = inputParser;  p.addParameter('Designs', []);  p.parse(varargin{:});
here = fileparts(mfilename('fullpath'));  addpath(here);  addpath(fullfile(here, 'verification'));
fprintf('\n=== OPTIONAL STAGE ANALYSIS: INTERFACE, VANELESS DIFFUSER, RADIAL-TO-AXIAL EXIT ===\n');
D = p.Results.Designs;  pass = true;  deg = pi/180;
if isempty(D)
    q = stageCases({'62/8', '64/8', '64/14', '54.2304065909/0', '64/8 vaned'});  D = struct('a', q{1}, 'b', q{2}, 'c', q{3}, 'e', q{4}, 'v', q{5});
end
I.a = impellerAnalysis(D.a);  I.b = impellerAnalysis(D.b);  I.c = impellerAnalysis(D.c);  I.e = impellerAnalysis(D.e);  I.v = impellerAnalysis(D.v);
G = exitGeometry(D.b, 'Impeller', I.b);
A = stageAnalysis(D.a, 'Impeller', I.a);  B = stageAnalysis(D.b, 'Impeller', I.b, 'Exit', G);  C = stageAnalysis(D.c, 'Impeller', I.c);  E = stageAnalysis(D.e, 'Impeller', I.e);
near = @(x, y, tol) all(abs(x(:)./y(:) - 1) < tol);
run5 = @(d, a, varargin) stageAnalysis(d, 'Impeller', a, varargin{:});

fprintf('\n[opt-in: nothing else in the package knows these functions]\n');
own = {'stageAnalysis', 'exitGeometry', 'exitAnalysis', 'vanedAnalysis', 'cascadeAnalysis'};  L = dir(fullfile(here, '*.m'));  hit = {};
for i = 1:numel(L)
    if any(strcmp(L(i).name(1:end-2), [own, {'testStageAnalysis', 'testImpellerAnalysis'}])), continue, end
    t = fileread(fullfile(here, L(i).name));
    for k = 1:numel(own), if ~isempty(strfind(t, own{k})), hit{end+1} = L(i).name; end, end %#ok<AGROW,STREMP>
end
pass = check(pass, 'no other package file calls or mentions them', isempty(hit));

fprintf('\n[the seven station-5 pressure ratios of the assessment]\n');
pass = check(pass, '62/+8: primary NO EXIT STATE, sensitivity 3.018552',      strcmp(A.entropy.status, 'no exit state') && strcmp(A.entropy.vaneless.status, 'not evaluated') && isnan(A.entropy.vaneless.PR) && near(A.actual.vaneless.PR, 3.018552, 3e-7));
pass = check(pass, '64/+8: 3.325006 and 3.431127',                            near([B.entropy.vaneless.PR B.actual.vaneless.PR], [3.325006 3.431127], 3e-7));
pass = check(pass, '64/+14: 3.382583 and 3.477204',                           near([C.entropy.vaneless.PR C.actual.vaneless.PR], [3.382583 3.477204], 3e-7));
pass = check(pass, 'mass flow if the blade velocities were copied: 11.385, 10.405, 11.390 % too much', near(100*[A.actual.interface.residual.massIfVelocitiesWereCopied, B.entropy.interface.residual.massIfVelocitiesWereCopied, C.entropy.interface.residual.massIfVelocitiesWereCopied], [11.385 10.405 11.390], 1e-4));

fprintf('\n[interface: (5-36), (5-39), (5-43), p. 90 and 102]\n');
r = [];  for q = {A.actual, B.entropy, B.actual, C.entropy, C.actual}, z = q{1}.interface.residual;  r = [r; z.mass; z.energy; z.angularMomentum; z.totalPressure; z.parasitic]; end %#ok<AGROW>
pass = check(pass, sprintf('mass, energy, angular momentum, total pressure, parasitic heat: largest residual %.0e', max(abs(r))), max(abs(r)) < 1e-11);
w = B.entropy.interface.balance;
pass = check(pass, 'the same four values listed before and behind the transition: 0.90 kg/s, 436.839 K, 19.0531 m^2/s, 344.750 kPa', near(w.before, w.after, 1e-12) && near(w.before, [0.90; 436.83909; 19.053119; 344749.69], 1e-7));
b = B.entropy;  cp = D.b.gas.cp;  U2 = D.b.duty.U2;
pass = check(pass, 'passage state carries no parasitic work: T + C^2/2cp + I_par U2^2/cp = T02', near(b.passage.T + b.passage.C^2/(2*cp) + D.b.coeff.I_par*U2^2/cp, b.totals.T0, 1e-12) && b.totals.parasiticT > 3.7 && b.totals.parasiticT < 3.8);
pass = check(pass, 'passage and annulus are different static states', b.interface.Cm < 0.9*b.passage.Cm && b.interface.p > b.passage.p && b.interface.T > b.passage.T);
rough = b.passage.Cm*b.passage.area/b.interface.area;
pass = check(pass, 'annulus velocity is (5-38) with the density solved for: Cm = Cm,mix rho2/rho', near(b.interface.Cm, rough*b.passage.rho/b.interface.rho, 1e-11) && b.interface.Cm < rough);
M = run5(D.b, I.b, 'Interface', 'mixedOut');  X = run5(D.b, I.b, 'Interface', 'legacy');
pass = check(pass, 'control: mixedOut charges the mixing again, 0.007 to 0.010 in pressure ratio', M.entropy.interface.p0 < b.totals.p0 && b.vaneless.PR - M.entropy.vaneless.PR > 0.006 && B.actual.vaneless.PR - M.actual.vaneless.PR < 0.011 && M.entropy.vaneless.PR < b.vaneless.PR);
pass = check(pass, 'control: legacy violates mass conservation and the residual says so', X.entropy.interface.residual.mass > 0.1);
pass = check(pass, 'the numbers of the sizing stand apart', isfield(B.design, 'PR_stage') && B.design.PR_stage == D.b.stage.PR_stage && ~isfield(B.entropy, 'PR_stage'));

fprintf('\n[vaneless diffuser]\n');
Z0 = run5(D.b, I.b, 'Friction', 0, 'ConsistentGas', true);  v = Z0.entropy.vaneless;
pass = check(pass, 'no friction: total pressure and angular momentum constant to 1e-8', near(v.station.p0, b.totals.p0*[1;1;1], 1e-8) && near(v.station.r.*v.station.Cu, v.station.r(1)*v.station.Cu(1)*[1;1;1], 1e-8) && abs(v.omega) < 1e-7);
n = [100 200 400 800];  pr = zeros(1, 4);  for i = 1:4, t = run5(D.b, I.b, 'Steps', n(i));  pr(i) = t.entropy.vaneless.PR; end
pass = check(pass, sprintf('integration steps: 400 to 800 changes the pressure ratio by %.0e, error falls at least 15 times per halving', abs(pr(4)/pr(3) - 1)), abs(pr(4)/pr(3) - 1) < 1e-7 && abs(pr(2) - pr(3)) < abs(pr(1) - pr(2))/15 + 1e-12);
S = run5(D.b, I.b, 'ConsistentGas', true);  w = b.vaneless.PR/S.entropy.vaneless.PR - 1;
pass = check(pass, 'independent Python, consistent gas: 3.3241402 and 3.4302405', near([S.entropy.vaneless.PR S.actual.vaneless.PR], [3.3241402 3.4302405], 3e-8));
pass = check(pass, sprintf('cp = 1005 against gamma R/(gamma - 1): pressure ratio %+.3f %%', 100*w), w > 2.0e-4 && w < 3.0e-4);
pass = check(pass, 'with the consistent gas the total pressure never rises; with the package gas by 0.025 % at the first node', S.entropy.vaneless.residual.totalPressureGain < 1e-12 && b.vaneless.residual.totalPressureGain > 2e-4 && b.vaneless.residual.totalPressureGain < 3e-4);
pass = check(pass, 'wall shear integrated independently closes the angular momentum to 1e-6', abs(b.vaneless.residual.angularMomentum) < 1e-6 && abs(S.entropy.vaneless.residual.angularMomentum) < 1e-6 && S.entropy.vaneless.residual.mass < 1e-7);

fprintf('\n[closures that fail give a status and no number]\n');
pass = check(pass, 'reference inlet: throat screen failed, nothing behind it evaluated', strcmp(E.entropy.status, 'throat screen failed') && strcmp(E.actual.status, 'throat screen failed') && strcmp(E.actual.vaneless.status, 'not evaluated') && strcmp(E.actual.exit.status, 'not evaluated') && isnan(E.actual.vaneless.PR));
d = D.b;  d.cfg.opts.diffuser.b3_b2 = 0.45;  ws = warning('off', 'all');  t = run5(d, I.b);  warning(ws);
pass = check(pass, 'pinch to 45 %: march incomplete, no pressure ratio', strcmp(t.entropy.vaneless.status, 'march incomplete') && isnan(t.entropy.vaneless.PR) && isempty(t.entropy.vaneless.station));
d = D.b;  d.geom.b2geo = 0.5*d.geom.b2geo;  t = run5(d, I.b);
pass = check(pass, 'half the exit width: inlet choked, interface empty', strcmp(t.entropy.vaneless.status, 'inlet choked') && isempty(t.entropy.interface) && isnan(t.entropy.vaneless.PR));
d = D.b;  d.cfg.opts.diffuser.b5_b3 = -1;  t = run5(d, I.b);
pass = check(pass, 'impossible walls: numerical failure with the message of the diffuser', strcmp(t.entropy.vaneless.status, 'numerical failure') && ~isempty(strfind(t.entropy.vaneless.message, 'passage width'))); %#ok<STREMP>

fprintf('\n[vane geometry]\n');
g = G.vane;
pass = check(pass, 'sizing of the assessment: diameter 222.991 mm, r3 70.570, r4 98.685 mm, beta3 33.85 deg, 14 vanes, sizing PR 3.41276', near([2e3*G.rOuter 1e3*g.r3 1e3*g.r4 g.beta3/deg g.Z G.sizing.PR_dropped], [222.991 70.570 98.685 33.845 14 3.41276], 1e-5));
pass = check(pass, 'throat, camber length, middle angle against Python: 18.5876 mm, 50.4516 mm, 33.867 deg', near([1e3*g.throat 1e3*g.LB g.betaMid/deg], [18.58755 50.45161 33.86709], 1e-5));
s = struct('r2', 0.99, 'b2', 0.01, 'r3', 1, 'b3', 0.01, 'r4', 1.01, 'b4', 0.01, 'Z', 3000, 'beta3', 25*deg, 'beta4', 25*deg, 'tLE', 2e-4, 'tMax', 2e-4, 'Rch', 0.01, 'b5', 0.01, 'rows', struct([]));
t = exitGeometry([], 'Fixed', s);  W = 2*pi*sin(25*deg)/3000;
pass = check(pass, 'limit of many vanes: throat = pitch sin(beta) - thickness, length = dr/sin(beta)', near(t.vane.throat, W - 2e-4, 2e-3) && near(t.vane.LB, 0.01/sin(25*deg), 1e-4));
s.r4 = 1.5;  s.Z = 17;  s.beta4 = 38*deg;  s.K3 = 0.7;  s.K4 = 1.2;  t = exitGeometry([], 'Fixed', s);  q = t.vane.camber;  ct = cot(q.beta);  e = q.r/s.r3;  h = e(2) - e(1);  av = (cot(38*deg) - cot(25*deg))/0.5;
pass = check(pass, 'camber line (9-22) to (9-29): both vane angles, end loading K3 and K4, wrap angle from the slope', near([q.beta(1) q.beta(end)], [25 38]*deg, 1e-12) && near([(-3*ct(1) + 4*ct(2) - ct(3))/(2*h*av), (3*ct(end) - 4*ct(end-1) + ct(end-2))/(2*h*av)], [0.7 1.2], 1e-5) && near(q.theta(end), sum((ct(1:end-1)./e(1:end-1) + ct(2:end)./e(2:end))/2)*h, 1e-6));
k = G.criteria;  miss = {k(~[k.ok]).name};
pass = check(pass, 'criteria reported, none enforced: vane angle and effectiveness NOT met, the others met', isequal(miss, {'vane inlet angle', 'effectiveness E'}));
pass = check(pass, 'the geometry says for which wheel it was made', strcmp(G.wheelSizedFor, 'vaneless') && ~isempty(strfind(G.source, 'entropy')) && fails(@() exitGeometry(D.a, 'Impeller', I.a), 'no exit state')); %#ok<STREMP>
pass = check(pass, 'outer radius 87.5 mm: the existing sizing finds no geometry', fails(@() exitGeometry(D.b, 'Impeller', I.b, 'rmax', 0.0875), 'no discharge geometry'));

fprintf('\n[radial vanes, section 5.5, by hand]\n');
gas = D.b.gas;  x = b.exit.vanes;  tip = struct('m', D.b.cfg.m_dot, 'T0', b.totals.T0, 'p0', b.exit.station(2).p0, 'rCu', b.exit.station(2).rCu);
c = @(n) x.loss.coefficient(strcmp(x.loss.name, n));  C3 = x.inlet.C;  s3 = sin(g.beta3);  sth = x.area.Ath/x.area.A3;  Cs = x.inlet.Cm/sqrt(s3*sth);
hand = 0.8*((Cs - x.throat.C)/C3)^2 + (g.Z*g.t3/(2*pi*g.r3))^2;  CS = x.inlet.Cm/sin(x.stall.alpha);
pass = check(pass, '(5-62): Cr = sqrt(A3 sin(beta3)/Ath), 15.68 % above choke', near(x.throat.Cr, sqrt(x.area.A3*s3/x.area.Ath), 1e-12) && near(x.throat.ratio, 1.15678, 1e-5));
u = (x.inlet.M*s3)^2;  K = g.r3/g.throat*(cos(x.inlet.alpha)/sqrt(1 - sth^2) - 1) + u*cos(g.beta3)/(1 - u);
pass = check(pass, '(5-64) to (5-66): K + K0 = 0.4718 > 0.39, beyond stall', near(x.stall.sum, K, 1e-12) && near(K, 0.471788, 2e-6) && x.stall.stalled && x.stall.incidenceMargin < 0);
pass = check(pass, '(5-71) and, beyond stall, (5-73)', near(c('incidenceMinimum'), hand, 1e-12) && C3 > CS && near(c('incidence'), 0.8*(((C3/CS)^2 - 1)*(x.throat.C/C3)^2 + (1 - Cs/CS)^2), 1e-12));
pass = check(pass, '(5-84) and mass conservation at the discharge', near(b.exit.vanes.out.p0, tip.p0 - (tip.p0 - x.inlet.p)*sum(x.loss.coefficient), 1e-13) && abs(x.residual.mass) < 1e-12 && abs(x.residual.energy) < 1e-12);
t = vanedAnalysis(tip, g, gas, 'Losses', false);
pass = check(pass, 'all coefficients zero: total pressure unchanged, static state isentropic', t.out.p0 == tip.p0 && near(t.exit.p, tip.p0*(t.exit.T/tip.T0)^3.5, 1e-12) && t.cp > x.cp);
h = g;  h.beta3 = h.beta3 - 6*deg;  h.throat = 0.8*h.throat;  t = vanedAnalysis(tip, h, gas);
pass = check(pass, 'small throat: throat choked, no discharge numbers', strcmp(t.status, 'throat choked') && isnan(t.out.p0) && isnan(t.cp));
t = vanedAnalysis(setfield(tip, 'm', 2*tip.m), g, gas); %#ok<SFLD>
pass = check(pass, 'twice the flow: inlet choked', strcmp(t.status, 'inlet choked') && isnan(t.out.p0));
t = vanedDiffuserTable('Quiet', true);  e9 = t.cp_chapter9 - t.cp;  e5 = t.cp_section55 - t.cp;
pass = check(pass, '18 measured diffusers: inlet Mach number 0.500 comes out of Table 9-1 for all sixteen', all(abs(t.M3(1:16) - 0.500) < 2e-3) && all(t.M3(17:18) < 0.1));
pass = check(pass, 'chapter 9 correlation: 15 of 18 within 0.03, as in Fig. 9-6', sum(abs(e9) <= 0.03) == 15 && sqrt(mean(e9.^2)) < 0.022);
pass = check(pass, sprintf('section 5.5, nothing fitted: mean %+.4f, rms %.4f in recovery (stored values)', mean(e5), sqrt(mean(e5.^2))), abs(mean(e5) - 0.012786) < 2e-5 && abs(sqrt(mean(e5.^2)) - 0.052408) < 2e-5);

fprintf('\n[axial rows, section 5.2, by hand]\n');
w = G.rows(1);  y = b.exit.rows(1);  th = (w.bladeIn - w.bladeOut)/deg;  sg = w.Z*w.chord/(2*pi*w.rMean);  gm = (w.bladeIn + w.bladeMid + w.bladeOut)/3/deg;
is = (3.6 + th/3.42)*sqrt(sg) + gm - w.bladeIn/deg;  dv = th*(0.92*0.25 + 0.002*w.bladeOut/deg)/(sqrt(sg) - 0.002*th);
pass = check(pass, '(5-15) deviation and (5-17) incidence of minimum loss', near([y.deviation/deg y.optimum/deg], [dv is], 1e-10));
f5 = struct('m', tip.m, 'T0', tip.T0, 'p0', b.exit.station(6).p0, 'rCu', b.exit.station(6).rCu);  om = zeros(1, 3);
for i = 1:3, z = w;  z.bladeIn = w.bladeIn + (y.incidence - y.optimum) + (i - 2)*6*deg;  z.bladeOut = z.bladeIn - th*deg;  z.bladeMid = (z.bladeIn + z.bladeOut)/2;  t = cascadeAnalysis(f5, z, gas);  om(i) = t.X; end
pass = check(pass, 'loss parameter X: 0 at the optimum, rising on both sides', abs(om(2)) < 0.15 && om(1) > 0.2 && om(3) < -0.2);

fprintf('\n[radial-to-axial system on one geometry for both readings]\n');
T = run5(D.b, I.b, 'Exit', G, 'ConsistentGas', true);
pass = check(pass, 'independent Python, consistent gas: stage pressure ratio 3.29059 and 3.37074', near([T.entropy.exit.PR T.actual.exit.PR], [3.29059 3.37074], 3e-5));
pass = check(pass, 'package gas: 3.291273 and 3.371487 on one geometry; the sizing rated it 3.412755', near([b.exit.PR B.actual.exit.PR G.sizing.PR_dropped], [3.291273 3.371487 3.412755], 3e-7) && isequal(B.exitGeometry.vane, G.vane) && isequal(B.exitGeometry.bend, G.bend));
s = [b.exit.station, B.actual.exit.station];  q = [b.exit.component, B.actual.exit.component];
pass = check(pass, 'mass and energy at every station, total temperature through every component', max(abs([s.massResidual])) < 1e-10 && max(abs([s.energyResidual])) < 1e-10 && max(abs([q.T0change])) < 1e-14);
pass = check(pass, 'angular momentum: independent wall and vane torques close to 1e-4', max(abs([q.momentumResidual])) < 1e-4);
pass = check(pass, 'total pressure falls through every component and the shares add up to 1', all([q.dp0] > 0) && near(sum([b.exit.component.share]), 1, 1e-12) && near(b.exit.station(1).p0 - b.exit.station(end).p0, sum([b.exit.component.dp0]), 1e-12));
pr = zeros(1, 3);  for i = 1:3, t = run5(D.b, I.b, 'Exit', G, 'Steps', 400*2^(i-1), 'ConsistentGas', true);  pr(i) = t.entropy.exit.PR; end
pass = check(pass, sprintf('steps: bend is first order (ratio %.2f), 400 steps are %.0e from the limit', (pr(1) - pr(2))/(pr(2) - pr(3)), abs(pr(1)/(2*pr(3) - pr(2)) - 1)), abs((pr(1) - pr(2))/(pr(2) - pr(3)) - 2) < 0.1 && abs(pr(1)/(2*pr(3) - pr(2)) - 1) < 1e-4);
s = struct('r2', G.r2, 'b2', G.b2, 'r3', g.r3, 'b3', g.b3, 'r4', g.r4, 'b4', g.b4, 'Z', g.Z, 'beta3', g.beta3, 'beta4', g.beta4, 'tLE', g.tLE, 'tMax', g.tMax, 'Rch', G.bend.Rch, 'b5', G.bend.bOut, 'rows', G.rows, 'roughness', g.roughness, 'alphaC2h', G.gap.alphaC2h);
t = run5(D.b, I.b, 'Exit', exitGeometry([], 'Fixed', s));
pass = check(pass, 'the same geometry typed in by hand gives the same answer', near([t.entropy.exit.PR t.actual.exit.PR], [b.exit.PR B.actual.exit.PR], 1e-12));
s.rows = struct([]);  t = run5(D.b, I.b, 'Exit', exitGeometry([], 'Fixed', s));
pass = check(pass, 'without axial rows the chain ends at station 5', strcmp(t.entropy.exit.status, 'complete') && strcmp(t.entropy.exit.station(end).name, '5 axial annulus') && near(t.entropy.exit.PR, b.exit.station(6).p0/D.b.cfg.P0_1, 1e-12));
h = G;  h.vane.throat = 0.7*h.vane.throat;  t = run5(D.b, I.b, 'Exit', h);
pass = check(pass, 'choked vane throat: the chain stops there, no stage pressure ratio', strcmp(t.entropy.exit.status, 'vanes: throat choked') && isnan(t.entropy.exit.PR) && numel(t.entropy.exit.component) == 1);
pass = check(pass, 'a geometry made for another wheel is refused', fails(@() run5(D.v, I.v, 'Exit', G), 'another wheel'));
t = run5(D.a, I.a, 'Exit', exitGeometry(D.a, 'Impeller', I.a, 'State', 'actual'));
pass = check(pass, 'impeller without exit state: exit system not evaluated, sensitivity reading complete', strcmp(t.entropy.exit.status, 'not evaluated') && isnan(t.entropy.exit.PR) && strcmp(t.actual.exit.status, 'complete'));

fprintf('\n[wheel sized for vanes, diagnostic]\n');
H = exitGeometry(D.v, 'Impeller', I.v);  V = run5(D.v, I.v, 'Exit', H);
pass = check(pass, 'vane angle 26.28 deg, K + K0 = 0.293 (not stalled), pressure ratio 3.48912 and 3.56629', strcmp(H.wheelSizedFor, 'vaned') && near([H.vane.beta3/deg V.entropy.exit.PR V.actual.exit.PR], [26.2805 3.489119 3.566289], 2e-7) && ~V.entropy.exit.vanes.stall.stalled && near(V.entropy.exit.vanes.stall.sum, 0.293013, 2e-6));

txt = evalc('run5(D.b, I.b, ''Exit'', G, ''Verbose'', true);');
pass = check(pass, 'the print names interface, statuses, criteria and the stalled vanes', ~isempty(strfind(txt, 'massAngMom')) && ~isempty(strfind(txt, 'NOT MET')) && ~isempty(strfind(txt, 'station')) && ~isempty(strfind(txt, 'K + K0 0.472 (limit 0.39: STALLED)'))); %#ok<STREMP>

if pass, fprintf('\nALL TESTS PASSED\n'); else, fprintf('\nSOME TESTS FAILED\n'); end
end

function y = fails(f, word)
y = false;
try, f(); catch e, y = ~isempty(strfind(e.message, word)); end %#ok<STREMP>
end

function pass = check(pass, nm, ok)
if ok, fprintf('  pass  %s\n', nm); else, fprintf('  FAIL  %s\n', nm);  pass = false; end
end
