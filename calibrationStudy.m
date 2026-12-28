function C = calibrationStudy(varargin)
% CALIBRATIONSTUDY  Calibrate the analysis chain against engine data.
%
%   C = calibrationStudy;            % full study, prints tables
%   C = calibrationStudy('Quiet',true)
%   C = calibrationStudy('Source', sourceOptions('legacy'))   % name the formulation
%                                   (verification/sourceOptions.m); {} = package defaults
%
% DATA (all at the engines' rated point, ISA sea level static inlet)
%   JetCat P500   mdot 0.90 kg/s, N 80,000 RPM, D2 127 mm, PR 3.6 (manufacturer,
%                 thesis Table 4.1). eta_s,c = 0.831 is DERIVED by the thesis
%                 cycle reverse-engineering (ch. 4.1), not measured.
%   GT60, TK50, MW54, KJ66   Czarnecki & Olsen (2018) Table 1: measured wheel
%                 (d0, d1, d2, b, beta2, Z = 12) and rated mdot, N, PR.
%                 Only GT60 has an efficiency that is data: compressor map
%                 eta_s = 0.76 (CFD of their stage 0.738). The 0.72/0.73 of
%                 the others are the authors' design ASSUMPTIONS, not data.
%   The micro engines run vaned diffusers out to d4/d2 = c2; here they are
%   represented by the vaneless march out to r5/r2 = c2 until the vaned
%   diffuser module exists. Their tip clearance is 0.15-0.2 mm (paper).
%
% WHAT IS CALIBRATED, AND WHY IN THIS ORDER
%   PR at a given speed is set by TWO things: the work absorbed (I) and the
%   efficiency. One PR value cannot separate them; an efficiency datum can.
%   A  every case with the physical corrections OFF and ON
%   B  work check: the work implied by (PR, eta) where eta is data, against
%      Aungier's I(phi)
%   C  efficiency offset opts.corr.dEta fitted on GT60, the one case with
%      both a measured map efficiency and a measured wheel
%   D  P500: with that offset, the blade work I_B that delivers PR 3.6
%      at 80,000 RPM -> implied backsweep and efficiency vs the cycle value
%   E  TK50/MW54/KJ66: predicted PR at rated speed with the GT60 offset

p = inputParser;
p.addParameter('Quiet', false);
p.addParameter('Source', {});
p.parse(varargin{:});
quiet = p.Results.Quiet;  form = p.Results.Source;

T0 = 288.15;  P0 = 101325;
% name, mdot, N, d2[mm], PR, eta_s (NaN = not data), d0, d1, c2, eps[mm]
E = {'P500', 0.90,  80e3, 127.0, 3.600, 0.831, 24.0, NaN,  1.80,  0.2;
     'GT60', 0.149, 120e3, 60.5, 2.249, 0.76,  12.5, 38.8, 1.586, 0.175;
     'TK50', 0.092, 130e3, 50.0, 1.849, NaN,   11.0, 33.5, 1.72,  0.175;
     'MW54', 0.153, 135e3, 54.0, 2.258, NaN,   13.0, 38.2, 1.629, 0.175;
     'KJ66', 0.184,  95e3, 66.0, 1.945, NaN,   13.5, 46.2, 1.627, 0.175};
gas = gasProperties('air');  k = gas.gamma/(gas.gamma-1);
mk  = @(i, extra) mkcfg(E(i,:), T0, P0, [form, extra]);

% ---------------- A: corrections off / on ----------------
C.A = struct();
say('\n=== A. Uncalibrated: physical corrections OFF -> ON ===\n');
say('%-5s %6s %7s | %7s %7s %7s | %7s %7s %7s | %6s\n', 'case', 'Mu2', 'PRdata', ...
    'PR off', 'PR on', 'err on', 'eta off', 'eta on', 'data', 'deta');
for i = 1:size(E,1)
    d0 = solve(mk(i, {'opts.corr.enabled', false}));
    d1 = solve(mk(i, {}));
    C.A(i).name = E{i,1};
    C.A(i).PR_off = d0.stage.PR_stage;  C.A(i).PR_on = d1.stage.PR_stage;
    C.A(i).eta_off = d0.stage.eta_s_stage;  C.A(i).eta_on = d1.stage.eta_s_stage;
    C.A(i).dEta = d1.corr.applied;  C.A(i).Mu2 = d1.stage.Mu2;
    say('%-5s %6.3f %7.3f | %7.3f %7.3f %+6.1f%% | %7.3f %7.3f %7s | %+6.3f\n', E{i,1}, ...
        d1.stage.Mu2, E{i,5}, d0.stage.PR_stage, d1.stage.PR_stage, ...
        100*(d1.stage.PR_stage/E{i,5}-1), d0.stage.eta_s_stage, d1.stage.eta_s_stage, ...
        numstr(E{i,6}), d1.corr.applied);
end

% ---------------- B: work implied by data ----------------
say('\n=== B. Work check where efficiency is data: I_required vs Aungier I(phi) ===\n');
for i = find(~isnan([E{:,6}]))
    d = solve(mk(i, {}));
    U2 = d.duty.U2;
    Ireq = gas.cp*T0*(E{i,5}^(1/k) - 1)/E{i,6}/U2^2;
    C.B.(E{i,1}) = struct('I_req', Ireq, 'I_aungier', d.coeff.I, 'ratio', Ireq/d.coeff.I);
    say('%-5s I_required = %.4f  Aungier I = %.4f  ratio %.3f\n', E{i,1}, Ireq, d.coeff.I, Ireq/d.coeff.I);
end

% ---------------- C: efficiency offset on GT60 ----------------
iG = 2;
fEta = @(de) getfield(solve(mk(iG, {'opts.corr.dEta', de})), 'stage', 'eta_s_stage') - E{iG,6};
dEtaCal = fzero(fEta, [-0.25 0.05]);
dG = solve(mk(iG, {'opts.corr.dEta', dEtaCal}));
C.C = struct('dEta', dEtaCal, 'PR', dG.stage.PR_stage, 'eta_s', dG.stage.eta_s_stage);
say('\n=== C. Offset fitted on GT60 (map eta_s 0.76): opts.corr.dEta = %+.4f ===\n', dEtaCal);
say('GT60 with offset: eta_s %.4f, PR %.3f (data %.3f, %+.1f%%)\n', dG.stage.eta_s_stage, ...
    dG.stage.PR_stage, E{iG,5}, 100*(dG.stage.PR_stage/E{iG,5}-1));
% sensitivity: CFD value 0.738 instead of the map
dEtaCFD = fzero(@(de) getfield(solve(mk(iG, {'opts.corr.dEta', de})), 'stage', 'eta_s_stage') - 0.738, [-0.25 0.05]);
C.C.dEta_CFD = dEtaCFD;
say('(fitted to the CFD value 0.738 instead: dEta = %+.4f)\n', dEtaCFD);

% ---------------- D: P500 work with the GT60 offset ----------------
iP = 1;
d0 = solve(mk(iP, {'opts.corr.dEta', dEtaCal}));
fPR = @(IB) getfield(solve(mk(iP, {'opts.corr.dEta', dEtaCal, 'opts.work.mode', 'specified', ...
                                   'opts.work.I_B', IB})), 'stage', 'PR_stage') - E{iP,5};
IBcal = fzero(fPR, [0.35 d0.coeff.I_B]);
dP = solve(mk(iP, {'opts.corr.dEta', dEtaCal, 'opts.work.mode', 'specified', 'opts.work.I_B', IBcal}));
C.D = struct('I_B', IBcal, 'I_B_aungier', d0.coeff.I_B, 'beta2_deg', dP.outer.beta2*180/pi, ...
             'beta2_aungier_deg', d0.outer.beta2*180/pi, 'eta_s', dP.stage.eta_s_stage, ...
             'PR', dP.stage.PR_stage, 'Z', dP.outer.ZI);
say('\n=== D. P500 at 80,000 RPM with the GT60 offset ===\n');
say('Aungier work     : I_B %.4f, beta2 %.1f deg -> PR %.3f, eta_s %.4f\n', d0.coeff.I_B, ...
    d0.outer.beta2*180/pi, d0.stage.PR_stage, d0.stage.eta_s_stage);
say('PR 3.6 requires  : I_B %.4f (%.0f%% of Aungier), beta2 %.1f deg -> eta_s %.4f (cycle-derived %.3f)\n', ...
    IBcal, 100*IBcal/d0.coeff.I_B, dP.outer.beta2*180/pi, dP.stage.eta_s_stage, E{iP,6});

% ---------------- E: remaining micro engines ----------------
say('\n=== E. TK50 / MW54 / KJ66 with the GT60 offset (PR is the only datum) ===\n');
for i = 3:5
    d = solve(mk(i, {'opts.corr.dEta', dEtaCal}));
    C.E(i-2) = struct('name', E{i,1}, 'PR', d.stage.PR_stage, 'PRdata', E{i,5}, ...
                      'eta_s', d.stage.eta_s_stage);
    say('%-5s PR %.3f vs %.3f (%+.1f%%), eta_s %.3f\n', E{i,1}, d.stage.PR_stage, E{i,5}, ...
        100*(d.stage.PR_stage/E{i,5}-1), d.stage.eta_s_stage);
end
say('\n');

    function say(varargin), if ~quiet, fprintf(varargin{:}); end, end
end

% ======================================================================
function cfg = mkcfg(e, T0, P0, extra)
r2 = e{4}/2000;
args = {'caseName', e{1}, 'm_dot', e{2}, 'N', e{3}, 'r2', r2, 'PR', e{5}, ...
        'eta', 0.80, 'r1h', e{7}/2000, 'T0_1', T0, 'P0_1', P0, ...
        'opts.diffuser.r5_r2', e{9}, ...
        'opts.corr.clearance', e{10}*1e-3, ...
        'opts.export.writeCSV', false, 'opts.export.writeBladeGen', false, ...
        'opts.export.writeSurfaces', false, 'opts.throat.enabled', false};
if ~strcmp(e{1}, 'P500')
    args = [args, {'opts.diffuser.r3_r2', 1.02, 'opts.diffuser.b3_b2', 1.0}];
end
cfg = meanlineConfig(2, args{:}, extra{:});
end

function d = solve(cfg)
ws = warning('off', 'all');
try
    d = meanlineSolve(cfg);
catch err
    warning(ws);  rethrow(err);
end
warning(ws);
end

function s = numstr(x)
if isnan(x), s = '--'; else, s = sprintf('%.3f', x); end
end
