function dumpDesigns(outFile, modes, points, N)
% DUMPDESIGNS  Solve the inlet cases A, B and C of docs/12 and store the designs for the Sprint 2A investigation.
%
%   dumpDesigns('designs.json')          modes 1 and 3 (several minutes)
%   dumpDesigns('designs.json', 1)       mode 1 only
%   dumpDesigns('points.json', [], [62 6; 64 8], 73576.15382)   points [flow angle, requested incidence] of feasibilityMap.m
%
% READ ONLY use of the package: no option is changed except those named here, nothing is written but outFile.
% JetCat duty: 0.9 kg/s, 287 K, 94 598 Pa, r2 = 63.5 mm, D1 to D4 in every case, D7 off, D5 mixedOut, k = 0.010.
%   A  requested mean incidence 0 (reference procedure)          Schiff (3.54) sizing
%   B  generated mean incidence 0                                Schiff (3.54) sizing     EXPERIMENT of docs/12
%   C  generated mean incidence 0                                generated-angle sizing   EXPERIMENT of docs/12
% each without and with D6 (the thinner blade, a sensitivity case). Mode 1 with 14 blades, mode 3 with the selected count.
% The three-dimensional camber lines, thickness and throat are stored as generated. SI units, radians.
if nargin < 2, modes = [1 3]; end
if nargin < 3, points = zeros(0, 2); end
here = fileparts(mfilename('fullpath'));  addpath(fileparts(here));  addpath(fullfile(fileparts(here), 'verification'));
ws = warning('off', 'all');  S = struct();
G = {'', {}; '_D6', {'D6'}};  X0 = sourceOptions('D1', 'D2', 'D3', 'D4');
X = {'A', {}; 'B', exper('linear'); 'C', exper('generated')};
for m = modes
    for g = 1:2
        for c = 1:3
            b = {'opts.export.writeCSV', false, 'opts.export.writeBladeGen', false, 'opts.export.writeSurfaces', false};
            if m == 1, b = [b, {'model', 'jetcat', 'opts.outer.Zforce', 14}]; %#ok<AGROW>
            else,      b = [b, {'m_dot', 0.9, 'PR', 3.6, 'opts.designPoint.r2max', 0.0635}]; end %#ok<AGROW>
            o = sourceOptions('D1', 'D2', 'D3', 'D4', G{g,2}{:});
            d = [];  evalc('d = meanlineSolve(meanlineConfig(m, b{:}, o{:}, X{c,2}{:}));');
            S.(sprintf('M%d_%s%s', m, X{c,1}, G{g,1})) = pack(d);
            fprintf('mode %d, case %s%s: converged %d, N %.1f, Z %d, generated mean incidence %+.4f deg\n', m, X{c,1}, G{g,1}, ...
                    d.converged.all, d.cfg.N, d.outer.ZI_round, d.checks.leadingEdge.station(2).i_real*180/pi);
        end
    end
end
for q = 1:size(points, 1)
    a = points(q,1);  i = points(q,2);  d = [];
    b = {'model', 'jetcat', 'N', N, 'opts.inlet.alpha1p_bar_deg', a, 'opts.inlet.i1_bar_deg', i, ...
         'opts.export.writeCSV', false, 'opts.export.writeBladeGen', false, 'opts.export.writeSurfaces', false};
    evalc('d = meanlineSolve(meanlineConfig(1, b{:}, X0{:}));');
    S.(strrep(sprintf('P_%g_%g', a, i), '.', 'p')) = pack(d);
    fprintf('point %g deg, %g deg: converged %d, Z %d, margin %+.4f\n', a, i, d.converged.all, d.outer.ZI_round, d.throat.margin_geo);
end
warning(ws);
f = fopen(outFile, 'w');  fprintf(f, '%s', jsonencode(S));  fclose(f);
end

function x = exper(law)
x = {'opts.experiment.generatedTarget', 'prescribed', 'opts.experiment.generatedIncidence_deg', 0, 'opts.experiment.inletAngleLaw', law};
end

function s = pack(d)
s = struct();  c = d.cfg;  s.duty = struct('m_dot', c.m_dot, 'N', c.N, 'r2', c.r2, 'r1h', c.r1h, 'T01', c.T0_1, 'P01', c.P0_1, ...
    'alpha1p_deg', c.opts.inlet.alpha1p_bar_deg, 'clearance', c.opts.corr.clearance, 'Ra', c.opts.corr.Ra);
s.gas = struct('gamma', d.gas.gamma, 'cp', d.gas.cp, 'R', d.gas.R);
s.inlet = plain(d.inlet);  s.outer = plain(d.outer);  s.coeff = plain(d.coeff);  s.corr = plain(d.corr);  s.stage = plain(d.stage);
g = d.geom;  k = {'zeta', 'hub_z', 'hub_r', 's_hub', 'shr_z', 'shr_r', 's_shr', 'beta_h', 'beta_s', 'theta_h', 'theta_s', 'thick_hub', 'thick_shr', ...
    'camber3D_hub', 'camber3D_shr', 'b2geo', 'tB1', 'tB2', 'gap', 'A_target', 'A1eff', 'K', 'ZI'};
for q = 1:numel(k), s.geom.(k{q}) = g.(k{q}); end
t = d.throat;  s.throat = plain(rmfield(t, 'tg'));  s.throat.P = t.tg.P;  s.throat.Q = t.tg.Q;  s.throat.e = t.tg.e;  s.throat.strip = t.tg.strip;
s.tip = plain(d.tipTransition);  s.leadingEdge = d.checks.leadingEdge;
if ~isempty(d.diffuser), s.diffuser = scalars(d.diffuser); end
lt = d.lossTrace;  s.lossTrace = struct('name', {lt.name}, 'dsR', lt.dsR, 'points', lt.points, 'P0out', lt.P0out, 'closure', lt.closure);
end

function t = plain(s)                                                % drops function handles, keeps numbers, text and nested structs
t = struct();  f = fieldnames(s);
for k = 1:numel(f)
    v = s.(f{k});
    if isnumeric(v) || islogical(v) || ischar(v), t.(f{k}) = v;
    elseif isstruct(v) && isscalar(v), t.(f{k}) = plain(v); end
end
end

function t = scalars(s)
t = struct();  f = fieldnames(s);
for k = 1:numel(f), if isnumeric(s.(f{k})) && isscalar(s.(f{k})), t.(f{k}) = s.(f{k}); end, end
end
