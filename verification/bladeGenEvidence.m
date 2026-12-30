function out = bladeGenEvidence(outDir, varargin)
% BLADEGENEVIDENCE  Before-and-after evidence for the BladeGen exporter.
%
%   addpath('verification');  bladeGenEvidence            % from the package folder
%   bladeGenEvidence('myFolder', 'FromBladeGen', 'exported.rtzt', 'Units', 'm')
%
% WHAT IT DOES
%   1 solves JetCat mode 1 with D1 to D4 named (80 000 rpm);
%   2 writes impeller_before.rtzt (r, theta, z blended linearly between hub
%     and shroud, the export until 29 December 2026) and impeller_after.rtzt
%     (exportBladeGen.m);
%   3 reads both back and compares them with the straight-line-element surface
%     X = (1-f) X_h + f X_s (Aungier 2000, eq 7-42): distance, leading-edge
%     metal angle, wrap; for 5, 11 and 21 layers;
%   4 runs testBladeGenExport;
%   5 with 'FromBladeGen': compares a meanline file that BladeGen has
%     exported after import with the same surface (rtztAgainstSurface.m).
% Everything goes to outDir ('bladegen_evidence'), the text to evidence.txt.
% The BEFORE file is made here, not by the earlier program version; docs/16
% records that the two agree digit for digit.
if nargin < 1 || isempty(outDir), outDir = 'bladegen_evidence'; end
p = inputParser;  p.addParameter('FromBladeGen', '');  p.addParameter('Units', 'm');  p.addParameter('ThetaSign', 1);  p.addParameter('Theta0', 0);
p.addParameter('Suite', true);  p.parse(varargin{:});  o = p.Results;
root = fileparts(fileparts(mfilename('fullpath')));  addpath(root);  addpath(fullfile(root, 'verification'));
if ~exist(outDir, 'dir'), mkdir(outDir); end
deg = pi/180;  ws = warning('off', 'all');  x = sourceOptions('thesis');  d = [];
evalc('d = meanlineSolve(meanlineConfig(1, ''model'', ''jetcat'', ''opts.export.writeCSV'', false, ''opts.export.writeBladeGen'', false, ''opts.export.writeSurfaces'', false, x{:}));');
g = d.geom;  Z = d.outer.ZI_round;  fid = fopen(fullfile(outDir, 'evidence.txt'), 'w');
if exist('OCTAVE_VERSION', 'builtin'), prog = ['Octave ' version]; else, prog = ['MATLAB ' version]; end
say = @(varargin) both(fid, varargin{:});
say('BladeGen export, before and after. %s, %s\n', prog, datestr(now)); %#ok<TNOW1,DATST>
say('JetCat mode 1, D1 to D4, %.0f rpm, %d blades, r2 %.4f mm\n', d.cfg.N, Z, 1e3*d.cfg.r2);
say('wrap at the trailing edge: hub %.4f deg, shroud %.4f deg; largest hub-shroud difference %.4f deg\n\n', g.theta_h(end)/deg, g.theta_s(end)/deg, max(abs(g.theta_h(:) - g.theta_s(:)))/deg);
out.maxDist = [];  out.maxBeta = [];
for NL = [5 11 21]
    nm = sprintf('impeller_after_%d', NL);
    exportBladeGen(g, Z, 'Dir', outDir, 'Name', nm, 'Nlayers', NL, 'Verbose', false);
    A = readRtzt(fullfile(outDir, [nm '.rtzt']));  B = A;  f = (0:NL-1)/(NL-1);
    for k = 1:NL
        B.blade.r{k} = (1-f(k))*g.hub_r(:) + f(k)*g.shr_r(:);  B.blade.z{k} = (1-f(k))*g.hub_z(:) + f(k)*g.shr_z(:);
        B.blade.theta{k} = (1-f(k))*g.theta_h(:) + f(k)*g.theta_s(:);
    end
    if NL == 5, writeRtzt(fullfile(outDir, 'impeller_before_5.rtzt'), B); end
    a = row(A, g, f);  b = row(B, g, f);
    say('%d layers\n%8s | %10s %10s %8s | %10s %10s | %10s %10s %10s\n', NL, 'span', 'before mm', 'at zeta', 'in r', 'after mm', 'thk err mm', 'surface', 'before', 'after deg');
    for k = 1:NL
        say('%8.3f | %10.4f %10.2f %8.4f | %10.1e %10.1e | %10.4f %10.4f %10.4f\n', f(k), 1e3*b.d(k), b.zeta(k), 1e3*b.dr(k), 1e3*a.d(k), 1e3*a.t(k), a.s(k)/deg, b.b(k)/deg, a.b(k)/deg);
    end
    say('largest: distance %.4f mm before, %.1e mm after; leading-edge angle %.4f deg before, %.4f deg after\n\n', 1e3*max(b.d), 1e3*max(a.d), max(abs(b.b - b.s))/deg, max(abs(a.b - a.s))/deg);
    out.maxDist(end+1,:) = [max(b.d), max(a.d)];  out.maxBeta(end+1,:) = [max(abs(b.b - b.s)), max(abs(a.b - a.s))];
end
if ~isempty(o.FromBladeGen)
    D = rtztAgainstSurface(o.FromBladeGen, g, 'Units', o.Units, 'ThetaSign', o.ThetaSign, 'Theta0', o.Theta0);  out.fromBladeGen = D;
    say('FILE FROM BLADEGEN %s: distance to the nearest straight-line element\n', o.FromBladeGen);
    for L = D.layer, say('  span %.4f, %4d points: largest %.5f mm, mean %.5f mm; leading-edge angle %.4f, surface %.4f deg\n', L.span, L.points, 1e3*L.maxDist, 1e3*L.meanDist, L.betaFile/deg, L.betaSurface/deg); end
end
if o.Suite, T = evalc('out.pass = testBladeGenExport();');  say('%s', T); end
fclose(fid);  warning(ws);
end

function q = row(R, g, f)
% per layer: distance to the own point of the surface, its place, the part
% in r, thickness error, angle of the file and of the surface
z = g.zeta(:);
for k = 1:numel(f)
    X = (1-f(k))*g.camber3D_hub + f(k)*g.camber3D_shr;  r = R.blade.r{k};  t = R.blade.theta{k};
    Y = [r.*cos(t), r.*sin(t), R.blade.z{k}];
    [q.d(k), i] = max(sqrt(sum((Y - X).^2, 2)));  q.zeta(k) = z(i);  q.dr(k) = max(abs(r - hypot(X(:,1), X(:,2))));
    q.t(k) = max(abs(R.blade.t{k} - (1-f(k))*g.thick_hub(:) - f(k)*g.thick_shr(:)));
    q.b(k) = ang(Y);  q.s(k) = ang(X);
end
end

function b = ang(X)
% metal angle at the first point, three-point differences in x, y, z
v = [-3 4 -1]*X(1:3,:)/2;  c = X(1,1:2)/hypot(X(1,1), X(1,2));
b = atan((c(1)*v(2) - c(2)*v(1))/hypot(c*v(1:2).', v(3)));
end

function writeRtzt(fn, R)
fid = fopen(fn, 'w');  B = R.blade;  fprintf(fid, '%d\n0\n0.500000\n%d %s\n', R.nBlades, numel(B.span), B.flag);
for k = 1:numel(B.span), fprintf(fid, '%.6f %d\n', B.span(k), numel(B.r{k}));  fprintf(fid, '%.8f %.8f %.8f %.8f\n', [B.r{k}, B.theta{k}, B.z{k}, B.t{k}].'); end
fclose(fid);
end

function both(fid, varargin), fprintf(varargin{:});  fprintf(fid, varargin{:}); end
