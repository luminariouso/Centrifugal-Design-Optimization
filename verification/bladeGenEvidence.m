function out = bladeGenEvidence(outDir, varargin)
% BLADEGENEVIDENCE  Before-and-after evidence for the BladeGen exporter.
%
%   addpath('verification');  bladeGenEvidence            % from the package folder
%   bladeGenEvidence('myFolder', 'FromBladeGen', 'exported.rtzt', 'Units', 'm')
%
% WHAT IT DOES
%   1 solves JetCat mode 1 with D1 to D4 named (80 000 rpm);
%   2 writes impeller_before_<n>.rtzt (r, theta, z blended linearly between
%     hub and shroud, the export until 29 December 2026) and, with
%     exportBladeGen.m, impeller_after_<n>.rtzt for n = 5, 15 and 21 layers,
%     each with its surface table impeller_after_<n>_blade_surfaces.csv;
%   3 reads all back and compares them with the straight-line-element surface
%     X = (1-f) X_h + f X_s (Aungier 2000, eq 7-42): distance, leading-edge
%     metal angle, thickness;
%   4 writes the blade cut at r2 as extra files (bladeTrailingEdge.m) and
%     checks
%     that both flanks end there, once at constant span fraction (the reference
%     file, impeller_te_r2_*) and once on surfaces of revolution (impeller_te_r2_rev_*):
%     position of the corners, metal, blockage, throat over the number of spans;
%   5 runs testBladeGenExport;
%   6 with 'FromBladeGen' (meanline file) and 'Profile' (profiles for
%     TurboGrid): checks what BladeGen has exported (checkBladeGenReturn.m).
%     'Edge' 'normal' or 'constantRadius', 'Layers' the number imported.
% FILES  outDir ('bladegen_evidence'): evidence.txt; a check of returned files
%   goes to return_<name>.txt. An existing report is never replaced: the new
%   one gets a number.
% STATUS  out.pass is the state of the package's own tests ONLY. A returned
%   blade has its own state, out.returned.status: pass, fail or unverified;
%   'unverified' as long as no file from BladeGen is given.
% The BEFORE files are made here, not by the earlier program version; docs/16
% records that the two agree digit for digit.
if nargin < 1 || isempty(outDir), outDir = 'bladegen_evidence'; end
p = inputParser;  p.addParameter('FromBladeGen', '');  p.addParameter('Units', 'm');  p.addParameter('ThetaSign', 1);  p.addParameter('Theta0', 0);
p.addParameter('Suite', true);  p.addParameter('Profile', '');  p.addParameter('ProfileUnits', 'm');  p.addParameter('Edge', 'normal');  p.addParameter('Layers', []);  p.parse(varargin{:});  o = p.Results;
root = fileparts(fileparts(mfilename('fullpath')));  addpath(root);  addpath(fullfile(root, 'verification'));
if ~exist(outDir, 'dir'), mkdir(outDir); end
deg = pi/180;  ws = warning('off', 'all');  x = sourceOptions('thesis');  d = [];
evalc('d = meanlineSolve(meanlineConfig(1, ''model'', ''jetcat'', ''opts.export.writeCSV'', false, ''opts.export.writeBladeGen'', false, ''opts.export.writeSurfaces'', false, x{:}));');
g = d.geom;  Z = d.outer.ZI_round;  fid = fopen(newName(outDir, 'evidence'), 'w');  out.pass = NaN;  out.returned = struct('status', 'unverified');
if exist('OCTAVE_VERSION', 'builtin'), prog = ['Octave ' version]; else, prog = ['MATLAB ' version]; end
say = @(varargin) both(fid, varargin{:});
say('BladeGen export, before and after. %s, %s\n', prog, datestr(now)); %#ok<TNOW1,DATST>
say('JetCat mode 1, D1 to D4, %.0f rpm, %d blades, r2 %.4f mm\n', d.cfg.N, Z, 1e3*d.cfg.r2);
say('wrap at the trailing edge: hub %.4f deg, shroud %.4f deg; largest hub-shroud difference %.4f deg\n\n', g.theta_h(end)/deg, g.theta_s(end)/deg, max(abs(g.theta_h(:) - g.theta_s(:)))/deg);
out.maxDist = [];  out.maxBeta = [];
for NL = [5 15 21]
    nm = sprintf('impeller_after_%d', NL);
    exportBladeGen(g, Z, 'Dir', outDir, 'Name', nm, 'Nlayers', NL, 'Verbose', false);  bladeSurface(g, 'Nlayers', NL, 'ExportDir', outDir, 'Name', nm);
    A = readRtzt(fullfile(outDir, [nm '.rtzt']));  B = A;  f = (0:NL-1)/(NL-1);
    for k = 1:NL
        B.blade.r{k} = (1-f(k))*g.hub_r(:) + f(k)*g.shr_r(:);  B.blade.z{k} = (1-f(k))*g.hub_z(:) + f(k)*g.shr_z(:);
        B.blade.theta{k} = (1-f(k))*g.theta_h(:) + f(k)*g.theta_s(:);
    end
    writeRtzt(fullfile(outDir, sprintf('impeller_before_%d.rtzt', NL)), B);
    a = row(A, g, f);  b = row(B, g, f);
    say('%d layers\n%8s | %10s %10s %8s | %10s %10s | %10s %10s %10s\n', NL, 'span', 'before mm', 'at zeta', 'in r', 'after mm', 'thk err mm', 'surface', 'before', 'after deg');
    for k = 1:NL
        say('%8.3f | %10.4f %10.2f %8.4f | %10.1e %10.1e | %10.4f %10.4f %10.4f\n', f(k), 1e3*b.d(k), b.zeta(k), 1e3*b.dr(k), 1e3*a.d(k), 1e3*a.t(k), a.s(k)/deg, b.b(k)/deg, a.b(k)/deg);
    end
    say('largest: distance %.4f mm before, %.1e mm after; leading-edge angle %.4f deg before, %.4f deg after\n\n', 1e3*max(b.d), 1e3*max(a.d), max(abs(b.b - b.s))/deg, max(abs(a.b - a.s))/deg);
    out.maxDist(end+1,:) = [max(b.d), max(a.d)];  out.maxBeta(end+1,:) = [max(abs(b.b - b.s)), max(abs(a.b - a.s))];
end
files = exportBladeGen(g, Z, 'Dir', outDir, 'Name', 'impeller', 'Nlayers', 15, 'TrailingEdge', 'constantRadius', 'Verbose', false);
te = bladeTrailingEdge(g, 'Nlayers', 15);  P = readProfileCurve(files{~cellfun(@isempty, regexp(files, '_te_r2_profile'))});  e = 0;
for k = 1:numel(P), i = strncmp(P(k).mark, 'te', 2);  e = max(e, max(abs(hypot(P(k).xyz(i,1), P(k).xyz(i,2)) - te.r2))); end
out.edge = struct('before', te.rCorner, 'after', e, 'extension', te.mShort);
say('TRAILING EDGE, 15 layers: flanks end at r %.4f to %.4f mm and %.4f to %.4f mm; cut blade: both at r2 = %.4f mm within %.1e mm\n', 1e3*min(te.rCorner(1,:)), 1e3*max(te.rCorner(1,:)), 1e3*min(te.rCorner(2,:)), 1e3*max(te.rCorner(2,:)), 1e3*te.r2, 1e3*e);
say('  camber beyond r2 that the short flank needs %.4f mm (first order %.4f); metal on r2 per blade %.4f mm, uncut blade %.4f mm; from Aungier (7-49) %.4f mm\n\n', 1e3*te.mShort, 1e3*te.mFirst, 1e3*max(te.tTheta), 1e3*max(te.onR2), 1e3*te.vsAungier);
% what the uncut edge means for the exit section r = r2, against what the design assumes (Schiff 3.60: metal t/cos(beta2) per blade)
u = d.outer;  c = 2*pi*te.r2;  q = [g.tB2/cos(u.beta2), mean(te.tTheta), mean(te.onR2)];  A = (c - Z*q)*g.b2geo;  U2 = d.duty.omega*te.r2;  Cm = u.Cm2*A(1)./A;
I = u.sigma*(1 + u.lambda*Cm*tan(u.beta2)/U2);  nm = {'design equation', 'cut at r2', 'uncut'};
say('EXIT SECTION on r2 (Cm2 from continuity with the design density; work: sigma (1 + lambda Cm2 tan(beta2)/U2), all else kept)\n');
for k = 1:3, say('  %-16s metal per blade %.4f mm, blocked %.2f %%, open area %.2f mm2 (%+.2f %%), Cm2 %.2f m/s, work coefficient %.4f (%+.2f %%)\n', nm{k}, 1e3*q(k), 100*Z*q(k)/c, 1e6*A(k), 100*(A(k)/A(1)-1), Cm(k), I(k), 100*(I(k)/I(1)-1)); end
say('  uncut blade: largest radius %.4f mm (%+.3f %%), blade speed there %.1f against %.1f m/s, squared %+.2f %%\n', 1e3*max(te.rCorner(:)), 100*(max(te.rCorner(:))/te.r2 - 1), d.duty.omega*max(te.rCorner(:)), U2, 100*((max(te.rCorner(:))/te.r2)^2 - 1));
say('  metal angle at r2: camber %.3f deg, flanks of the cut blade %.3f and %.3f deg, mean %.3f deg\n\n', u.beta2/deg, te.betaFlank(1,1)/deg, te.betaFlank(2,1)/deg, mean(te.betaFlank(:,1))/deg);
out.exit = struct('metal', q, 'area', A, 'Cm2', Cm, 'work', I);
% where the two corners of each section are, for both ways to run the sections
fr = exportBladeGen(g, Z, 'Dir', outDir, 'Name', 'impeller', 'Nlayers', 15, 'TrailingEdge', 'constantRadius', 'Sections', 'revolution', 'Verbose', false);
fr = {files{~cellfun(@isempty, regexp(files, '_te_r2_profile'))}, fr{~cellfun(@isempty, regexp(fr, '_te_r2_rev_profile'))}};  nm = {'SPAN FRACTION (reference file)', 'REVOLUTION'};
for k = 1:2
    q = profileAgainstBlade(readProfileCurve(fr{k}), g, Z, 'Edge', 'constantRadius');  out.station(k) = q;
    say('CORNERS OF THE CUT EDGE, sections of %s: radius within %.1e mm, axial gap up to %.5f mm (section %d), metal %.5f to %.5f mm, blocked %.4f %%\n', nm{k}, 1e3*max(max(abs(q.r - q.r2))), 1e3*max(q.pairZ), find(q.pairZ == max(q.pairZ), 1), 1e3*min(q.metal), 1e3*max(q.metal), q.blockage);
    say('  edge from hub to shroud %.5f and %.5f mm (design %.5f); hub section up to %.4f mm, shroud section up to %.4f mm away from the contour; throat on %d spans %.3f mm2 (blade %.3f)\n', 1e3*q.width, 1e3*q.widthRef, 1e3*q.wall, q.spans, 1e6*q.A, 1e6*q.Aref);
    [C, a] = deal(checkBladeGenReturn('', g, Z, 'Layers', 15, 'Profile', fr{k}, 'Edge', 'constantRadius'), '');  j = [C.item.part] == 's' & ~strcmp({C.item.status}, 'pass');
    for i = find(j), a = [a, sprintf('%s (%s); ', C.item(i).name, C.item(i).status)]; end %#ok<AGROW>
    say('  not passed: %s\n', a);
end
NL = [5 15 21 41 81 161];  a = zeros(size(NL));  for k = 1:numel(NL), b = bladeSurface(g, 'Nlayers', NL(k));  t = throatGeometry(b.pres_xyz, b.suct_xyz, Z, 'Zeta', g.zeta(:));  a(k) = t.A; end
say('THROAT AREA of one and the same blade over the number of spans: %s\n\n', strjoin(arrayfun(@(n, v) sprintf('%d: %.3f mm2 (%+.4f %%)', n, 1e6*v, 100*(v/a(end)-1)), NL, a, 'UniformOutput', false), ', '));
if ~isempty(o.FromBladeGen) || ~isempty(o.Profile)
    [~, nm] = fileparts([o.FromBladeGen o.Profile]);  if ~isempty(o.FromBladeGen), [~, nm] = fileparts(o.FromBladeGen); end
    rep = newName(outDir, ['return_' nm]);
    C = checkBladeGenReturn(o.FromBladeGen, g, Z, 'Units', o.Units, 'ThetaSign', o.ThetaSign, 'Layers', o.Layers, 'Profile', o.Profile, 'ProfileUnits', o.ProfileUnits, 'Edge', o.Edge, 'File', rep);
    out.returned = C;  out.fromBladeGen = C.D;  say('FILES FROM BLADEGEN %s %s\n%s', o.FromBladeGen, o.Profile, fileread(rep));
else, say('FILES FROM BLADEGEN: none given. Transfer through BladeGen UNVERIFIED.\n'); end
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

function f = newName(d, n)
f = fullfile(d, [n '.txt']);  k = 1;
while exist(f, 'file'), k = k + 1;  f = fullfile(d, sprintf('%s_%d.txt', n, k)); end
end

function both(fid, varargin), fprintf(varargin{:});  fprintf(fid, varargin{:}); end
