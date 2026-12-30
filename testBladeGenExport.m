function pass = testBladeGenExport()
% TESTBLADEGENEXPORT  Round trip of the BladeGen file: export, read back,
% compare with the generated blade.
%
%   pass = testBladeGenExport()          % about 1 minute in Octave
%
% The file is read with readRtzt.m, which shares no code with the exporter.
% The coordinates it holds are compared with the straight-line-element
% surface X = (1-f) X_h + f X_s (Aungier 2000, eq 7-42), written out here
% from geo.camber3D_hub and _shr, not taken from exportBladeGen.
%
% TOLERANCE  The file has eight decimals. In metres that is 0.5e-8 m in r and
%   z and 0.5e-8 rad in theta, so a point is right to about 1e-8 m.
% SCOPE  Numerical verification of the files of this package. It says nothing
%   about what BladeGen does after import: see verification/rtztAgainstSurface.m
%   and docs/16 for the comparison with a file that BladeGen has written.
here = fileparts(mfilename('fullpath'));  addpath(here);  addpath(fullfile(here, 'verification'));
ws = warning('off', 'all');  pass = true;  deg = pi/180;  tol = 1.1e-8;
tmp = tempname;  mkdir(tmp);  tidy = onCleanup(@() removeDir(tmp)); %#ok<NASGU>
quiet = {'model', 'jetcat', 'opts.export.writeCSV', false, 'opts.export.writeBladeGen', false, 'opts.export.writeSurfaces', false};
fprintf('\n=== BLADEGEN EXPORT TESTS ===\n');

% -------------------------------------------- round trip, three designs --
C = {'mode 1, D1 to D4', 1, sourceOptions('thesis'); 'mode 3, D1 to D4', 3, sourceOptions('thesis'); 'mode 1, legacy', 1, sourceOptions('legacy')};
for q = 1:size(C, 1)
    d = run_(quiet, C{q,2}, C{q,3});  g = d.geom;  Z = d.outer.ZI_round;
    file = put(g, Z, tmp, sprintf('c%d', q));  R = readRtzt(file);  n = C{q,1};
    pass = check(pass, [n ': structure, one main blade, 5 layers, flag N, spans 0 to 1, all points'], ...
        R.nSplitters == 0 && numel(R.blade) == 1 && strcmp(R.blade.flag, 'N') && max(abs(R.blade.span - (0:4)/4)) < 1e-6 && ...
        all(cellfun(@numel, R.blade.r) == numel(g.zeta)));
    pass = check(pass, [n ': blade count is the integer count of the design'], R.nBlades == Z && Z == round(d.outer.ZI));
    [e, T] = worst(R, g, 1, 1);
    pass = check(pass, sprintf('%s: every layer lies on the straight-line elements (largest %.1e m)', n, e), e < tol);
    pass = check(pass, [n ': hub and shroud layers have the r and z of the generated contours'], ...
        near(R.blade.r{1}, g.hub_r, 6e-9) && near(R.blade.z{1}, g.hub_z, 6e-9) && near(R.blade.r{5}, g.shr_r, 6e-9) && near(R.blade.z{5}, g.shr_z, 6e-9));
    pass = check(pass, [n ': hub and shroud wrap angles are the integrated ones, along the whole blade'], ...
        near(R.blade.theta{1}, g.theta_h, 6e-9) && near(R.blade.theta{5}, g.theta_s, 6e-9));
    pass = check(pass, [n ': thickness in every layer is the thickness of the analysed blade'], T < 6e-9);
    pass = check(pass, [n ': the three points of every element are on one straight line'], straightness(R) < 2*tol);
    % metal angle at the leading edge, from the file alone
    b = zeros(1, 5);  b3 = b;  B = R.blade;
    for k = 1:5
        P = [B.r{k}(1:4), B.theta{k}(1:4), B.z{k}(1:4)];  v = [-11 18 -9 2]*P/6;       % four-point difference, as in surfaceAngle
        b(k) = atan(P(1,1)*v(2)/hypot(v(1), v(3)));
        X = [P(:,1).*cos(P(:,2)), P(:,1).*sin(P(:,2)), P(:,3)];  v = [-3 4 -1]*X(1:3,:)/2;  c = X(1,1:2)/P(1,1);
        b3(k) = atan((c(1)*v(2) - c(2)*v(1))/hypot(c*v(1:2).', v(3)));            % three points in x, y, z, as in leadingEdgeIncidence.m
    end
    a = surfaceAngle(g, (0:4)/4);
    pass = check(pass, sprintf('%s: leading-edge metal angles of the five layers (largest difference %.4f deg)', n, max(abs(b-a))/deg), max(abs(b - a)) < 0.01*deg);
    le = d.checks.leadingEdge.station;  s = [le.beta_real];
    pass = check(pass, [n ': hub and shroud angles are those the inlet check uses'], max(abs(b3([1 5]) - s([1 end]))) < 0.002*deg);
    if q == 1, D = d;  end
end
g = D.geom;  Z = D.outer.ZI_round;

% ------------------------------------- the earlier export must be caught --
old = readRtzt(put(g, Z, tmp, 'old'));  f = old.blade.span;
for k = 1:5                                                    % r, theta, z blended linearly, as before 29 December 2026
    old.blade.r{k} = (1-f(k))*g.hub_r(:) + f(k)*g.shr_r(:);  old.blade.z{k} = (1-f(k))*g.hub_z(:) + f(k)*g.shr_z(:);
    old.blade.theta{k} = (1-f(k))*g.theta_h(:) + f(k)*g.theta_s(:);
end
e = worst(old, g, 1, 1);
pass = check(pass, sprintf('negative control: the earlier cylindrical blend is rejected (%.4f mm off)', 1e3*e), e > 1e-3 && e < 2e-3);

% ------------------------------------------------ units, sign, layers ----
R = readRtzt(put(g, Z, tmp, 'mm', 'Units', 'mm', 'ThetaSign', -1));
e = worst(R, g, 1e-3, -1);
pass = check(pass, sprintf('mm and reversed wrap: same blade (%.1e m)', e), e < 1.1e-8 && max(R.blade.r{1}) > 1);
ok = true;
for NL = [2 3 11 21]
    R = readRtzt(put(g, Z, tmp, sprintf('n%d', NL), 'Nlayers', NL));
    ok = ok && numel(R.blade.span) == NL && worst(R, g, 1, 1) < tol;
end
pass = check(pass, '2, 3, 11 and 21 layers: the count asked for, all on the blade', ok);
bad = false;
try, put(g, Z, tmp, 'x', 'Nlayers', 1); catch, bad = true; end
pass = check(pass, 'one layer is refused', bad);

% ------------------------------ independent comparison without numbering --
V = rtztAgainstSurface(thin(readRtzt(put(g, Z, tmp, 'v'))), g);  W = rtztAgainstSurface(thin(old), g);
pass = check(pass, sprintf('nearest-element distance: %.1e m now, %.3f mm with the earlier blend', V.maxDist, 1e3*W.maxDist), V.maxDist < tol && W.maxDist > 5e-4);

% ------------------------------------------------ wrap beyond 180 deg ----
w = g;  s = 200*deg/max(abs(g.theta_h));  w.theta_h = g.theta_h*s;  w.theta_s = g.theta_s*s;
w.camber3D_hub = [w.hub_r(:).*cos(w.theta_h(:)), w.hub_r(:).*sin(w.theta_h(:)), w.hub_z(:)];
w.camber3D_shr = [w.shr_r(:).*cos(w.theta_s(:)), w.shr_r(:).*sin(w.theta_s(:)), w.shr_z(:)];
R = readRtzt(put(w, Z, tmp, 'wrap'));  j = max(cellfun(@(t) max(abs(diff(t))), R.blade.theta));
pass = check(pass, 'wrap of 200 deg: theta runs through 180 deg without a jump, end value kept', ...
    j < 10*deg && near(R.blade.theta{1}, w.theta_h, 6e-9) && near(R.blade.theta{5}, w.theta_s, 6e-9) && worst(R, w, 1, 1) < tol);
w.theta_s = w.theta_s + pi;  w.camber3D_shr = [w.shr_r(:).*cos(w.theta_s(:)), w.shr_r(:).*sin(w.theta_s(:)), w.shr_z(:)];
bad = false;
try, put(w, Z, tmp, 'x'); catch, bad = true; end
pass = check(pass, 'hub and shroud half a turn apart: refused, no file with a jump', bad);

% ----------------------------------------------------------- thickness ---
t = g;  t.thick_hub = 1.4*g.thick(:);  t.thick_shr = 0.6*g.thick(:);
R = readRtzt(put(t, Z, tmp, 'taper'));
pass = check(pass, 'tapered blade: hub and shroud thickness kept, linear between them', ...
    near(R.blade.t{1}, 1.4*g.thick, 6e-9) && near(R.blade.t{5}, 0.6*g.thick, 6e-9) && near(R.blade.t{3}, g.thick, 6e-9));
[~, E] = exportBladeGen(g, Z, 'Dir', tmp, 'Name', 'q', 'ThicknessAs', 'layerNormal', 'Verbose', false);
R = readRtzt(fullfile(tmp, 'q.rtzt'));  sl = E.secLean;  np = numel(g.zeta);
pass = check(pass, sprintf('ThicknessAs layerNormal: thickness times sec(lean), %.4f to %.4f', min(sl(:)), max(sl(:))), ...
    all(sl(:) >= 1 - 1e-9) && near(R.blade.t{1}, g.thick(:).*sl(:,1), 6e-9) && near(R.blade.t{4}, g.thick(:).*sl(:,4), 6e-9));
pass = check(pass, 'sec(lean) from the angle between surface normal and layer meanline, by finite differences', max(max(abs(sl(3:np-2,:) - leanFactor(g, (0:4)/4)))) < 2e-3);

% ------------------------------------- through the solver, layer count ---
for NL = [5 9]
    c = {'model', 'jetcat', 'opts.export.writeCSV', true, 'opts.export.writeSurfaces', true, 'opts.export.writeBladeGen', true, ...
         'opts.export.Nlayers', NL, 'opts.export.dir', fullfile(tmp, sprintf('s%d', NL))};
    d = run_(c, 1, sourceOptions('thesis'));  fn = d.files(~cellfun(@isempty, regexp(d.files, '[^x]\.rtzt$')));
    fn = fn(cellfun(@isempty, regexp(fn, 'diffuser|deswirl|vane')));  R = readRtzt(fn{1});
    S = csvLayers(d.files);
    pass = check(pass, sprintf('meanlineSolve with %d layers: the BladeGen file and the surfaces CSV both have %d, same mean surface', NL, NL), ...
        numel(R.blade.span) == NL && size(S, 2) == NL && worst(R, d.geom, 1, 1) < tol);
end

% -------------------------------------------------------- .curve files ---
[~, nm] = fileparts(fn{1});  dr = fileparts(fn{1});
H = curve(fullfile(dr, [nm '_hub.curve']));  S = curve(fullfile(dr, [nm '_shroud.curve']));
pass = check(pass, 'hub and shroud .curve files hold z, r of the contours of the .rtzt file', ...
    near(H(:,1), R.blade.z{1}, 1e-8) && near(H(:,2), R.blade.r{1}, 1e-8) && near(S(:,1), R.blade.z{end}, 1e-8) && near(S(:,2), R.blade.r{end}, 1e-8));

% ------------------------------------------------------------- reader ----
txt = fileread(fullfile(tmp, 'c1.rtzt'));  bad = 0;
T = {txt(1:round(end/2)), [txt ' 7'], strrep(txt, '0.500000 ', '0.500000 x'), regexprep(txt, '^\d+', '13.5')};
for k = 1:numel(T)
    fid = fopen(fullfile(tmp, 'bad.rtzt'), 'w');  fprintf(fid, '%s', T{k});  fclose(fid);
    try, readRtzt(fullfile(tmp, 'bad.rtzt')); catch, bad = bad + 1; end
end
pass = check(pass, 'reader: cut file, extra value, text in place of a number and 13.5 blades are all refused', bad == numel(T));
fid = fopen(fullfile(tmp, 'spl.rtzt'), 'w');                     % the layout of the User's Guide, with a splitter
fprintf(fid, '7\n1\n0.0\n2\n0.0 2\n1 0 0 .1\n2 0 1 .1\n1.0 2 b\n2 0 0 .1\n3 0 1 .1\n0.5\n2 T\n0.0 2\n1 .1 0 .1\n2 .1 1 .1\n1.0 2 t\n2 .1 0 .1\n3 .1 1 .1\n');  fclose(fid);
R = readRtzt(fullfile(tmp, 'spl.rtzt'));
pass = check(pass, 'reader: optional flags and a splitter blade', numel(R.blade) == 2 && isempty(R.blade(1).flag) && R.blade(2).flag == 'T' && ...
    R.blade(2).pitch == 0.5 && strcmp(R.blade(2).use{2}, 't') && isequal(R.blade(2).r{2}, [2; 3]));
warning(ws);
if pass, s = 'ALL BLADEGEN EXPORT TESTS PASS'; else, s = 'FAILURES ABOVE'; end
fprintf('\n=== %s ===\n\nCOMPLETED testBladeGenExport\n', s);
end

% ======================================================================
function d = run_(c, mode, x)                                           %#ok<INUSD>
evalc('d = meanlineSolve(meanlineConfig(mode, c{:}, x{:}));');
end

function file = put(g, Z, d, name, varargin)
exportBladeGen(g, Z, 'Dir', d, 'Name', name, 'Verbose', false, varargin{:});  file = fullfile(d, [name '.rtzt']);
end

function [e, T] = worst(R, g, unit, sgn)
% largest distance between a point of the file and its own point of the
% straight-line-element surface; largest difference in thickness
e = 0;  T = 0;  B = R.blade(1);
if isfield(g, 'thick_hub') && ~isempty(g.thick_hub), th = g.thick_hub(:);  ts = g.thick_shr(:); else, th = g.thick(:);  ts = th; end
for k = 1:numel(B.span)
    f = B.span(k);  if numel(B.span) > 1, f = (k-1)/(numel(B.span)-1); end      % the span is printed with six decimals
    X = (1-f)*g.camber3D_hub + f*g.camber3D_shr;  r = B.r{k}*unit;  t = sgn*B.theta{k};
    e = max(e, max(sqrt((r.*cos(t) - X(:,1)).^2 + (r.*sin(t) - X(:,2)).^2 + (B.z{k}*unit - X(:,3)).^2)));
    T = max(T, max(abs(B.t{k}*unit - (1-f)*th - f*ts)));
end
end

function e = straightness(R)
% distance of the inner layers from the line through the first and last
B = R.blade(1);  P = @(k) [B.r{k}.*cos(B.theta{k}), B.r{k}.*sin(B.theta{k}), B.z{k}];  A = P(1);  U = P(numel(B.r)) - A;  e = 0;
for k = 2:numel(B.r)-1, c = cross(P(k) - A, U, 2);  e = max(e, max(sqrt(sum(c.^2, 2)./sum(U.^2, 2)))); end
end

function a = surfaceAngle(g, f)
% leading-edge angle of the surface itself: tangent vector split into its
% circumferential and meridional parts; four-point one-sided differences
D = @(X) (-11*X(1,:) + 18*X(2,:) - 9*X(3,:) + 2*X(4,:))/6;  h = D(g.camber3D_hub);  s = D(g.camber3D_shr);  a = 0*f;
for k = 1:numel(f)
    x = (1-f(k))*g.camber3D_hub(1,:) + f(k)*g.camber3D_shr(1,:);  v = (1-f(k))*h + f(k)*s;  p = hypot(x(1), x(2));
    a(k) = atan2((x(1)*v(2) - x(2)*v(1))/p, hypot((x(1)*v(1) + x(2)*v(2))/p, v(3)));
end
end

function q = leanFactor(g, f)
% 1/cos of the angle between the normal of the camber surface and the plane
% tangent to the surface of revolution that the layer lies on
H = g.camber3D_hub;  S = g.camber3D_shr;  N = size(H, 1);  q = zeros(N-4, numel(f));
for k = 1:numel(f)
    X = (1-f(k))*H + f(k)*S;  t = X(4:N-1,:) - X(2:N-3,:);  n = cross(t, S(3:N-2,:) - H(3:N-2,:), 2);
    r = hypot(X(:,1), X(:,2));  dr = r(4:N-1) - r(2:N-3);  dz = X(4:N-1,3) - X(2:N-3,3);  c = X(3:N-2,1)./r(3:N-2);  s = X(3:N-2,2)./r(3:N-2);
    m = [dz.*c, dz.*s, -dr];                                    % normal of the surface of revolution
    p = sum(n.*m, 2)./sqrt(sum(n.^2, 2).*sum(m.^2, 2));  q(:,k) = 1./sqrt(1 - p.^2);
end
end

function R = thin(R)
% every fifth point: the comparison takes its time per point
for k = 1:numel(R.blade.r)
    for n = {'r', 'theta', 'z', 't'}, R.blade.(n{1}){k} = R.blade.(n{1}){k}(1:5:end); end
end
end

function S = csvLayers(files)
i = find(~cellfun(@isempty, regexp(files, 'surfaces\.csv$')));  L = regexp(fileread(files{i(1)}), '\r?\n', 'split');  v = {};
for k = 2:numel(L), a = strsplit(L{k}, ',');  if numel(a) > 1, v{end+1} = a{1}; end, end %#ok<AGROW>
S = unique(v);
end

function M = curve(f)
L = regexp(fileread(f), '\r?\n', 'split');  M = zeros(0, 3);
for k = 1:numel(L), v = sscanf(L{k}, '%f').';  if numel(v) >= 3, M(end+1,:) = v(1:3); end, end %#ok<AGROW>
end

function ok = near(a, b, tol), ok = numel(a) == numel(b) && max(abs(a(:) - b(:))) <= tol; end

function pass = check(pass, nm, ok)
if ok, fprintf('  pass  %s\n', nm); else, fprintf('  FAIL  %s\n', nm);  pass = false; end
end

function removeDir(d)
if exist('OCTAVE_VERSION', 'builtin'), confirm_recursive_rmdir(false, 'local'); end
if exist(d, 'dir'), rmdir(d, 's'); end
end
