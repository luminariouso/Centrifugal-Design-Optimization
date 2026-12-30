function pass = testBladeGenExport()
% TESTBLADEGENEXPORT  Round trip of the BladeGen file: export, read back,
% compare with the generated blade.
%
%   pass = testBladeGenExport()          % about 5 minutes in Octave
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
V = rtztAgainstSurface(readRtzt(put(g, Z, tmp, 'v')), g);  W = rtztAgainstSurface(old, g);
pass = check(pass, sprintf('nearest-element distance: %.1e m now, %.3f mm with the earlier blend', V.maxDist, 1e3*W.maxDist), V.maxDist < tol && V.maxBack < tol && W.maxDist > 5e-4);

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

% ---------------------------------------- the check of a returned blade --
q = put(g, Z, tmp, 'ret', 'Nlayers', 15);  R = readRtzt(q);
C = checkBladeGenReturn(q, g, Z, 'Layers', 15);
pass = check(pass, 'return check: the own 15-layer file passes as camber, stays unverified as a whole', strcmp(C.camber, 'pass') && strcmp(C.surfaces, 'unverified') && strcmp(C.status, 'unverified'));
B = {};                                                         % name, damaged file, item that must fail, options
X = R;  X.nBlades = Z - 1;                                                             B(end+1,:) = {'one blade missing', X, 'main blades', {}};
X = R;  X.nSplitters = 1;                                                              B(end+1,:) = {'splitter in the count', X, 'splitter blades', {}};
X = R;  X.blade.t = cellfun(@(t) 1.2*t, R.blade.t, 'UniformOutput', false);            B(end+1,:) = {'thickness 20 % too large', X, 'thickness', {}};
X = R;  X.blade.flag = 'T';                                                            B(end+1,:) = {'tangential thickness', X, 'thickness flag', {}};
X = layers(R, 1:14);                                                                   B(end+1,:) = {'shroud layer missing', X, 'hub and shroud layers', {}};
X = layers(R, [1:7 9:15]);                                                             B(end+1,:) = {'inner layer missing', X, 'number of layers', {}};
X = points(R, 1:90);                                                                   B(end+1,:) = {'chord cut short at the exit', X, 'trailing edge reached', {}};
X = points(R, 6:numel(g.zeta));                                                        B(end+1,:) = {'chord cut short at the inlet', X, 'leading edge reached', {}};
X = points(R, [1:40 60:numel(g.zeta)]);                                                B(end+1,:) = {'gap in the middle', X, 'camber, blade to file', {}};
X = R;  X.blade.theta = cellfun(@(t) -t, R.blade.theta, 'UniformOutput', false);       B(end+1,:) = {'mirrored blade', X, 'wrap direction', {}};
X = R;  X.blade.theta{8} = R.blade.theta{8} + 0.1*deg;                                 B(end+1,:) = {'one layer turned by 0.1 deg', X, 'clocking', {}};
B(end+1,:) = {'metres read as millimetres', R, 'length unit', {'Units', 'mm'}};
for k = 1:size(B, 1)
    C = checkBladeGenReturn(B{k,2}, g, Z, 'Layers', 15, B{k,4}{:});  a = C.item(strcmp({C.item.name}, B{k,3}));
    pass = check(pass, ['return check fails: ' B{k,1}], strcmp(a.status, 'fail') && strcmp(C.status, 'fail'));
end
X = R;  X.blade.theta = cellfun(@(t) t + 0.7, R.blade.theta, 'UniformOutput', false);  C = checkBladeGenReturn(X, g, Z, 'Layers', 15);
pass = check(pass, 'return check: a blade turned as a whole is the same blade', strcmp(C.camber, 'pass'));
[~, E] = exportBladeGen(g, Z, 'Dir', tmp, 'Name', 'ln', 'Nlayers', 15, 'ThicknessAs', 'layerNormal', 'Verbose', false); %#ok<ASGLU>
C = checkBladeGenReturn(fullfile(tmp, 'ln.rtzt'), g, Z, 'Layers', 15);  a = C.item(strcmp({C.item.name}, 'thickness'));
pass = check(pass, 'return check: thickness on the layer surface is recognised', strcmp(a.status, 'fail') && ~isempty(strfind(a.note, 'sec(lean)'))); %#ok<STREMP>

% ------------------------------------------- constant-radius trailing edge --
C = {'mode 1', D};  d3 = run_(quiet, 3, sourceOptions('thesis'));  C(2,:) = {'mode 3', d3};  C2 = C;
for q = 1:2
    w = C{q,2}.geom;  b2 = C{q,2}.outer.beta2;  t2 = w.thick(end);  r2 = w.hub_r(end);  te = bladeTrailingEdge(w, 'Nlayers', 15);  n = C{q,1};
    e = max(cellfun(@(P) abs(hypot(P(end,1), P(end,2)) - r2), [te.pres te.suct]));
    pass = check(pass, sprintf('%s: both flanks end at r2 = %.4f mm in every layer (%.1e m)', n, 1e3*r2, e), e < 1e-12);
    a = sort(te.rCorner(:,1)).';  x = sqrt(r2^2 + (t2/2)^2 + [-1 1]*r2*t2*sin(abs(b2)));
    pass = check(pass, sprintf('%s: uncut flanks end at %.4f and %.4f mm, closed form %.4f and %.4f', n, 1e3*a, 1e3*x), max(abs(a - x)) < 5e-6);
    pass = check(pass, sprintf('%s: ends agree with Aungier (7-48), (7-49) to second order in t (%.1f um)', n, 1e6*te.vsAungier), te.vsAungier < t2^2/r2/4);
    pass = check(pass, sprintf('%s: metal on r2 is t/cos(beta2), the blockage of Schiff (3.60) (%.4f mm)', n, 1e3*max(te.tTheta)), max(abs(te.tTheta - t2/cos(b2))) < 2e-6);
    pass = check(pass, sprintf('%s: mean angle of the two flanks at r2 is beta2 (%.3f and %.3f deg)', n, te.betaFlank(1,1)/deg, te.betaFlank(2,1)/deg), max(abs(mean(te.betaFlank) - b2)) < 0.02*deg);
    s = bladeSurface(w, 'Nlayers', 15);  e = 0;
    for k = 1:15, i = min(size(te.pres{k}, 1) - 1, numel(w.zeta) - 1);  j = min(size(te.suct{k}, 1) - 1, numel(w.zeta) - 1);
        e = max([e, max(max(abs(te.pres{k}(1:i,:) - s.pres_xyz(1:i,:,k)))), max(max(abs(te.suct{k}(1:j,:) - s.suct_xyz(1:j,:,k))))]); end
    pass = check(pass, [n ': upstream of the cut the flanks are those of the design, digit for digit'], e == 0);
end
a = exportBladeGen(g, Z, 'Dir', tmp, 'Name', 'n0', 'Nlayers', 15, 'Verbose', false);  b = exportBladeGen(g, Z, 'Dir', tmp, 'Name', 'n1', 'Nlayers', 15, 'TrailingEdge', 'constantRadius', 'Verbose', false);
same = numel(b) == numel(a) + 3;
for k = 1:numel(a), same = same && strcmp(fileread(a{k}), fileread(strrep(a{k}, 'n0', 'n1'))); end
pass = check(pass, 'constantRadius writes three extra files and leaves the others the same, byte for byte', same);
pf = fullfile(tmp, 'n1_te_r2_profile.curve');  C = checkBladeGenReturn(fullfile(tmp, 'n1.rtzt'), g, Z, 'Layers', 15, 'Profile', pf, 'Edge', 'constantRadius');  a = C.item([C.item.part] == 's');
open = {'corners, same axial station', 'edge between the corners', 'end sections on the walls', 'leading edge shape'};
pass = check(pass, sprintf('profiles of the cut blade: nothing fails; open are the axial gap of the corners (%.5f mm), the edge between them, the end sections and the nose', 1e3*max(C.P.pairZ)), ...
    isequal({a(~strcmp({a.status}, 'pass')).name}, open) && ~any(strcmp({a.status}, 'fail')) && strcmp(C.surfaces, 'unverified') && max(C.P.pairZ) > 4e-6);
C = checkBladeGenReturn('', g, Z, 'Profile', pf, 'Edge', 'normal');  a = C.item(strcmp({C.item.name}, 'corner radius'));
pass = check(pass, 'the same profiles fail when the uncut edge is expected', strcmp(a.status, 'fail'));
P = readProfileCurve(pf);  for k = 1:numel(P), P(k).xyz(:,1:2) = P(k).xyz(:,1:2)*1.002; end
C = checkBladeGenReturn('', g, Z, 'Profile', P, 'Edge', 'constantRadius');
pass = check(pass, 'profiles 0.2 % too large in radius fail', strcmp(C.surfaces, 'fail'));
R = readRtzt(fullfile(tmp, 'n1_te_r2_extended.rtzt'));  C = checkBladeGenReturn(R, g, Z, 'Layers', 15);
pass = check(pass, 'the extended camber is longer than the blade and is reported so', strcmp(C.camber, 'fail') && min(cellfun(@(r) r(end), R.blade.r)) > g.hub_r(end) && R.nBlades == Z);

% ------------------------ sections of revolution: one station for both ends --
s = bladeSurface(g, 'Nlayers', 7);  e = 0;
for k = 1:7, [a, b] = bladeFlankAt(g, s.f(k));  e = max([e, max(max(abs(a - s.pres_xyz(:,:,k)))), max(max(abs(b - s.suct_xyz(:,:,k))))]); end
pass = check(pass, 'bladeFlankAt at constant span fraction is bladeSurface, digit for digit', e == 0);
w = g;  w.flanks = 'ruled';  ok = false;  try, bladeFlankAt(w, 0.5); catch, ok = true; end
pass = check(pass, 'bladeFlankAt refuses a geometry with another flank form', ok);
for q = 1:2
    w = C2{q,2}.geom;  n = C2{q,1};  a = bladeTrailingEdge(w, 'Nlayers', 15);  te = bladeTrailingEdge(w, 'Nlayers', 15, 'Sections', 'revolution');  r2 = w.hub_r(end);  zk = (1-te.f)*w.hub_z(end) + te.f*w.shr_z(end);
    e = max(cellfun(@(P) abs(hypot(P(end,1), P(end,2)) - r2), [te.pres te.suct]));
    pass = check(pass, sprintf('%s, sections of revolution: both ends on r2 (%.0e m) and at the exit of the contour line, axial gap 0 instead of %.2f um', n, e, 1e6*max(abs(diff(a.zEnd)))), ...
        e < 1e-12 && isequal(te.zEnd(1,:), te.zEnd(2,:)) && max(abs(te.zEnd(1,:) - zk)) < 1e-15 && te.zMiss < 2e-7);
    pass = check(pass, sprintf('%s: same metal on r2 as before (%.1e m), same angles', n, max(abs(te.tTheta - a.tTheta))), max(abs(te.tTheta - a.tTheta)) < 5e-9 && max(max(abs(te.betaFlank - a.betaFlank))) < 0.01*deg);
    e = 0;  h = 0;
    for k = 1:15, for P = [te.pres(k), te.suct(k)], y = projectOnBlade(P{1}, te.geo, [-0.15 1.15]);  i = y.zeta > 0.02 & y.zeta < 0.98;  e = max(e, max(abs(abs(y.n(i)) - y.t(i)/2)));
        if k == 1 || k == 15, c = {[w.hub_r(:) w.hub_z(:)], [w.shr_r(:) w.shr_z(:)]};  c = c{1 + (k == 15)};  h = max(h, offContour(P{1}(6:95,:), c)); end, end, end
    pass = check(pass, sprintf('%s: every point lies on the flanks of the design (%.1e m), thickness unchanged', n, e), e < 2e-7);
    pass = check(pass, sprintf('%s: hub and shroud section run on the contours (%.1e m)', n, h), h < 5e-7);
    c = cellfun(@(P) size(P, 1), [te.pres; te.suct]);
    pass = check(pass, sprintf('%s: all profiles have the same number of points, %d + %d', n, c(1,1), c(2,1)), all(c(1,:) == c(1,1)) && all(c(2,:) == c(2,1)));
end
a = exportBladeGen(g, Z, 'Dir', tmp, 'Name', 'n1', 'Nlayers', 15, 'TrailingEdge', 'constantRadius', 'Sections', 'revolution', 'Verbose', false);  t = fileread(pf);
b = exportBladeGen(g, Z, 'Dir', fullfile(tmp, 'again'), 'Name', 'n1', 'Nlayers', 15, 'TrailingEdge', 'constantRadius', 'Verbose', false);
rf = a{~cellfun(@isempty, regexp(a, '_te_r2_rev_profile'))};
pass = check(pass, 'the revolution files have their own names; the reference files stay as they are', numel(a) == numel(b) && strcmp(t, fileread(pf)) && strcmp(t, fileread(b{~cellfun(@isempty, regexp(b, '_te_r2_profile'))})));
C = checkBladeGenReturn(fullfile(tmp, 'n1.rtzt'), g, Z, 'Layers', 15, 'Profile', rf, 'Edge', 'constantRadius');  a = C.item([C.item.part] == 's');
pass = check(pass, 'return check: the revolution profiles leave open only what the file does not hold, the edge between the corners and the nose', isequal({a(~strcmp({a.status}, 'pass')).name}, {'edge between the corners', 'leading edge shape'}) && strcmp(C.camber, 'pass'));

% ------------------------------------------ damaged profiles, one fault each --
P0 = readProfileCurve(pf);  te1 = @(k) find(strcmp(P0(k).mark, 'te1'));  te2 = @(k) find(strcmp(P0(k).mark, 'te2'));  n = numel(P0);  B = {};   % name, profiles, items that fail, items that stay open, item that must pass
P = P0;  P(8).xyz(te1(8),3) = P(8).xyz(te1(8),3) + 1e-4;                                B(end+1,:) = {'one corner moved 0.1 mm along the axis', P, {'corners, same axial station'}, {}, 'edge markers te1, te2'};
P = P0;  for k = 1:n, P(k).xyz(te1(k),:) = roll(P0(k).xyz(te1(k),:), P0(k).xyz(te2(k),:), 1e-4);  P(k).xyz(te2(k),:) = roll(P0(k).xyz(te2(k),:), P0(k).xyz(te1(k),:), 1e-4); end
                                                                                        B(end+1,:) = {'both corners 0.1 mm of arc closer: radius right, metal and blockage wrong', P, {'metal on r2 per blade', 'blockage on r2'}, {}, 'corner radius'};
P = P0;  P(8).xyz(te1(8),1:2) = 1.002*P(8).xyz(te1(8),1:2);                              B(end+1,:) = {'one corner 0.2 % too far out', P, {'corner radius', 'corners, same radius'}, {}, 'metal on r2 per blade'};
P = P0;  for k = 1:n, i = te1(k);  P(k).mark([i-4 i]) = {'te1', ''}; end,                 B(end+1,:) = {'label te1 four rows upstream: the label is wrong, the shape is not', P, {'edge markers te1, te2'}, {}, 'corner radius'};
P = P0;  for k = 1:n, P(k).mark(strncmp(P(k).mark, 'te', 2)) = {''}; end,                 B(end+1,:) = {'no labels: open, not wrong; corners found from the shape', P, {}, {'edge markers te1, te2'}, 'metal on r2 per blade'};
P = P0;  P(3).mark{te1(3)-1} = 'te1';                                                    B(end+1,:) = {'label te1 twice', P, {'edge markers te1, te2'}, {}, 'corner radius'};
P = P0([1 8 15]);                                                                       B(end+1,:) = {'three of fifteen sections', P, {}, {'number of profiles', 'span coverage'}, 'corner radius'};
P = P0(1:14);                                                                           B(end+1,:) = {'shroud section missing', P, {'hub and shroud profiles', 'edge reaches hub and shroud'}, {'number of profiles'}, 'corner radius'};
P = P0;  for k = 1:n, P(k).xyz(:,3) = P(k).xyz(:,3) + 2e-5; end,                          B(end+1,:) = {'whole blade 0.02 mm along the axis', P, {'edge reaches hub and shroud'}, {}, 'metal on r2 per blade'};
P = P0;  for k = 1:n, P(k).xyz(30:50,:) = [];  P(k).mark(30:50) = []; end,                B(end+1,:) = {'a stretch of one flank without points', P, {'points along the flanks'}, {}, 'corner radius'};
P = P0([1 3 2 4:n]);                                                                    B(end+1,:) = {'two sections in the wrong order', P, {'span coverage'}, {}, 'corner radius'};
w = (1:9).'/10;  P = P0;  Q = P0;
for k = 1:n, i = te1(k);  a = P0(k).xyz(i,:);  b = P0(k).xyz(i+1,:);  L = (1-w)*a + w*b;  A = L;  h = hypot(L(:,1), L(:,2));  A(:,1:2) = L(:,1:2).*(g.hub_r(end)./h);
    P(k).xyz = [P0(k).xyz(1:i,:); L; P0(k).xyz(i+1:end,:)];  Q(k).xyz = [P0(k).xyz(1:i,:); A; P0(k).xyz(i+1:end,:)];  P(k).mark = [P0(k).mark(1:i); repmat({''}, 9, 1); P0(k).mark(i+1:end)];  Q(k).mark = P(k).mark; end
B(end+1,:) = {'end face along the chord, 0.017 mm inside r2 at its middle', P, {'edge between the corners'}, {}, 'edge markers te1, te2'};
B(end+1,:) = {'end face on the cylinder', Q, {}, {}, 'edge between the corners'};
for q = 1:size(B, 1)
    C = checkBladeGenReturn('', g, Z, 'Layers', 15, 'Profile', B{q,2}, 'Edge', 'constantRadius');  st = @(v) {C.item(ismember({C.item.name}, v)).status};
    pass = check(pass, ['profile check: ' B{q,1}], all(strcmp(st(B{q,3}), 'fail')) && all(strcmp(st(B{q,4}), 'unverified')) && all(strcmp(st(B(q,5)), 'pass')) && strcmp(C.surfaces, 'fail') == ~isempty(B{q,3}));
    if q == 7, a = C.P; end
end
pass = check(pass, sprintf('common grid: three sections are compared with the blade, not with themselves (%.2f and %.2f mm2; the sampling explains %+.4f of %+.4f %%)', 1e6*a.A, 1e6*a.Aref, 100*(a.Asam/a.Aref-1), 100*(a.A/a.Aref-1)), ...
    abs(a.A/a.Aref - 1) > 5e-5 && abs(a.A/a.Asam - 1) < 1e-5);
f = [0 0.03 0.1 0.18 0.33 0.5 0.62 0.8 0.93 1];  P = P0(1:numel(f));  h = g;  h.thick_hub = 0.98*g.thick(:);  h.thick_shr = h.thick_hub;  Q = P;
for k = 1:numel(f), [a, b] = bladeFlankAt(g, f(k));  P(k).xyz = [a; flipud(b)];  P(k).mark = repmat({''}, size(P(k).xyz, 1), 1);  [a, b] = bladeFlankAt(h, f(k));  Q(k).xyz = [a; flipud(b)];  Q(k).mark = P(k).mark; end
C = checkBladeGenReturn('', g, Z, 'Profile', P);  a = C.P;  C = checkBladeGenReturn('', g, Z, 'Profile', Q);  b = C.P;  [u, v] = bladeSurfacePair(h, 41);  t = throatGeometry(u, v, Z, 'Zeta', g.zeta(:));
pass = check(pass, sprintf('common grid: ten uneven sections of the same blade give %+.4f %%', 100*(a.A/a.Aref - 1)), abs(a.A/a.Aref - 1) < 1e-4);
pass = check(pass, sprintf('common grid: a blade 2 %% thinner gives %+.3f %%, as calculated directly (%+.3f %%)', 100*(b.A/b.Aref - 1), 100*(t.A/b.Aref - 1)), abs(b.A/t.A - 1) < 1e-4 && b.A/b.Aref - 1 > 2e-3);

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
for NL = [5 15]
    c = {'model', 'jetcat', 'opts.export.writeCSV', true, 'opts.export.writeSurfaces', true, 'opts.export.writeBladeGen', true, ...
         'opts.export.Nlayers', NL, 'opts.export.dir', fullfile(tmp, sprintf('s%d', NL))};
    d = run_(c, 1, sourceOptions('thesis'));  fn = d.files(~cellfun(@isempty, regexp(d.files, '[^x]\.rtzt$')));
    fn = fn(cellfun(@isempty, regexp(fn, 'diffuser|deswirl|vane')));  R = readRtzt(fn{1});
    S = csvLayers(d.files);
    pass = check(pass, sprintf('meanlineSolve with %d layers: the BladeGen file and the surfaces CSV both have %d, same mean surface', NL, NL), ...
        numel(R.blade.span) == NL && size(S, 2) == NL && worst(R, d.geom, 1, 1) < tol);
end
c{end} = fullfile(tmp, 'te');  d = run_([c, {'opts.export.trailingEdge', 'constantRadius'}], 1, sourceOptions('thesis'));
pass = check(pass, 'meanlineSolve with opts.export.trailingEdge = constantRadius writes the extra files, results unchanged', ...
    sum(~cellfun(@isempty, regexp(d.files, '_te_r2_'))) == 3 && isequaln(d.stage, D.stage) && isequaln(d.throat, D.throat));
c{end} = fullfile(tmp, 'rev');  d = run_([c, {'opts.export.trailingEdge', 'constantRadius', 'opts.export.sections', 'revolution'}], 1, sourceOptions('thesis'));
pass = check(pass, 'meanlineSolve with opts.export.sections = revolution writes the revolution files, results unchanged', ...
    sum(~cellfun(@isempty, regexp(d.files, '_te_r2_rev_'))) == 2 && isequaln(d.stage, D.stage) && isequaln(d.throat, D.throat));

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

function R = layers(R, k)
R.blade.span = R.blade.span(k);  R.blade.use = R.blade.use(k);
for n = {'r', 'theta', 'z', 't'}, R.blade.(n{1}) = R.blade.(n{1})(k); end
end

function R = points(R, i)
for n = {'r', 'theta', 'z', 't'}, R.blade.(n{1}) = cellfun(@(v) v(i), R.blade.(n{1}), 'UniformOutput', false); end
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

function A = roll(A, B, w)
% moves A by the arc w [m] towards B about the axis
r = hypot(A(1), A(2));  a = atan2(A(2), A(1));  d = atan2(B(2), B(1)) - a;  a = a + sign(sin(d))*w/r;  A(1:2) = r*[cos(a) sin(a)];
end

function [P, S] = bladeSurfacePair(g, n)
b = bladeSurface(g, 'Nlayers', n);  P = b.pres_xyz;  S = b.suct_xyz;
end

function h = offContour(P, c)
% largest distance of points from a contour (r, z), spline over its length; normal part at the nearest of 20001 places
l = [0; cumsum(hypot(diff(c(:,1)), diff(c(:,2))))];  u = linspace(0, l(end), 20001);  y = spline(l.', c.', u);  h = 0;
for i = 1:size(P, 1)
    v = [hypot(P(i,1), P(i,2)) - y(1,:); P(i,3) - y(2,:)];  [~, j] = min(sum(v.^2));  j = min(max(j, 2), numel(u) - 1);  t = y(:,j+1) - y(:,j-1);  h = max(h, abs(v(1,j)*t(2) - v(2,j)*t(1))/hypot(t(1), t(2)));
end
end
