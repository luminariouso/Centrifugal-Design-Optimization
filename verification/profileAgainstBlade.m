function Q = profileAgainstBlade(P, geo, ZI, varargin)
% PROFILEAGAINSTBLADE  Measure blade profiles against the analysed blade.
%
%   Q = profileAgainstBlade(readProfileCurve('returned.curve'), design.geom, 14, 'Edge', 'constantRadius')
%
% PURPOSE  Numbers only; checkBladeGenReturn.m turns them into pass, fail or
%   unverified. Written after the independent review of 30 December 2026: a
%   maximum radius per flank does not show WHERE the corner is, and two blades
%   compared on the same few sections hide the sections that are missing.
% INPUT  P    from readProfileCurve.m, in metres, turning the way geo does
%        geo  analysed geometry;  ZI its blade count. A profile file does not
%             state a blade count: blockage and throat take ZI from the design.
% OPTIONS 'Edge'   'normal' or 'constantRadius': which edge is intended ('normal')
%         'Spans'  sections of the common grid (41)
%
% METHOD
%   Clocking   both flanks equally far from the camber, middle profile; removed.
%   Corners    'marked': the points labelled te1, te2 for TurboGrid. 'Found':
%              the sharpest turn of the closed line on each flank behind 90 % of
%              the length, at least 25 deg. A label is WRONG if it is double, if
%              both lie on one flank, if the flank runs on behind it towards the
%              other label, or if it sits on the end face; MISSING if there is
%              none. The geometry is measured at the labels if they are right,
%              else at the corners found, so a wrong label and a wrong shape
%              are told apart. A corner in the wrong place is no wrong label.
%   Between    the points between the corners, if the file has any: distance
%              from the cylinder r = r2.
%   Span       of a profile: axial position of its corners between hub and shroud.
%   Metal      r2 times the angle between the corners (cut edge); for the uncut
%              edge the arc on r2 between end face and long flank.
%              Blockage 100 Z w/(2 pi r2), Schiff (2013) eq (3.60).
%   Common grid  every point has its own span fraction f. At each station of
%              the design the returned points are interpolated over f in x, y, z
%              (cubic spline) to evenly spaced sections. The analysed blade is
%              evaluated there exactly (Aref), and once more from the SAME
%              positions as the file with the same interpolation (Asam):
%              Asam/Aref shows the sampling, A/Asam the blade.
% OUTPUT Q  see the assignments below; lengths [m], angles [rad], 2 rows = pres, suct
p = inputParser;  p.addParameter('Edge', 'normal');  p.addParameter('Spans', 41);  p.parse(varargin{:});  cut = strcmp(p.Results.Edge, 'constantRadius');  nC = p.Results.Spans;
ref = bladeTrailingEdge(geo, 'Nlayers', 21);  gx = ref.geo;  r2 = ref.r2;  n = numel(P);  lim = [-0.15 1.15];  zG = geo.zeta(:);  N = numel(zG);
zh = geo.hub_z(end);  zs = geo.shr_z(end);  C = {fine([geo.hub_r(:), geo.hub_z(:)]), fine([geo.shr_r(:), geo.shr_z(:)])};

% ---- clocking --------------------------------------------------------------
cl = zeros(1, n);
for k = 1:n                                       % first guess: marked leading-edge points, else the foremost point
    X = P(k).xyz;  i = find(strncmp(P(k).mark, 'le', 2));  if isempty(i), [~, i] = min(X(:,3)); end
    cl(k) = atan2(mean(X(i,2)), mean(X(i,1)));
end
a0 = median(cl);  M = P(max(1, round(n/2))).xyz;
for it = 1:4, e0 = offCentre(turn(M, a0), gx);  e1 = offCentre(turn(M, a0 + 1e-5), gx);  a0 = a0 - 1e-5*e0/(e1 - e0); end
if abs(a0) < 1e-4*pi/180, a0 = 0; end
Q.clocking = a0;

% ---- every profile ----------------------------------------------------------
Q.f = zeros(1, n);  Q.r = zeros(2, n);  Q.z = Q.r;  Q.arc = Q.f;  Q.markState = cell(1, n);  Q.markOff = Q.f;  Q.corners = Q.f;  Q.flank = 0;  Q.step = 0;  Q.zetaMin = 0;  Q.metal = Q.f;  Q.nBetween = Q.f;  Q.offEdge = Q.f;
V = zeros(N, 4, n, 2);  Q.wall = [NaN NaN];
for k = 1:n
    X = turn(P(k).xyz, a0);  q = projectOnBlade(X, gx, lim);  in = q.zeta > 0.05 & q.zeta < 0.95;
    Q.flank = max(Q.flank, max(abs(abs(q.n(in)) - q.t(in)/2)));  Q.zetaMin = max(Q.zetaMin, min(q.zeta));
    if k == 1 || k == n, Q.wall(1 + (k == n && n > 1)) = max(wallDist(X(in,:), C{1 + (k == n && n > 1)})); end
    % corners
    c = found(X, q);  m = {find(strcmp(P(k).mark, 'te1')), find(strcmp(P(k).mark, 'te2'))};  st = 'ok';
    if isempty(m{1}) || isempty(m{2}), st = 'missing'; elseif numel(m{1}) > 1 || numel(m{2}) > 1, st = 'double';
    else
        m = [m{1}, m{2}];  if q.n(m(1))*q.n(m(2)) >= 0, st = 'one flank'; else, if q.n(m(1)) < 0, m = m([2 1]); end, end
        if strcmp(st, 'ok') && ~isempty(c)
            if ~atEnd(m, q), st = 'not at the corner';  Q.markOff(k) = max(sqrt(sum((X(m,:) - X(c,:)).^2, 2))); end
        end
        if strcmp(st, 'ok'), Q.corners(k) = 1;  c = m; end                   % 1 measured at the marks, 2 at corners found, 0 none
    end
    Q.markState{k} = st;  if Q.corners(k) == 0 && ~isempty(c), Q.corners(k) = 2; end
    if isempty(c)                                                          % rounded edge: last point of each flank
        for s = 1:2, i = find((3 - 2*s)*q.n > 0.25*q.t);  [~, j] = max(q.zeta(i));  c(s) = i(j); end
    end
    [~, w] = atEnd(c, q);  Q.nBetween(k) = numel(w);  if ~isempty(w), Q.offEdge(k) = max(abs(hypot(X(w,1), X(w,2)) - r2)); end
    E = X(c(:),:);  Q.r(:,k) = hypot(E(:,1), E(:,2));  Q.z(:,k) = E(:,3);  Q.arc(k) = r2*abs(atan2(E(1,1)*E(2,2) - E(1,2)*E(2,1), E(1,1:2)*E(2,1:2).'));
    Q.f(k) = (mean(E(:,3)) - zh)/(zs - zh);  if abs(zs - zh) < 1e-4, Q.f(k) = median(q.f); end
    if cut, Q.metal(k) = Q.arc(k); else, Q.metal(k) = metalOnR2(X, E, q, r2); end
    % both flanks on the stations of the design
    for s = 1:2
        i = find((3 - 2*s)*q.n > 0.25*q.t);  if numel(i) < 4, error('profileAgainstBlade: profile %d has no two flanks around the analysed blade.', k); end
        [zz, j] = unique(q.zeta(i));  i = i(j);  Q.step = max([Q.step; diff(zz(zz < 1)); zz(1)]);  if zz(1) > 0, zz(1) = min(zz(1), 0); end
        V(:,:,k,s) = interp1(zz, [X(i,:), q.f(i)], min(max(zG, zz(1)), zz(end)), 'pchip');
    end
end
Q.pairZ = abs(Q.z(1,:) - Q.z(2,:));  Q.pairR = abs(Q.r(1,:) - Q.r(2,:));  Q.n = n;
g = sort(Q.f);  Q.gap = max([g(1), diff(g), 1 - g(end)]);  Q.order = all(diff(Q.f) > 0);
Q.reach = [Q.z(:,1) - zh, Q.z(:,n) - zs];  Q.width = abs(Q.z(:,n) - Q.z(:,1)).';  Q.widthRef = abs(zs - zh);
at = @(y) interp1(ref.f, y.', min(max(Q.f, 0), 1), 'pchip').';
if cut, Q.rRef = r2*ones(2, n);  Q.metalRef = at(ref.tTheta).';  y = ref.tTheta; else, Q.rRef = reshape(at(ref.rCorner), 2, n);  Q.metalRef = at(ref.onR2).';  y = ref.onR2; end
Q.metalRef = Q.metalRef(:).';  Q.r2 = r2;  Q.ZI = ZI;  if isfield(geo, 'thick_hub'), t2 = [geo.thick_hub(end), geo.thick_shr(end)]; else, t2 = geo.thick(end)*[1 1]; end
Q.metalDesign = mean(t2)/cos(mean([geo.beta_h(end), geo.beta_s(end)]));  Q.blockage = 100*ZI*mean(Q.metal)/(2*pi*r2);  Q.blockageRef = 100*ZI*mean(y)/(2*pi*r2);  Q.blockageDesign = 100*ZI*Q.metalDesign/(2*pi*r2);

% ---- throat on the common grid ------------------------------------------------
Q.A = NaN;  Q.Aref = NaN;  Q.Asam = NaN;  Q.spans = nC;
if n > 1 && Q.order
    fC = linspace(0, 1, nC);  B = {zeros(N, 3, nC), zeros(N, 3, nC)};  D = B;  G = B;  U = zeros(N, 3, n, 2);
    for c = 1:nC, [B{1}(:,:,c), B{2}(:,:,c)] = bladeFlankAt(geo, fC(c)); end
    for k = 1:n, U(:,:,k,1) = bladeFlankAt(geo, V(:,4,k,1));  [~, U(:,:,k,2)] = bladeFlankAt(geo, V(:,4,k,2)); end
    for s = 1:2, for i = 1:N
        [f, j] = unique(reshape(V(i,4,:,s), 1, n));  if numel(j) < n, return; end
        D{s}(i,:,:) = reshape(spline(f, reshape(V(i,1:3,j,s), 3, n), fC), 1, 3, nC);  G{s}(i,:,:) = reshape(spline(f, reshape(U(i,:,j,s), 3, n), fC), 1, 3, nC);
    end, end
    a = throatGeometry(D{1}, D{2}, ZI, 'Zeta', zG);  b = throatGeometry(B{1}, B{2}, ZI, 'Zeta', zG);  d = throatGeometry(G{1}, G{2}, ZI, 'Zeta', zG);
    Q.A = a.A;  Q.Aref = b.A;  Q.Asam = d.A;  Q.gapWidth = a.width;  Q.gapWidthRef = b.width;
end
end

function [ok, k] = atEnd(m, q)
% true if the way from one label to the other round the trailing edge starts and ends at the end of a flank; k: the points between them
n = numel(q.n);  p = mod((m(1):m(1) + mod(m(2) - m(1), n)) - 1, n) + 1;  d = 1;                % forwards, both labels included
if min(q.zeta(p)) < 0.5, p = mod((m(1):-1:m(1) - mod(m(1) - m(2), n)) - 1, n) + 1;  d = -1; end
k = p(2:end-1);  on = abs(abs(q.n(k)) - q.t(k)/2) < 5e-6;                                      % flank points behind a label
u = mod([p(1) - d, p(end) + d] - 1, n) + 1;  ok = ~any(on) && all(abs(q.n(u)) > 0.4*q.t(u));    % the points before it lie on the flanks
end

function c = found(X, q)
% sharpest turn of the closed line on each flank, behind 90 % of the length; [] if the edge is rounded
n = size(X, 1);  a = X - X([n, 1:n-1],:);  b = X([2:n, 1],:) - X;  w = acos(min(max(sum(a.*b, 2)./sqrt(sum(a.^2, 2).*sum(b.^2, 2)), -1), 1));  w(~isfinite(w)) = 0;  c = zeros(1, 2);
for s = 1:2
    i = find((3 - 2*s)*q.n > 0 & q.zeta > 0.9);  if isempty(i), c = [];  return; end
    [v, j] = max(w(i));  if v < 25*pi/180, c = [];  return; end
    c(s) = i(j);
end
end

function D = fine(C)
% the contour with 2001 points, cubic spline over its length
l = [0; cumsum(sqrt(sum(diff(C).^2, 2)))];  D = spline(l.', C.', linspace(0, l(end), 2001)).';
end

function d = wallDist(X, C)
% distance of points from a meridional contour (r, z), measured in the meridional plane
r = hypot(X(:,1), X(:,2));  z = X(:,3);  d = Inf(numel(r), 1);
for i = 1:size(C, 1)-1
    u = C(i+1,:) - C(i,:);  t = min(max(((r - C(i,1))*u(1) + (z - C(i,2))*u(2))/sum(u.^2), 0), 1);  d = min(d, hypot(r - C(i,1) - t*u(1), z - C(i,2) - t*u(2)));
end
end

function w = metalOnR2(X, E, q, r2)
% uncut edge: from the end face (straight between the corners) to the long flank, along r = r2
r = hypot(E(:,1), E(:,2));  if (r(1) - r2)*(r(2) - r2) >= 0, w = NaN;  return; end
u = E(2,1:2) - E(1,1:2);  h = roots([u*u.', 2*E(1,1:2)*u.', E(1,1:2)*E(1,1:2).' - r2^2]);  h = h(h > 0 & h < 1);  a = E(1,1:2) + h(1)*u;
[~, s] = max(r);  i = find((3 - 2*s)*q.n > 0.25*q.t & q.zeta > 0.8);  [ri, j] = unique(hypot(X(i,1), X(i,2)));  i = i(j);  t = unwrap(atan2(X(i,2), X(i,1)));  t = interp1(ri, t, r2, 'pchip');
w = r2*abs(atan2(sin(t - atan2(a(2), a(1))), cos(t - atan2(a(2), a(1)))));
end

function X = turn(X, a), X = [X(:,1)*cos(a) + X(:,2)*sin(a), -X(:,1)*sin(a) + X(:,2)*cos(a), X(:,3)]; end

function e = offCentre(X, g)
q = projectOnBlade(X, g);  i = q.zeta > 0.1 & q.zeta < 0.9;  e = mean(q.n(i & q.n > 0)) + mean(q.n(i & q.n < 0));
end
