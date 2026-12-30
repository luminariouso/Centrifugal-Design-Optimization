function q = projectOnBlade(X, geo, fLim)
% PROJECTONBLADE  Nearest point of the analysed camber surface.
%
%   q = projectOnBlade(X, design.geom)              % X (n x 3) in m
%   q = projectOnBlade(X, design.geom, [-0.15 1.15]) % the straight lines go on past the walls
%
% PURPOSE  Coordinates of any point relative to the analysed blade, without a
%   common point numbering. Used by rtztAgainstSurface and checkBladeGenReturn.
% METHOD  X(f, zeta) = (1-f) X_h(zeta) + f X_s(zeta), Aungier (2000) eq
%   (7-42), p. 145; X_h, X_s cubic splines through the generated points. The
%   nearest line of the grid, then a golden-section search over zeta between
%   its two neighbours (45 steps, interval below 1e-9), all points at once.
% OUTPUT  q.f (span fraction, not limited to 0..1), q.zeta, q.dist [m] (to the
%   line segment fLim, default 0 <= f <= 1), q.Y (n x 3) the nearest point, q.n signed
%   distance along the surface normal T = S x B of bladeSurface.m [m], q.t
%   thickness of the analysed blade there [m] (linear past the walls), q.sec secant of the lean angle
%   (exportBladeGen.m, note 3)
if nargin < 3, fLim = [0 1]; end
z = geo.zeta(:);  n = size(X, 1);  N = numel(z);  H = geo.camber3D_hub;  S = geo.camber3D_shr;
pH = spline(z.', H.');  pS = spline(z.', S.');  j = zeros(n, 1);
for i = 1:n, [~, j(i)] = min(lineDist(repmat(X(i,:), N, 1), H, S, fLim)); end
a = z(max(j-1, 1));  b = z(min(j+1, N));  g = (sqrt(5)-1)/2;  c = b - g*(b-a);  d = a + g*(b-a);  F = @(s) lineDist(X, ev(pH, s), ev(pS, s), fLim);
fc = F(c);  fd = F(d);
for it = 1:45
    L = fc < fd;  b(L) = d(L);  a(~L) = c(~L);  c0 = c;  d0 = d;  c = b - g*(b-a);  d = a + g*(b-a);
    d(L) = c0(L);  c(~L) = d0(~L);  v = F(c.*L + d.*~L);  t = fd;  fd(L) = fc(L);  fc(~L) = t(~L);  fc(L) = v(L);  fd(~L) = v(~L);
end
s = (a+b)/2;  e = F(s);
for m = [z(1), z(N)], v = F(m*ones(n,1));  k = v <= e;  e(k) = v(k);  s(k) = m; end          % the two ends
[q.dist, f1, q.f] = lineDist(X, ev(pH, s), ev(pS, s), fLim);  q.zeta = s;  A = ev(pH, s);  B = ev(pS, s);  q.Y = A + f1.*(B - A);
h = 1e-5;  lo = max(s-h, z(1));  hi = min(s+h, z(N));  T1 = (1-f1).*(ev(pH, hi) - ev(pH, lo)) + f1.*(ev(pS, hi) - ev(pS, lo));   % tangent S
T = cross(T1, B - A, 2);  T = T./sqrt(sum(T.^2, 2));  q.n = sum((X - q.Y).*T, 2);
if isfield(geo, 'thick_hub'), th = geo.thick_hub(:);  ts = geo.thick_shr(:); else, th = geo.thick(:);  ts = th; end
q.t = (1-f1).*interp1(z, th, s) + f1.*interp1(z, ts, s);
r = hypot(q.Y(:,1), q.Y(:,2));  er = [q.Y(:,1)./r, q.Y(:,2)./r, 0*r];  et = [-er(:,2), er(:,1), 0*r];
m = T1 - sum(T1.*et, 2).*et;  w = cross(et, m, 2);  w = w./sqrt(sum(w.^2, 2));  q.sec = 1./sqrt(1 - sum(T.*w, 2).^2);
end

function Y = ev(p, s), Y = reshape(ppval(p, s(:).'), 3, []).'; end

function [d, f, f0] = lineDist(X, H, S, L)
V = S - H;  W = X - H;  f0 = sum(W.*V, 2)./sum(V.^2, 2);  f = min(max(f0, L(1)), L(2));  d = sqrt(sum((W - f.*V).^2, 2));
end
