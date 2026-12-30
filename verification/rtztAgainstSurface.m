function D = rtztAgainstSurface(rtztFile, geo, varargin)
% RTZTAGAINSTSURFACE  Distance of every point of a BladeGen meanline file
% from the straight-line-element camber surface that was analysed.
%
%   D = rtztAgainstSurface('CAD_export/impeller.rtzt', design.geom)
%   D = rtztAgainstSurface('fromBladeGen.rtzt', design.geom, 'Units', 'mm', 'ThetaSign', -1, 'Theta0', 0)
%
% PURPOSE  It needs no common point numbering. So it also takes a file that
%   BladeGen has written after import, where the points are BladeGen's own:
%   import impeller.rtzt, export it again as meanline data, compare.
%
% METHOD
%   There: projectOnBlade.m, nearest point of X = (1-f) X_h + f X_s, Aungier
%     (2000) eq (7-42), p. 145, for every point of the file.
%   Back: every generated station of the same span against a cubic spline
%     through the points of the file. The first direction alone cannot see
%     that a part of the blade is missing; this one can.
%   Metal angle at both ends of a layer: three points, one-sided differences
%     in x, y, z with their real spacing, and THE SAME stations and spacing on
%     the analysed blade. (Until 30 December 2026 the file was differentiated
%     in r, theta, z and the blade in x, y, z: up to 0.012 deg apart on a
%     thinned file, from the formula alone.) NaN = not determined, no pass.
%   Thickness of the file minus that of the analysed blade at the same place.
%
% WHAT IT DOES NOT SAY  pass or fail, blade count, units: checkBladeGenReturn.m
%
% OPTIONS 'Units' 'm'|'mm' of the file ('m'); 'ThetaSign' used at export
%   (+1); 'Theta0' constant angle to subtract [rad] (0)
% OUTPUT  struct D: layer (span, points; maxDist, meanDist, zetaMax, rMax;
%   maxBack [m]; f0 median span on the blade, fRange; gapLE, gapTE distance
%   of the layer's ends from the blade's edges [m]; betaFile, betaSurface at
%   the leading edge, betaFileTE, betaSurfaceTE [rad]; maxThick [m],
%   thickRatio, secRatio medians of file thickness over design thickness and
%   over design thickness times sec(lean)), maxDist, maxBack [m], maxBeta,
%   maxBetaTE [rad], maxThick [m]
p = inputParser;  p.addParameter('Units', 'm');  p.addParameter('ThetaSign', 1);  p.addParameter('Theta0', 0);  p.parse(varargin{:});  o = p.Results;
sc = 1;  if strcmpi(o.Units, 'mm'), sc = 1e-3; end
if ischar(rtztFile) || isa(rtztFile, 'string'), R = readRtzt(char(rtztFile)); else, R = rtztFile; end
B = R.blade(1);  H = geo.camber3D_hub;  S = geo.camber3D_shr;  z = geo.zeta(:);  pH = spline(z.', H.');  pS = spline(z.', S.');
for k = 1:numel(B.span)
    r = B.r{k}*sc;  th = o.ThetaSign*B.theta{k} - o.Theta0;  X = [r.*cos(th), r.*sin(th), B.z{k}*sc];  n = size(X, 1);
    q = projectOnBlade(X, geo);  [m, i] = max(q.dist);  f0 = min(max(median(q.f), 0), 1);  t = B.t{k}*sc - q.t;
    L = struct('span', B.span(k), 'points', n, 'maxDist', m, 'meanDist', mean(q.dist), 'zetaMax', q.zeta(i), 'rMax', r(i), 'maxBack', NaN, ...
        'f0', f0, 'fRange', max(q.f) - min(q.f), 'gapLE', norm(X(1,:) - (1-f0)*H(1,:) - f0*S(1,:)), 'gapTE', norm(X(n,:) - (1-f0)*H(end,:) - f0*S(end,:)), ...
        'betaFile', NaN, 'betaSurface', NaN, 'betaFileTE', NaN, 'betaSurfaceTE', NaN, 'maxThick', max(abs(t)), ...
        'thickRatio', median(B.t{k}*sc./q.t), 'secRatio', median(B.t{k}*sc./(q.t.*q.sec)));
    c = [0; cumsum(sqrt(sum(diff(X).^2, 2)))];
    if n >= 4 && all(diff(c) > 0)
        u = unique([linspace(0, c(n), 40*n).'; c]);  Y = reshape(ppval(spline(c.', X.'), u.'), 3, []).';  G = (1-f0)*H + f0*S;  b = 0;
        for j = 1:size(G, 1), b = max(b, segDist(G(j,:), Y)); end
        L.maxBack = b;
    end
    if n >= 3 && all(diff(c) > 0)
        A = @(j) (1-f0)*reshape(ppval(pH, q.zeta(j).'), 3, []).' + f0*reshape(ppval(pS, q.zeta(j).'), 3, []).';
        if L.gapLE < 0.02*c(n), L.betaFile = metal(X(1:3,:));  L.betaSurface = metal(A(1:3)); end
        if L.gapTE < 0.02*c(n), L.betaFileTE = metal(X(n:-1:n-2,:), -1);  L.betaSurfaceTE = metal(A(n:-1:n-2), -1); end
    end
    D.layer(k) = L;
end
W = @(a) max([D.layer.(a)]);  G = @(a, b) max(abs([D.layer.(a)] - [D.layer.(b)]));
D.maxDist = W('maxDist');  D.maxBack = W('maxBack');  D.maxThick = W('maxThick');  D.maxBeta = G('betaFile', 'betaSurface');  D.maxBetaTE = G('betaFileTE', 'betaSurfaceTE');
if any(isnan([D.layer.betaFile])), D.maxBeta = NaN; end
if any(isnan([D.layer.betaFileTE])), D.maxBetaTE = NaN; end
if any(isnan([D.layer.maxBack])), D.maxBack = NaN; end
end

function b = metal(X, sg)
% metal angle at X(1,:) from three points with their own spacing
if nargin < 2, sg = 1; end
a = norm(X(2,:) - X(1,:));  c = a + norm(X(3,:) - X(2,:));
v = sg*(-(a+c)/(a*c)*X(1,:) + c/(a*(c-a))*X(2,:) - a/(c*(c-a))*X(3,:));  e = X(1,1:2)/hypot(X(1,1), X(1,2));
b = atan((e(1)*v(2) - e(2)*v(1))/hypot(e*v(1:2).', v(3)));
end

function d = segDist(x, Y)
P = Y(1:end-1,:);  V = Y(2:end,:) - P;  W = x - P;  t = min(max(sum(W.*V, 2)./sum(V.^2, 2), 0), 1);  d = sqrt(min(sum((W - t.*V).^2, 2)));
end
