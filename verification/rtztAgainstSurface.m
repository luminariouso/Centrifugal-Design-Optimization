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
% METHOD  X(f, zeta) = (1-f) X_h(zeta) + f X_s(zeta), Aungier (2000) eq
%   (7-42). X_h and X_s are cubic splines through the generated camber
%   points. For each point of the file: the nearest generator line of the
%   grid, then the smallest distance to a line over zeta (fminbnd, 1e-10).
%   The distance to one line is that to a segment 0 <= f <= 1.
%   Leading-edge angle of a layer: tan(beta) = r dtheta/dm with three-point
%   one-sided differences, against the tangent of the surface at the same
%   span. Only for layers that start at the leading edge.
%
% OPTIONS 'Units' 'm'|'mm' of the file ('m'); 'ThetaSign' used at export
%   (+1); 'Theta0' constant angle to subtract [rad] (0)
% OUTPUT  struct D: layer (span, number of points, largest and mean distance
%   [m], zeta and radius of the largest, beta_file, beta_surface [rad]),
%   maxDist [m], maxBeta [rad]
p = inputParser;  p.addParameter('Units', 'm');  p.addParameter('ThetaSign', 1);  p.addParameter('Theta0', 0);  p.parse(varargin{:});  o = p.Results;
sc = 1;  if strcmpi(o.Units, 'mm'), sc = 1e-3; end
if ischar(rtztFile) || isa(rtztFile, 'string'), R = readRtzt(char(rtztFile)); else, R = rtztFile; end
B = R.blade(1);  zeta = geo.zeta(:);  H = geo.camber3D_hub;  S = geo.camber3D_shr;
pH = spline(zeta.', H.');  pS = spline(zeta.', S.');
h = zeta(2) - zeta(1);  d0 = @(y) (-3*y(1,:) + 4*y(2,:) - y(3,:))/2;
dH = d0(H)/h;  dS = d0(S)/h;
for q = 1:numel(B.span)
    r = B.r{q}*sc;  th = o.ThetaSign*B.theta{q} - o.Theta0;  X = [r.*cos(th), r.*sin(th), B.z{q}*sc];
    n = size(X, 1);  e = zeros(n, 1);  ze = zeros(n, 1);
    for i = 1:n
        [~, j] = min(toLines(X(i,:), H, S));
        a = zeta(max(j-1, 1));  b = zeta(min(j+1, numel(zeta)));
        [ze(i), e(i)] = fminbnd(@(s) toLines(X(i,:), ppval(pH, s).', ppval(pS, s).'), a, b, optimset('TolX', 1e-10));
        for s = [a b]                                     % the ends, which fminbnd does not try
            v = toLines(X(i,:), ppval(pH, s).', ppval(pS, s).');  if v < e(i), e(i) = v;  ze(i) = s; end
        end
    end
    [m, i] = max(e);  f = B.span(q);
    L = struct('span', f, 'points', n, 'maxDist', m, 'meanDist', mean(e), 'zetaMax', ze(i), 'rMax', r(i), 'betaFile', NaN, 'betaSurface', NaN);
    if n > 2 && ze(1) < 1e-6
        P = [r, th, B.z{q}*sc];  v = d0(P);  L.betaFile = atan(r(1)*v(2)/hypot(v(1), v(3)));
        x = (1-f)*H(1,:) + f*S(1,:);  g = (1-f)*dH + f*dS;  er = [x(1:2) 0]/hypot(x(1), x(2));  et = [-er(2) er(1) 0];
        L.betaSurface = atan((g*et.')/hypot(g*er.', g(3)));
    end
    D.layer(q) = L;
end
D.maxDist = max([D.layer.maxDist]);  D.maxBeta = max(abs([D.layer.betaFile] - [D.layer.betaSurface]));
end

function d = toLines(x, H, S)
% distance of the point x (1 x 3) from the segments H(j,:) S(j,:)
V = S - H;  W = [x(1) - H(:,1), x(2) - H(:,2), x(3) - H(:,3)];
f = min(max(sum(W.*V, 2)./sum(V.^2, 2), 0), 1);
d = sqrt(sum((W - [f f f].*V).^2, 2));
end
