function te = bladeTrailingEdge(geo, varargin)
% BLADETRAILINGEDGE  Blade flanks that end on the cylinder r = r2.
%
%   te = bladeTrailingEdge(geo)                       % 21 span layers
%   te = bladeTrailingEdge(geo, 'Nlayers', 15)
%   te = bladeTrailingEdge(geo, 'Sections', 'revolution')   % common station
%
% STATUS  A proposal, for review. Nothing in the solver calls it. The export
%   writes it only with opts.export.trailingEdge = 'constantRadius'; the
%   default 'normal' leaves every file as it was.
%
% WHY  bladeSurface.m puts +-t/2 normal to the camber at every station, the
%   last one included. The camber ends at r2, the two flanks do not: with
%   backsweep one stops short of r2 and the other runs past it, at
%       r = sqrt(r2^2 + (t/2)^2 -+ r2 t sin|beta2|).
%   PUBLISHED  Aungier (2000), sec 7.5, p. 146: usual practice is a constant-
%   radius trailing edge on any meridional surface. With e_theta (7-47),
%       t_theta = t / (T . e_theta)                                  (7-48)
%       theta on the flanks = theta +- t_theta/(2 r)                 (7-49)
%   For a radial exit t_theta = t/cos(beta2): the metal that Schiff (3.60)
%   takes off the exit area. So only this edge agrees with the exit width of
%   the design. (Equations read from a scanned text layer.)
%
% METHOD (derivation of this project)
%   1 The hub and shroud camber lines are continued beyond r2: along the
%     meridional direction they have at the exit, with the blade angle and
%     the thickness they have there: dtheta = tan(beta2) dm / r.
%   2 bladeSurface.m builds the flanks of that longer blade. Up to the exit
%     they are the flanks of the design.
%   3 Each flank is cut where it crosses r = r2.
%   The cut flanks end where (7-48), (7-49) put them, to second order in t:
%   te.vsAungier holds the difference.
%
% SECTIONS  Along which line of the flank does a layer run? Same surface, same
%   thickness in both cases; only the sampling differs.
%   'spanFraction'  constant span fraction f of the camber, as bladeSurface.m
%      (default). The cylinder fixes r of both ends, not z: the flank that
%      ends upstream on the camber takes the axial position the contour has
%      there. JetCat mode 1: the two ends differ by up to 0.0047 mm in z.
%   'revolution'    the flank where it meets the surface of revolution through
%      the camber line of the layer. PUBLISHED: Aungier (2000) p. 144-146
%      finds blade points on a stream surface r_c(z) by moving along the line
%      element, and (7-49) puts both flanks at the same radius of the same
%      meridional surface. DERIVED here: the same search on the finished
%      flanks. Per station two unknowns, the span parameter a on the flank
%      and the position s on the meridional trace (r,z)_m of the camber:
%          r(F(zeta,a)) = r_m(s),   z(F(zeta,a)) = z_m(s)     (Newton)
%      Both ends then lie at r2 and at the exit point of that trace, and the
%      hub and shroud sections lie on the contours. Close to the walls a runs
%      a little outside 0..1 (bladeFlankAt.m). Upstream of the leading edge
%      the trace goes on along its tangent: the blunt corner lies there.
%      Every profile gets the same number of points.
%
% NEEDS  hub and shroud camber lines that both end at r2, and an exit that is
%   not axial. Otherwise it stops with an error.
%
% OPTIONS 'Nlayers' span layers (21); 'Reach' how far the camber is continued,
%   as a multiple of t sin|beta2| in radius (1.5; the short flank needs 0.5);
%   'Sections' as above
% OUTPUT  struct te
%   f          (1 x NL) span fractions
%   pres,suct  cells {layer}: flank points (n x 3) from the leading edge to r2.
%              The last point is on r2; the flanks have different numbers
%   geo        the continued camber as a geo struct; nExtra points added;
%              its export needs a cut at r2
%   r2         [m]
%   rCorner    (2 x NL) radius of the ends of pres and suct before the change [m]
%   mShort     length of camber beyond r2 that the short flank needs [m], as
%              a curve of constant blade angle, largest over the span
%   mFirst     (t/2) tan|beta2|, its first-order value [m]
%   tTheta     (1 x NL) metal on the circle r2 per blade [m]
%   tThetaA    (1 x NL) t/(T . e_theta), Aungier (7-48) [m]
%   vsAungier  largest distance of a flank end from (7-49) [m]
%   onR2       (1 x NL) metal per blade on r2 with the uncut blade [m]
%   betaFlank  (2 x NL) metal angle of the two flanks at r2 [rad]
%   zEnd       (2 x NL) axial position of the ends of pres and suct on r2 [m]
%   span       (N+nExtra x 2 x NL) span fraction of the points, pres and suct
%   zMiss      'revolution': largest axial distance between the interpolated
%              end and the common station that replaces it [m]
p = inputParser;  p.addParameter('Nlayers', 21);  p.addParameter('Reach', 1.5);  p.addParameter('Sections', 'spanFraction');  p.parse(varargin{:});
if ~any(strcmp(p.Results.Sections, {'spanFraction', 'revolution'})), error('bladeTrailingEdge: Sections must be ''spanFraction'' or ''revolution''.'); end
NL = p.Results.Nlayers;  z = geo.zeta(:);  N = numel(z);
if isfield(geo, 'thick_hub'), tk = [geo.thick_hub(:), geo.thick_shr(:)]; else, tk = [geo.thick(:), geo.thick(:)]; end
X = {geo.camber3D_hub, geo.camber3D_shr};  C = {[geo.hub_r(:), geo.hub_z(:)], [geo.shr_r(:), geo.shr_z(:)]};
b = [geo.beta_h(end), geo.beta_s(end)];  r2 = C{1}(N,1);
if abs(C{2}(N,1) - r2) > 1e-9, error('bladeTrailingEdge: hub and shroud end at different radii, %.6g and %.6g m.', r2, C{2}(N,1)); end
if any(abs(b) > 80*pi/180), error('bladeTrailingEdge: the exit blade angle is too close to tangential.'); end

% ---- 1 the camber beyond r2 ---------------------------------------------
K = 24;  R = r2 + (1:K).'/K*max(p.Results.Reach*max(tk(N,:))*max(sin(abs(b))), 1e-3*r2);
g = geo;  g.zeta = [z; 1 + (1:K).'*(z(N) - z(N-1))];  E = cell(1, 2);
for s = 1:2
    d = [1 -4 3]*C{s}(N-2:N,:);  d = d/hypot(d(1), d(2));           % meridional direction at the exit, three points
    if d(1) < 0.1, error('bladeTrailingEdge: the exit is not radial or mixed; a cut at constant radius has no meaning.'); end
    q = atan2(X{s}(N,2), X{s}(N,1)) + tan(b(s))*log(R/r2)/d(1);     % dtheta = tan(beta) dm/r, dm = dr/d(1)
    E{s} = [X{s}; R.*cos(q), R.*sin(q), C{s}(N,2) + (R - r2)*d(2)/d(1)];  tk(N+1:N+K,s) = tk(N,s);
end
g.camber3D_hub = E{1};  g.camber3D_shr = E{2};  g.thick_hub = tk(:,1);  g.thick_shr = tk(:,2);  g.thick = mean(tk, 2);
g.hub_r = [C{1}(:,1); R];  g.shr_r = [C{2}(:,1); R];  g.hub_z = E{1}(:,3);  g.shr_z = E{2}(:,3);
g.theta_h = [geo.theta_h(:); geo.theta_h(end) + tan(b(1))*log(R/r2)];  g.theta_s = [geo.theta_s(:); geo.theta_s(end) + tan(b(2))*log(R/r2)];
g.beta_h = [geo.beta_h(:); b(1)*ones(K,1)];  g.beta_s = [geo.beta_s(:); b(2)*ones(K,1)];

% ---- 2 flanks of both blades --------------------------------------------
L = bladeSurface(g, 'Nlayers', NL);  D = bladeSurface(geo, 'Nlayers', NL);
te = struct('f', L.f, 'pres', {cell(1, NL)}, 'suct', {cell(1, NL)}, 'geo', g, 'nExtra', K, 'r2', r2);
te.rCorner = zeros(2, NL);  te.tTheta = zeros(1, NL);  te.tThetaA = zeros(1, NL);  te.vsAungier = 0;  te.onR2 = zeros(1, NL);  te.betaFlank = zeros(2, NL);  mS = 0;
te.zEnd = zeros(2, NL);  te.span = repmat(reshape(L.f, 1, 1, NL), N+K, 2);  te.zMiss = 0;  te.sections = p.Results.Sections;  rev = strcmp(te.sections, 'revolution');  J = [N + K, N + K];
if rev                                                     % the same flanks, sampled on surfaces of revolution
    for k = 1:NL
        [L.pres_xyz(:,:,k), L.suct_xyz(:,:,k), te.span(:,:,k)] = onRevolution(g, L.f(k));
        for s = 1:2                                              % last point of each flank that every profile can keep, a quarter step inside r2
            if s == 1, F = L.pres_xyz(:,:,k); else, F = L.suct_xyz(:,:,k); end
            r = hypot(F(:,1), F(:,2));  J(s) = min(J(s), find(r < r2 - 0.25*[0; diff(r)], 1, 'last'));
        end
    end
end

% ---- 3 the cut ------------------------------------------------------------
for k = 1:NL
    c = D.mean_xyz(N,:,k);  th0 = atan2(c(2), c(1));  eT = [-sin(th0) cos(th0) 0];  T = L.normal(N,:,k);
    te.tThetaA(k) = D.t_layer(N,k)/abs(T*eT.');  th = zeros(1, 2);
    for s = 1:2
        if s == 1, F = L.pres_xyz(:,:,k);  G = D.pres_xyz(N,:,k); else, F = L.suct_xyz(:,:,k);  G = D.suct_xyz(N,:,k); end
        te.rCorner(s,k) = hypot(G(1), G(2));
        r = hypot(F(:,1), F(:,2));  j = find(r < r2, 1, 'last');       % last point inside r2
        if isempty(j) || j < 3 || j > N+K-2, error('bladeTrailingEdge: a flank does not cross r2; raise ''Reach''.'); end
        i = j-1:j+2;  a = atan2(F(i,2), F(i,1)) - th0;  a = th0 + atan2(sin(a), cos(a));    % four points around the crossing
        w = lagrange(r(i), r2);  th(s) = w*a;  zc = w*F(i,3);
        if rev, te.zMiss = max(te.zMiss, abs(zc - c(3)));  zc = c(3); end    % the trace ends there exactly
        te.zEnd(s,k) = zc;  P = [F(1:min(j, J(s)),:); r2*cos(th(s)), r2*sin(th(s)), zc];
        dw = lagrangeSlope(r(i), r2);  te.betaFlank(s,k) = atan(r2*(dw*a)/sqrt(1 + (dw*F(i,3))^2));
        sg = sign((G - c)*eT.');  A = [r2*cos(th0 + sg*te.tThetaA(k)/(2*r2)), r2*sin(th0 + sg*te.tThetaA(k)/(2*r2)), c(3)];
        te.vsAungier = max(te.vsAungier, norm(P(end,:) - A));
        if s == 1, te.pres{k} = P; else, te.suct{k} = P; end
        if te.rCorner(s,k) < r2                                         % the short flank: camber station that carries its end
            rm = hypot(L.mean_xyz(:,1,k), L.mean_xyz(:,2,k));  mS = max(mS, (lagrange(r(i), r2)*rm(i) - r2)/cos(mean(b)));
        else, te.onR2(k) = r2*abs(th(s) - th0);                          % the uncut blade covers r2 from its end face to the long flank
        end
    end
    te.tTheta(k) = r2*abs(th(1) - th(2));
end
te.mShort = mS;  te.mFirst = max(tk(N,:))/2*tan(max(abs(b)));
end

function w = lagrange(x, x0)
w = ones(1, 4);
for i = 1:4, for j = [1:i-1, i+1:4], w(i) = w(i)*(x0 - x(j))/(x(i) - x(j)); end, end
end

function w = lagrangeSlope(x, x0)
w = zeros(1, 4);
for i = 1:4
    o = [1:i-1, i+1:4];  q = prod(x(i) - x(o));
    w(i) = ((x0-x(o(1)))*(x0-x(o(2))) + (x0-x(o(1)))*(x0-x(o(3))) + (x0-x(o(2)))*(x0-x(o(3))))/q;
end
end

function [P, S, a] = onRevolution(g, f)
% the section of both flanks with the surface of revolution through the camber line of span fraction f
X = (1-f)*g.camber3D_hub + f*g.camber3D_shr;  Y = [hypot(X(:,1), X(:,2)), X(:,3)];
z = [0; cumsum(sqrt(sum(diff(Y).^2, 2)))];  M = spline(z.', Y.');          % the trace over its own length
[b, c, l, k, d] = unmkpp(M);  D = mkpp(b, c(:,1:k-1).*(k-1:-1:1), d);  a = f*ones(numel(z), 2);  h = 1e-6;  Q = cell(1, 2);
for q = 1:2
    s = z;  u = a(:,q);
    for it = 1:40
        s0 = max(s, z(1));  m1 = reshape(ppval(D, s0.'), 2, []).';  m = reshape(ppval(M, s0.'), 2, []).' + (s - s0).*m1;    % trace, tangent upstream of the blade
        e = rz(g, u, q) - m;  if max(abs(e(:))) < 1e-14, break; end
        v = (rz(g, u + h, q) - rz(g, u - h, q))/(2*h);  w = v(:,1).*m1(:,2) - v(:,2).*m1(:,1);     % v du - m1 ds = -e
        u = u - (e(:,1).*m1(:,2) - e(:,2).*m1(:,1))./w;  s = s - (e(:,1).*v(:,2) - e(:,2).*v(:,1))./w;
    end
    if ~(max(abs(e(:))) < 1e-12) || max(abs(u - f)) > 0.25, error('bladeTrailingEdge: no section with the surface of revolution at span %.3f; the blade leans too much there.', f); end
    a(:,q) = u;  Q{q} = flank(g, u, q);
end
P = Q{1};  S = Q{2};
end

function y = rz(g, u, q), F = flank(g, u, q);  y = [hypot(F(:,1), F(:,2)), F(:,3)]; end

function F = flank(g, u, q)
if q == 1, F = bladeFlankAt(g, u); else, [~, F] = bladeFlankAt(g, u); end
end
