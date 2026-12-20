function tg = throatGeometry(pres, suct, Z, varargin)
%THROATGEOMETRY  Geometric throat of an impeller passage from 3D blade surfaces.
%
%   tg = throatGeometry(pres, suct, Z)
%   tg = throatGeometry(pres, suct, Z, 'Zeta', zeta, 'ZetaMax', 0.6)
%
% DEFINITION
%   "The throat width of a particular section in the annulus is the minimum
%   spacing between adjacent blades."  Casey & Robinson (2021), sec. 11.5.
%
%   Their eq. (11.29) approximates the throat area from the leading-edge
%   pitch, A* ~ (L/n) Z sum(pi D_i/Z cos(beta_i) - t_i). This function
%   instead finds the minimum spacing directly from the 3D blade surfaces,
%   so the result reflects the real camber, wrap and thickness rather than
%   the leading-edge angle alone. impellerThroat.m evaluates eq. (11.29)
%   alongside it as an independent cross-check.
%
% METHOD
%   1. Blade 1 is blade 0 rotated by 2*pi/Z about the machine (z) axis.
%   2. On each span layer, each blade's outline within zeta <= ZetaMax is
%      the closed polyline  pressure side -> suction side (reversed) -> back
%      to the leading edge, so the blunt leading edge is included.
%   3. The throat width is the exact minimum distance between the two
%      outlines: every vertex of one against every segment of the other, in
%      both directions. The facing surfaces are found automatically; the
%      non-facing pair is always farther apart by the passage plus two
%      blade thicknesses.
%   4. The passage throat area is the ruled strip joining the throat
%      segments of consecutive layers. Each quadrilateral P_k Q_k Q_k+1 P_k+1
%      has vector area (d1 x d2)/2 on its diagonals, exact for a planar quad.
%      Only the component of that vector area along the local passage
%      direction carries mass flow, so the strip area used is
%      |(d1 x d2)/2 . e|, with e the mean-camber tangent at the throat
%      averaged over the two layers. Without this projection, a throat that
%      sits at slightly different streamwise positions on neighbouring
%      layers would add spurious area lying parallel to the flow. The raw
%      (unprojected) area is kept as tg.Araw for comparison.
%
%   The distance measured is the straight 3D chord between the blades, which
%   is what physically bounds the flow. It is not the arc on the stream
%   surface; the difference is below 1% for blade pitches under 25 deg.
%
% INPUTS
%   pres, suct  (N x 3 x NL) pressure and suction surfaces of ONE blade, as
%               returned by bladeSurface: columns x, y, z with z the
%               machine axis [m]. Layer 1 = hub, layer NL = shroud.
%   Z           number of blades bounding the passage (main blades)
%   'Zeta'      (N x 1) normalised meridional coordinate; default 0..1
%   'ZetaMax'   restrict the search to zeta <= ZetaMax on both blades
%               (default 0.6). The throat lies in the inducer; the cap stops
%               the search latching onto a degenerate match deep in the
%               passage. If the throat lands ON the cap, tg.capBinding is
%               set and the cap should be raised.
%
% OUTPUTS (struct tg)
%   width       (1 x NL) throat width per layer [m]
%   P, Q        (NL x 3) throat endpoints on blade 0 and blade 1 [m]
%   zetaP, zetaQ(1 x NL) meridional position of each endpoint
%   r_mid       (1 x NL) radius of the throat midpoint [m]
%   e           (NL x 3) unit passage direction at the throat per layer
%   strip       (1 x NL-1) flow-normal area of each strip [m^2]
%   Apassage    flow-normal throat area of one passage [m^2]
%   A           total flow-normal throat area, Z*Apassage [m^2]
%   Araw        total unprojected strip area, for comparison [m^2]
%   capBinding  true if any endpoint sits on the ZetaMax cap
%
% See also impellerThroat, bladeSurface.

p = inputParser;
p.addParameter('Zeta',    []);
p.addParameter('ZetaMax', 0.6);
p.parse(varargin{:});

[N, ~, NL] = size(pres);
zeta = p.Results.Zeta;
if isempty(zeta), zeta = linspace(0, 1, N)'; end
zeta = zeta(:);
zmax = p.Results.ZetaMax;

if ~isequal(size(pres), size(suct))
    error('throatGeometry: pres and suct must be the same size.');
end
if numel(zeta) ~= N
    error('throatGeometry: Zeta must have one entry per surface point.');
end
if Z < 2 || Z ~= round(Z)
    error('throatGeometry: Z must be an integer >= 2.');
end

k = find(zeta <= zmax + 1e-12);
if numel(k) < 3
    error('throatGeometry: fewer than 3 points with zeta <= ZetaMax.');
end
nk = numel(k);

dth = 2*pi/Z;
Rz  = [cos(dth) -sin(dth) 0; sin(dth) cos(dth) 0; 0 0 1];

% zeta label of every vertex of a closed outline built as below
zOut = [zeta(k); flipud(zeta(k)); zeta(k(1))];

tg.width = zeros(1, NL);
tg.P     = zeros(NL, 3);
tg.Q     = zeros(NL, 3);
tg.zetaP = zeros(1, NL);
tg.zetaQ = zeros(1, NL);
tg.r_mid = zeros(1, NL);
tg.e     = zeros(NL, 3);

for L = 1:NL
    pr = pres(k, :, L);
    su = suct(k, :, L);
    out0 = [pr; flipud(su); pr(1,:)];          % closed outline, blade 0
    out1 = (Rz*out0.').';                      % blade 1

    [d01, v01, s01, zv01, zs01] = vertSegMin(out0, out1, zOut);
    [d10, v10, s10, zv10, zs10] = vertSegMin(out1, out0, zOut);

    if d01 <= d10
        tg.width(L) = d01;  tg.P(L,:) = v01;  tg.Q(L,:) = s01;
        tg.zetaP(L) = zv01; tg.zetaQ(L) = zs01;
    else
        tg.width(L) = d10;  tg.P(L,:) = s10;  tg.Q(L,:) = v10;
        tg.zetaP(L) = zs10; tg.zetaQ(L) = zv10;
    end
    M = 0.5*(tg.P(L,:) + tg.Q(L,:));
    tg.r_mid(L) = hypot(M(1), M(2));

    % passage direction: mean-camber tangent at the two throat endpoints
    meanL = 0.5*(pres(:,:,L) + suct(:,:,L));
    dM    = zeros(N, 3);
    dM(2:N-1,:) = meanL(3:N,:) - meanL(1:N-2,:);
    dM(1,:)     = meanL(2,:) - meanL(1,:);
    dM(N,:)     = meanL(N,:) - meanL(N-1,:);
    tP = interp1(zeta, dM, tg.zetaP(L));
    tQ = (Rz*interp1(zeta, dM, tg.zetaQ(L)).').';
    tP = tP/norm(tP);  tQ = tQ/norm(tQ);
    ee = tP + tQ;
    tg.e(L,:) = ee/norm(ee);
end

% ---- throat area: flow-normal component of each ruled strip -------------
tg.strip = zeros(1, NL-1);
stripRaw = zeros(1, NL-1);
for L = 1:NL-1
    d1 = tg.Q(L+1,:) - tg.P(L,:);
    d2 = tg.P(L+1,:) - tg.Q(L,:);
    vA = 0.5*cross(d1, d2);
    ee = tg.e(L,:) + tg.e(L+1,:);
    ee = ee/norm(ee);
    tg.strip(L) = abs(dot(vA, ee));
    stripRaw(L) = norm(vA);
end
tg.Apassage = sum(tg.strip);
tg.A        = Z*tg.Apassage;
tg.Araw     = Z*sum(stripRaw);

% ---- did the search window bind? -----------------------------------------
zCap = zeta(k(end));
tg.capBinding = any(abs(tg.zetaP - zCap) < 1e-9 | abs(tg.zetaQ - zCap) < 1e-9);
tg.ZetaMax    = zmax;

if any(tg.width <= 0)
    error('throatGeometry: non-positive throat width -- adjacent blades overlap.');
end
end

% ======================================================================
function [dmin, vbest, sbest, zv, zs] = vertSegMin(V, S, zOut)
% Minimum distance from the vertices of polyline V to the segments of
% polyline S. Returns the distance, the vertex, the closest point on S,
% and their interpolated zeta labels.
A  = S(1:end-1, :);
B  = S(2:end,   :);
AB = B - A;
L2 = sum(AB.^2, 2);
L2(L2 < 1e-30) = 1e-30;

nv = size(V, 1);  ns = size(A, 1);
dmin = Inf; vbest = []; sbest = []; zv = NaN; zs = NaN;
for i = 1:nv
    AV = V(i,:) - A;                                   % ns x 3
    t  = sum(AV.*AB, 2)./L2;
    t  = min(max(t, 0), 1);
    C  = A + t.*AB;                                    % closest points
    d  = sqrt(sum((V(i,:) - C).^2, 2));
    [dm, j] = min(d);
    if dm < dmin
        dmin  = dm;
        vbest = V(i,:);
        sbest = C(j,:);
        zv    = zOut(i);
        zs    = zOut(j) + t(j)*(zOut(j+1) - zOut(j));
    end
end
end
