function ms = meanStreamline(geo, Z, varargin)
% MEANSTREAMLINE  Passage area and mean streamline of the generated
% impeller, Schiff (2013) Appendix C, p. 135-140, and the local blade
% blockage of his eq (3.61), p. 34.
%
%   ms = meanStreamline(geo, Z)
%   ms = meanStreamline(geo, Z, 'Nchi', 160, 'Split', 'annulus')
%
% WHY. The blade loading limit needs the mean camberline length L_B of the
% blade that is built (Schiff eq 3.33, p. 24, and p. 35: "Having calculated
% the mean stream line length LB the 'new' number of blades can be
% calculated"). The 5 Dec package used L_B = r2 (finding F2, decision D2).
%
% EQUATIONS, for each quasi-normal joining hub and shroud points of the
% same index i. chi runs along it from the hub [m]; angles from meridional.
%   beta(chi) = beta_h + (beta_s - beta_h) chi/l                    (C.7)
%   dA_ann    = (2 pi r - Z t/cos(beta)) cos(eps) dchi         (3.61),(C.8)
%   dA_pass   = dA_ann cos(beta)                                   (C.10)
%   eps       = mean deviation of the quasi-normal from the true normals
%               at hub and shroud (C.1)-(C.6); Aungier (2000) eq (7-34)
%   mean streamline: the point with half of A_pass below it   (C.11), p. 139
%   l_s,i     = sqrt(dz^2 + dr^2)/cos(beta_mean),  L_B = sum l_s (C.13)-(C.15)
%
% APPROXIMATIONS
%   In the source: blade angle linear along the quasi-normal, blockage from
%   blade lean neglected (p. 25), uniform fluid properties on each
%   quasi-normal (p. 137), flow follows the blade.
%   Mine: (1) Schiff marches N equal area increments and iterates their
%   size. Here the areas of Nchi equal WIDTH increments are summed, and the
%   half-area point is found by interpolation. Both converge to the same
%   integral; testSourceForms checks the order. (2) The blade thickness may vary
%   linearly along the quasi-normal (Casey & Robinson eq 19.1), where
%   Schiff's is constant. For a constant thickness the forms are identical.
%   (3) Schiff's text is not explicit about which area is halved: p. 137
%   guesses equal increments, (C.11) multiplies the PASSAGE increment. The
%   passage area is used; 'Split','annulus' gives the other reading.
%
% INPUT   geo from impellerGeometry [m, rad]; Z blade count.
% OPTIONS 'Nchi' increments per quasi-normal (40); 'Split' 'passage'|'annulus'
% OUTPUT  struct ms
%   LB        mean camberline length [m]             (C.15)
%   LB3D      length of the same line on the ruled 3D surface actually
%             generated [m]; differs because a ruled blade does not have a
%             blade angle linear along the span (finding F9)
%   z, r      mean streamline coordinates [m];  beta its blade angle [rad]
%   fchi      position chi/l of the streamline [-]
%   A_ann     net annulus area on each quasi-normal [m^2]
%   A_pass    net passage area normal to the blade [m^2]
%   A_metal   annulus area taken by blade metal [m^2]
%   width     l cos(eps) [m]                         (C.12);  eps [rad]
% No iteration, no tolerance.
% FAILURE  Where the blade metal takes the whole passage (a blade angle near
%   90 deg after an inlet that did not converge), no point halves the area.
%   The streamline and LB are then NaN, and impellerChain reports the count
%   as not converged. Before 2026-12-28 this stopped with an index error.

p = inputParser;
p.addParameter('Nchi', 40);
p.addParameter('Split', 'passage');
p.parse(varargin{:});
n = p.Results.Nchi;

hz = geo.hub_z(:);  hr = geo.hub_r(:);  sz = geo.shr_z(:);  sr = geo.shr_r(:);
ell = hypot(sz - hz, sr - hr);
aQN = atan2(sr - hr, sz - hz);
aC  = 0.5*(contourAngle(hz, hr) + contourAngle(sz, sr));
eps_ = aQN - (aC + pi/2);                                   % (C.6) averaged

f  = ((1:n) - 0.5)/n;                                       % increment centres
one = ones(1, n);
r  = hr*one + (sr - hr)*f;
b  = geo.beta_h(:)*one + (geo.beta_s(:) - geo.beta_h(:))*f;
t  = geo.thick_hub(:)*one + (geo.thick_shr(:) - geo.thick_hub(:))*f;
w  = (ell.*cos(eps_))*one/n;
dMetal = Z*t./cos(b).*w;
dAnn   = 2*pi*r.*w - dMetal;                                % (3.61), (C.8)
dPass  = dAnn.*cos(b);                                      % (C.10)
if strcmpi(p.Results.Split, 'annulus'), dS = dAnn; else, dS = dPass; end

cum = [zeros(numel(hz),1), cumsum(dS, 2)];
fm = zeros(numel(hz), 1);
for i = 1:numel(hz)
    half = 0.5*cum(i,end);
    j = find(cum(i,:) <= half, 1, 'last');
    if isempty(j) || j > n, fm(i) = NaN; continue; end      % no half-area point: the metal fills the passage
    fm(i) = (j - 1 + (half - cum(i,j))/(cum(i,j+1) - cum(i,j)))/n;
end
z  = hz + fm.*(sz - hz);  rm = hr + fm.*(sr - hr);
bm = geo.beta_h(:) + fm.*(geo.beta_s(:) - geo.beta_h(:));
ls = hypot(diff(z), diff(rm))./cos(0.5*(bm(1:end-1) + bm(2:end)));   % (C.14)

X  = geo.camber3D_hub + (fm*ones(1,3)).*(geo.camber3D_shr - geo.camber3D_hub);

ms.LB      = sum(ls);                                       % (C.15)
ms.LB3D    = sum(sqrt(sum(diff(X).^2, 2)));
ms.z = z;  ms.r = rm;  ms.beta = bm;  ms.fchi = fm;
ms.A_ann   = sum(dAnn, 2);
ms.A_pass  = sum(dPass, 2);
ms.A_metal = sum(dMetal, 2);
ms.width   = ell.*cos(eps_);
ms.eps     = eps_;
ms.Nchi    = n;
ms.split   = lower(p.Results.Split);
end

% ======================================================================
function a = contourAngle(z, r)
% Contour angle from axial [rad]: mean of the slopes before and after each
% point, one-sided at the ends (Schiff C.1-C.5).
s = atan2(diff(r), diff(z));
a = [s(1); 0.5*(s(1:end-1) + s(2:end)); s(end)];
end
