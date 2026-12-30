function [P, S, T, t] = bladeFlankAt(geo, f)
% BLADEFLANKAT  Pressure and suction surface at any span fraction.
%
%   [P, S] = bladeFlankAt(design.geom, 0.37)        % one section
%   [P, S] = bladeFlankAt(design.geom, fVector)     % f may change along the blade
%
% PURPOSE  bladeSurface.m gives evenly spaced layers. The cut at r2
%   (bladeTrailingEdge.m) and the check of a returned blade need the SAME
%   surface at other places. This is the same formula with a free f:
%   X = (1-f) X_h + f X_s, S x B normal, X +- t/2 T, Aungier (2000) sec 7.5,
%   (7-40), (7-42), (7-45), p. 145-146. For a constant f the points equal those
%   of bladeSurface.m digit for digit (testBladeGenExport.m).
% RANGE  f a little below 0 or above 1 continues the straight line element and
%   the linear thickness past hub or shroud. Used for sections that must
%   end exactly on the contour; a construction of this project.
% FLANK FORM  only the package's normal form. A geometry marked with another one
%   (geo.flanks, branch dev/ruled-blade-surfaces) is refused, not misread.
% INPUT  geo  camber3D_hub, camber3D_shr, thick_hub, thick_shr (or thick)
%        f    scalar, or (N x 1), one value per station
% OUTPUT P, S (N x 3) [m]; T (N x 3) unit normal; t (N x 1) thickness [m]
if isfield(geo, 'flanks') && ~strcmp(geo.flanks, 'normal'), error('bladeFlankAt: only flanks normal to the camber at every span; this geometry has ''%s''.', geo.flanks); end
H = geo.camber3D_hub;  Q = geo.camber3D_shr;  N = size(H, 1);  f = f(:).*ones(N, 1);
if isfield(geo, 'thick_hub') && isfield(geo, 'thick_shr'), a = geo.thick_hub(:);  b = geo.thick_shr(:); else, a = geo.thick(:);  b = a; end
i = [2, 3:N, N];  j = [1, 1:N-2, N-1];                                  % neighbours of bladeSurface.m
X = (1-f).*H + f.*Q;  t = (1-f).*a + f.*b;
D = ((1-f).*H(i,:) + f.*Q(i,:)) - ((1-f).*H(j,:) + f.*Q(j,:));           % along the blade at constant f
D = D./sqrt(sum(D.^2, 2));  B = Q - H;  B = B./sqrt(sum(B.^2, 2));
T = cross(D, B, 2);  T = T./sqrt(sum(T.^2, 2));  P = X + 0.5*t.*T;  S = X - 0.5*t.*T;
end
