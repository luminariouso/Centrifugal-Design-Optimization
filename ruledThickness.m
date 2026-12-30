function t = ruledThickness(f, th, ts, bh, b, bs)
% RULEDTHICKNESS  Leading-edge thickness of a blade with ruled flanks.
%
%   t = ruledThickness(f, th, ts, bh, b, bs)
%
% PURPOSE  opts.geom.flanks = 'ruled' joins the pressure points of hub and
%   shroud by a straight line, and the suction points likewise (Aungier 2000,
%   sec 7.5, p. 146; Schiff 2013, p. 46). Between them the blade is then
%   thinner than the linear blend of th and ts, because the two normals point
%   in different directions.
% DERIVATION  At the leading edge the line elements are radial (hub and
%   shroud start at the same wrap angle), so all normals lie in the plane of
%   the tangential and axial directions and turn with the blade angle. The
%   vector between the two flanks is (1-f) th T(bh) + f ts T(bs). Its part
%   along the local normal T(b) is
%       t = (1-f) th cos(b - bh) + f ts cos(bs - b).
%   Equal to bladeSurface.m's t_layer at zeta = 0 (testRuledSurfaces.m).
% INPUT  f span fraction; th, ts thickness at hub and shroud [m]; bh, bs, b
%   metal angles at hub, shroud and f [rad]. Vectors of one size or scalars.
% OUTPUT t [m], normal to the camber surface
t = (1-f).*th.*cos(b - bh) + f.*ts.*cos(bs - b);
end
