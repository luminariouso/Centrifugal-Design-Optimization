function le = leadingEdgeIncidence(geo, inlet, Z)
% LEADINGEDGEINCIDENCE  Incidence of the blade that was actually generated,
% against the incidence that was requested, and the leading-edge metal.
%
%   le = leadingEdgeIncidence(geo, inlet, Z)
%
% CONVENTIONS (the same for both columns): angles from meridional, negative
% against rotation; i = beta - alpha'; flow alpha'(r) = atan((Cu1 - omega
% r)/Cm1) with the uniform Cm1 of the inlet design. Positive i = blade less
% tangential than the flow.
%
% REQUESTED  beta linear in radius between beta1h and beta1s, Schiff (3.54),
%   p. 31. This is what the inlet is sized with.
% REALIZED   tangent of the generated 3D camber surface at the leading edge:
%   X(f, zeta) = (1-f) X_h(zeta) + f X_s(zeta), derivative with respect to
%   zeta at zeta = 0 (three-point one-sided difference, second order), then
%   tan(beta) = tangential component / meridional component.
%
% WHY THEY DIFFER (derivation). The blade consists of straight lines that
% join equal fractions of hub and shroud (Schiff p. 28). Both contours start
% axially, the leading edge is radial, so with s' = ds/dzeta at the leading
% edge
%   tan(beta(f)) = [(1-f) s'_h tan(beta1h) + f s'_s tan(beta1s)]
%                  / [(1-f) s'_h + f s'_s].
% A length-weighted mean of TANGENTS, not the linear mean of ANGLES of
% (3.54). |tan| is convex, so between the walls the ruled blade is more
% tangential than requested and the realized incidence is lower. le.formula
% evaluates this expression; it must agree with the extracted tangent.
%
% METAL. The leading-edge metal is Z t(r)/cos(beta(r)) per unit radius. The
% thickness at hub and shroud is compared between the inlet sizing (tB1,
% taperRatio) and the generated blade, and the net annulus is integrated
% with the requested and with the realized blade angle.
%
% OUTPUT le.station (hub, mean, shroud): r [m], alpha1p, beta_req, beta_real,
%   i_req, i_real, formula [rad]; le.gap_mean = i_real - i_req at the mean
%   radius; le.metal: t_hub, t_shr (sizing and blade) [m], consistent,
%   A_need = m/(rho1 Cm1), A_req, A_real net annulus [m^2];
%   le.continuity: rho1 Cm1 A/m - 1 at the flow state of the inlet design,
%     separated into two causes (added 2026-12-28):
%       discretisation  A_size/A_need - 1: the angle law of the sizing,
%                       (3.54) by default, integrated finely (400 midpoints)
%                       against the slice march
%       angleLaw        (A_real - A_size)/A_need: that law replaced by the
%                       angles of the generated surface
%       total           A_real/A_need - 1
%     and the equal-area radius: r1m of the sizing, r1m_size and r1m_real,
%     the radii that halve A_size and A_real [m]
%   ALE_req, ALE_real leading-edge area normal to the blade, Casey &
%   Robinson (2021) eq (11.29), p. 355, with either blade angle [m^2]
% With geo.flanks = 'ruled' the metal is that of the ruled blade,
% ruledThickness.m; the sizing keeps its own, so A_need does not change.
% No iteration.
deg = pi/180;
st = inlet.state;  r1h = inlet.r1h;  r1s = inlet.r1s;
omega = st.U1m/inlet.r1m;
flow  = @(r) atan((st.Cu1 - omega*r)/st.Cm1);
breq  = @(r) inlet.beta1h + (r - r1h)/(r1s - r1h)*(inlet.beta1s - inlet.beta1h);

dz  = geo.zeta(2) - geo.zeta(1);
dH  = (-3*geo.camber3D_hub(1,:) + 4*geo.camber3D_hub(2,:) - geo.camber3D_hub(3,:))/(2*dz);
dS  = (-3*geo.camber3D_shr(1,:) + 4*geo.camber3D_shr(2,:) - geo.camber3D_shr(3,:))/(2*dz);
XH  = geo.camber3D_hub(1,:);  XS = geo.camber3D_shr(1,:);

% ds/dzeta at the leading edge, for the closed form
sph = lead([geo.hub_z(1:3), geo.hub_r(1:3)], dz);
sps = lead([geo.shr_z(1:3), geo.shr_r(1:3)], dz);

rr = [r1h, inlet.r1m, r1s];  nm = {'hub', 'mean', 'shroud'};
for k = 1:3
    f = (rr(k) - r1h)/(r1s - r1h);
    le.station(k).name      = nm{k};
    le.station(k).r         = rr(k);
    le.station(k).alpha1p   = flow(rr(k));
    le.station(k).beta_req  = breq(rr(k));
    le.station(k).beta_real = surfAngle(f, XH, XS, dH, dS);
    le.station(k).formula   = atan(((1-f)*sph*tan(inlet.beta1h) + f*sps*tan(inlet.beta1s)) ...
                                   /((1-f)*sph + f*sps));
    le.station(k).i_req     = le.station(k).beta_req  - le.station(k).alpha1p;
    le.station(k).i_real    = le.station(k).beta_real - le.station(k).alpha1p;
end
le.gap_mean = le.station(2).i_real - le.station(2).i_req;
le.sPrime   = [sph, sps];

% ---- metal ----
tR = inlet.taperRatio;
m.t_hub = [inlet.tB1,    geo.thick_hub(1)];
m.t_shr = [inlet.tB1*tR, geo.thick_shr(1)];
m.consistent = all(abs(diff([m.t_hub; m.t_shr], 1, 2)) < 1e-12);
n = 400;  e = linspace(r1h, r1s, n+1);  rc = 0.5*(e(1:n) + e(2:n+1));  w = (r1s - r1h)/n;
fc = (rc - r1h)/(r1s - r1h);  t = geo.thick_hub(1) + (geo.thick_shr(1) - geo.thick_hub(1))*fc;
bR = arrayfun(@(f) surfAngle(f, XH, XS, dH, dS), fc);
if isfield(geo, 'flanks') && strcmp(geo.flanks, 'ruled')        % straight flanks: thinner between hub and shroud
    t = ruledThickness(fc, geo.thick_hub(1), geo.thick_shr(1), surfAngle(0, XH, XS, dH, dS), bR, surfAngle(1, XH, XS, dH, dS));
end
m.A_need = st.A1_eff;
m.A_req  = sum(2*pi*rc - Z*t./cos(breq(rc)))*w;
m.A_real = sum(2*pi*rc - Z*t./cos(bR))*w;
m.ALE_req  = sum(max(2*pi*rc.*cos(breq(rc)) - Z*t, 0))*w;      % C&R (11.29)
m.ALE_real = sum(max(2*pi*rc.*cos(bR) - Z*t, 0))*w;
le.metal = m;
% continuity, with the two causes apart; bz is the law the inlet was sized with
bz = breq(rc);
if isfield(inlet, 'angleLaw') && strcmp(inlet.angleLaw, 'generated')
    qq = sps/sph;  bz = atan(((1-fc)*tan(inlet.beta1h) + fc*qq*tan(inlet.beta1s))./((1-fc) + fc*qq));
end
cR = cumsum(2*pi*rc - Z*t./cos(bR))*w;  cZ = cumsum(2*pi*rc - Z*t./cos(bz))*w;
co.discretisation = cZ(end)/m.A_need - 1;
co.angleLaw       = (m.A_real - cZ(end))/m.A_need;
co.total          = m.A_real/m.A_need - 1;
co.r1m      = inlet.r1m;
co.r1m_size = interp1([0 cZ], e, 0.5*cZ(end));
co.r1m_real = interp1([0 cR], e, 0.5*cR(end));
le.continuity = co;
le.maxGap = max(abs(bR - breq(rc)))/deg;                 % [deg] over the span
end

% ======================================================================
function b = surfAngle(f, XH, XS, dH, dS)
X = (1-f)*XH + f*XS;  d = (1-f)*dH + f*dS;
r = hypot(X(1), X(2));  er = [X(1) X(2)]/r;  et = [-er(2) er(1)];
b = atan((d(1:2)*et.')/hypot(d(1:2)*er.', d(3)));
end

function s = lead(P, dz)
d = (-3*P(1,:) + 4*P(2,:) - P(3,:))/(2*dz);  s = hypot(d(1), d(2));
end
