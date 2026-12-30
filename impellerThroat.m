function th = impellerThroat(geo, inlet, Z, m_dot, T0_1, P0_1, gas, omega, varargin)
%IMPELLERTHROAT  Impeller throat area, choke margin and inducer stall check.
%
%   th = impellerThroat(geo, inlet, Z, m_dot, T0_1, P0_1, gas, omega)
%   th = impellerThroat(..., 'Nlayers', 21, 'ZetaMax', 0.6)
%
% Called by meanlineSolve for every design, and through meanlineConfig's
% chokeAt helper by designPoint when opts.designPoint.chokeCheck is on.
%
% ---------------------------------------------------------------------------
% THROAT AREA (primary) -- throatGeometry.m
%   Minimum blade-to-blade distance on each stream surface from the 3D
%   pressure/suction surfaces, strips between surfaces projected onto the
%   local passage direction. Implements Casey & Robinson sec. 11.5 ("The
%   throat width of a particular section in the annulus is the minimum
%   spacing between adjacent blades") and Aungier sec. 7.6, eqs (7-50)-(7-53).
%
% THROAT AREA (cross-check) -- Casey & Robinson eq. (11.29)
%       A_LE = (L Z / n) * sum_i [ (pi D_i / Z) cos(beta'_1,i) - t_i ]
%   evaluated at the leading edge with the leading-edge thickness. It
%   assumes the throat IS the leading edge. When the blade thickens
%   between the leading edge and the true throat, A_LE overstates the
%   throat and is NOT conservative -- see th.ratio_3D_LE.
%
% CHOKE -- Casey & Robinson eqs. (11.30)-(11.34), relative frame
%   Choke is M_rel = 1 at the throat. Rothalpy from the inlet,
%   I = h_t1 - U_1 C_u1, gives the sonic throat temperature
%       c_p T* (gam+1)/2 = I + u^2/2                          -> (11.31)
%   (for zero swirl: T*/T_t1 = 2/(gam+1) [1 + u^2/(2 c_p T_t1)]);
%   isentropic from inlet total, (11.32); choke flow mdot = A rho* a*,
%   (11.33). u is the blade speed at the throat rms radius: "the blade
%   speed at the Euler diameter, or rms diameter, is most representative
%   for choking in the 1D analysis" (C&R sec. 11.5).
%
% AERODYNAMIC THROAT -- Aungier eqs. (5-31), (5-32), (5-62)
%       C_r = sqrt(A_1 sin(beta_1)/A_th) <= 1 - (A_1 sin(beta_1)/A_th - 1)^2
%   Aungier's nomenclature defines A as "an area inside the blade passage",
%   and beta from TANGENT, so A_1 sin(beta_1) is the inlet passage area net
%   of blade metal, projected normal to the blade. Summed over the span that
%   is exactly the C&R (11.29) sum above, so
%       x = A_1 sin(beta_1)/A_th = A_LE / A_th
%   -- the area contraction from the leading edge to the throat. His vaned
%   diffuser form (5-62): "Choke will occur when the effective throat area
%   (C_r A_th) is equal to the sonic flow area, A* = mdot/(rho* C*)." The
%   choking loss (5-32), x_ch = 11 - 10 C_r A_th/A*, is zero for x_ch <= 0,
%   i.e. it starts when CrRatio = C_r A_th/A* drops below 1.1.
%
% INDUCER STALL -- Aungier eq. (5-29)
%   W_1s/W_th >= 1.75 indicates inducer stall; W_th is "obtained from
%   conservation of mass and rothalpy on the mean stream surface at the
%   blade passage throat, including the throat aerodynamic blockage."
%   Aungier p. 153: "It is unwise to violate this criterion for any
%   anticipated operating condition."
% ---------------------------------------------------------------------------
%
% INPUTS
%   geo     from impellerGeometry (zeta, thick_*, camber3D_*)
%   inlet   from impellerDesign (r_span, beta1_span, r1h, r1s, r1m, tB1,
%           taperRatio, state.{Cu1,U1m,W1s,W1m})
%   Z       blades bounding the throat passage (main blades)
%   m_dot, T0_1, P0_1   design mass flow and inlet total state
%   gas     struct with gamma, R, cp
%   omega   shaft speed [rad/s]
%
% OPTIONS
%   'Nlayers'    stream surfaces for the 3D throat           (21)
%   'ZetaMax'    throat search window on the blade           (0.6)
%   'Nle'        span elements for the C&R (11.29) estimate  (40)
%
% OUTPUT (th) -- the fields designPoint's chokeAt consumes are marked *
%   A_th          flow-normal 3D throat area, all passages [m^2]
%   A_raw         unprojected 3D strip area [m^2]
%   A_LE          C&R (11.29) leading-edge estimate [m^2]
%   ratio_3D_LE   A_th / A_LE
%   width, zeta, r_mid, capBinding   per-layer throat from throatGeometry
%   r_rms, u_rms  throat rms radius and blade speed
%   mdot_choke_geo  choke flow on the geometric throat [kg/s]
%   margin_geo  * mdot_choke_geo/m_dot - 1   (geometric choke margin)
%   x_contraction, Cr, A_eff, Astar
%   CrRatio     * C_r A_th / A*   (Aungier; choking loss below 1.1)
%   CrValid     * false if the throat search hit ZetaMax or x is outside
%                 the range where (5-31) gives a positive C_r
%   aungierOK     CrRatio >= 1.1
%   Wth, W1s_Wth, Wth_W1m, stall   throat velocity and (5-29) check
%   tg            the full throatGeometry struct

p = inputParser;
p.addParameter('Nlayers', 21);
p.addParameter('ZetaMax', 0.6);
p.addParameter('Nle', 40);
p.parse(varargin{:});
NL   = round(p.Results.Nlayers);
zmax = p.Results.ZetaMax;
Nle  = round(p.Results.Nle);
Z    = round(Z);

% ---- flow constants ------------------------------------------------------
fl.gam   = gas.gamma;  fl.R = gas.R;  fl.cp = gas.cp;
fl.T01   = T0_1;
fl.rho01 = P0_1/(gas.R*T0_1);
fl.mdot  = m_dot;
st = inlet.state;
Cu1 = 0;
if isfield(st, 'Cu1') && ~isempty(st.Cu1), Cu1 = st.Cu1; end
fl.Irot = gas.cp*T0_1 - st.U1m*Cu1;      % rothalpy, mean stream surface

% ---- cross-check area: C&R (11.29) at the leading edge -------------------
[rs, ks] = sort(inlet.r_span(:));
bs  = inlet.beta1_span(:);  bs = bs(ks);
r1h = inlet.r1h;  r1s = inlet.r1s;  Lle = r1s - r1h;
edges = linspace(r1h, r1s, Nle+1);
rc    = 0.5*(edges(1:end-1) + edges(2:end));
b1    = interp1(rs, bs, rc, 'linear', 'extrap');
tR    = 1;
if isfield(inlet, 'taperRatio') && ~isempty(inlet.taperRatio), tR = inlet.taperRatio; end
tLE   = inlet.tB1*(1 + (tR - 1)*(rc - r1h)/Lle);
if isfield(geo, 'flanks') && strcmp(geo.flanks, 'ruled')        % the metal of the blade that is analysed
    tLE = ruledThickness((rc - r1h)/Lle, inlet.tB1, inlet.tB1*tR, bs(1), b1, bs(end));
end
wLE   = 2*pi*rc/Z.*cos(b1) - tLE;
A_LE  = Z*(Lle/Nle)*sum(max(wLE, 0));

% ---- primary area: 3D throat ---------------------------------------------
sf = bladeSurface(geo, 'Nlayers', NL, 'ExportDir', '', 'Verbose', false);
tg = throatGeometry(sf.pres_xyz, sf.suct_xyz, Z, 'Zeta', geo.zeta, 'ZetaMax', zmax);

% rms radius of the throat, weighted by flow-normal strip area
rc2 = zeros(1, NL-1);
for L = 1:NL-1
    cen = 0.25*(tg.P(L,:) + tg.Q(L,:) + tg.P(L+1,:) + tg.Q(L+1,:));
    rc2(L) = cen(1)^2 + cen(2)^2;
end
r_rms = sqrt(sum(tg.strip.*rc2)/sum(tg.strip));
u     = omega*r_rms;

% ---- choke: C&R (11.31)-(11.33) -------------------------------------------
% Sonic speed taken as sqrt((gam-1) cp T*), not sqrt(gam R T*). The two are
% identical for a calorically perfect gas, but the package's air constants
% (gam 1.4, R 287, cp 1005) are not mutually consistent: cp/(cp-R) =
% 1.39972. Choke is physically the MAXIMUM mass flux for the given rothalpy,
% and with the energy equation written in cp that maximum falls exactly at
% W^2 = (gam-1) cp T (d/dW of T^(1/(gam-1)) W = 0). Using gam R instead
% puts the "sonic" point 2.5e-4 off the true maximum; runTests caught it by
% comparing this closed form against a numerical maximisation.
Tstar = (fl.Irot + 0.5*u^2)/(fl.cp*(fl.gam + 1)/2);
rstar = fl.rho01*(Tstar/fl.T01)^(1/(fl.gam - 1));
astar = sqrt((fl.gam - 1)*fl.cp*Tstar);
A_th  = tg.A;
mdot_choke_geo = A_th*rstar*astar;

% ---- aerodynamic throat: Aungier (5-31), (5-32) ----------------------------
x     = A_LE/A_th;
Cr    = min(sqrt(x), 1 - (x - 1)^2);
A_eff = max(Cr, 0)*A_th;
Astar = m_dot/(rstar*astar);
CrRatio = A_eff/Astar;
CrValid = ~tg.capBinding && x > 0 && x < 2;

% ---- throat velocity and inducer stall: Aungier (5-28), (5-29) ------------
if CrValid && m_dot < A_eff*rstar*astar
    f   = @(W) massAtW(W, u, A_eff, fl) - m_dot;
    Wth = fzero(f, [1e-6*astar, astar]);
else
    Wth = NaN;                               % choked: no subsonic root
end

% ---- assemble --------------------------------------------------------------
th.A_th           = A_th;
th.A_raw          = tg.Araw;
th.A_LE           = A_LE;
th.ratio_3D_LE    = A_th/A_LE;
th.width          = tg.width;
th.zeta           = tg.zetaP;
th.r_mid          = tg.r_mid;
th.capBinding     = tg.capBinding;
th.r_rms          = r_rms;
th.u_rms          = u;
th.Irot           = fl.Irot;
th.Tstar          = Tstar;
th.rho_star       = rstar;
th.a_star         = astar;
th.mdot_choke_geo = mdot_choke_geo;
th.margin_geo     = mdot_choke_geo/m_dot - 1;
th.x_contraction  = x;
th.Cr             = Cr;
th.A_eff          = A_eff;
th.Astar          = Astar;
th.mdot_choke     = A_eff*rstar*astar;
th.CrRatio        = CrRatio;
th.CrValid        = CrValid;
th.aungierOK      = CrValid && CrRatio >= 1.1;
th.Wth            = Wth;
th.W1s_Wth        = st.W1s/Wth;
th.Wth_W1m        = Wth/st.W1m;
th.stall          = isfinite(th.W1s_Wth) && th.W1s_Wth >= 1.75;
th.Z              = Z;
th.Nlayers        = NL;
th.tg             = tg;
end

% ==========================================================================
% Local function, explicit arguments only -- no nested functions, so no
% helper can share or overwrite this function's workspace.
% ==========================================================================
function m = massAtW(W, u, A, fl)
% Mass flow through area A at relative velocity W on a streamline of
% rothalpy fl.Irot and blade speed u, isentropic from the inlet total state.
T = (fl.Irot + 0.5*u^2 - 0.5*W.^2)/fl.cp;
m = fl.rho01*(T/fl.T01).^(1/(fl.gam - 1)).*W*A;
end
