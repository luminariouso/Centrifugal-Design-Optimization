function bd = radialAxialBend(st, rIn, zIn, bIn, bOut, Rch, mdot, gas, opt)
% RADIALAXIALBEND  90-degree meridional bend that turns the radial diffuser
% discharge into an axial annulus ahead of the deswirl vanes (Casey &
% Robinson sec 13.8, Fig. 13.10: "a 90 deg bend at outlet from the radial
% diffuser channel returning the flow to the axial direction").
%
% GEOMETRY. The mean line is a circular arc of radius Rm about the centre
% (zIn + Rm, rIn), starting radial at (zIn, rIn) and ending axial at
% (zIn + Rm, rIn + Rm). The inner-wall (hub-side) radius of curvature is
% Rch; following Aungier's crossover-bend sizing (2000, sec 6.8) the
% default is Rch = (bIn + bOut)/2 with bIn <= bOut <= 2*bIn (eqs 6-29,
% 6-30 -- the inequality and the factor are reconstructed from a poorly
% legible scan and should be checked against the original). Rm = Rch +
% mean width/2. The width varies linearly along the mean line.
%
% FLOW. One-dimensional vaneless annular passage, marched along the
% meridional coordinate m (Aungier sec 5.4):
%   continuity        mdot = rho*Cm*2*pi*r*b                       (5-44, B = 0)
%   angular momentum  d(r*Cu)/dm = -r*cf*C*Cu/(b*Cm)               (5-45 form)
%   losses as entropy rise, T ds = dq_f + dq_c :
%     wall friction   dq_f/dm = cf*C^3/(b*Cm)
%     curvature       dq_c/dm = kappa_m*(p0 - p)*Cm/(13*rho*C)       (5-56)
%   p0 = p0_in*exp(-(s - s_in)/R),  T0 constant (adiabatic)
% Friction on both walls with tau_w = cf*rho*C^2/2, cf from the same
% Japikse correlation the vaneless diffuser uses (thesis eqs 6.34/6.35),
%   cf = k*(1.8e5/Re)^0.2,  Re = rho*C*b/mu.
% The angular-momentum and dissipation terms above are derived here from
% that wall-shear definition; Aungier's printed (5-45) is not fully legible
% in our copy. The curvature term (5-56) is Aungier's, developed "for
% crossover bends" against 35 vaneless-diffuser/return-system tests.
% Diffusion check: Aungier's stall-free area limit (rb)_max = (rb)_1*(1 +
% 0.16*m/b_1) (5-54) is evaluated and reported, not enforced.
%
% INPUT  st  inlet state: T0, p0, Cu (swirl), and rIn, zIn, bIn [m]
% OUTPUT bd  mean-line and wall coordinates, march history, exit state
%            (swirl angle alpha5 from AXIAL), loss coefficient.

N  = opt.Nstep;
bm_ = 0.5*(bIn + bOut);
Rm = Rch + bm_/2;
phi = linspace(0, pi/2, N + 1)';
dphi = phi(2) - phi(1);
zM = zIn + Rm - Rm*cos(phi);   rM = rIn + Rm*sin(phi);
bL = bIn + (bOut - bIn)*phi/(pi/2);
% walls: offset along the in-plane normal (cos phi, -sin phi) points to the
% centre of curvature; inner (hub-side) wall towards the centre
nz = cos(phi);  nr = -sin(phi);
bd.z_inner = zM + nz.*bL/2;   bd.r_inner = rM + nr.*bL/2;
bd.z_outer = zM - nz.*bL/2;   bd.r_outer = rM - nr.*bL/2;
bd.zM = zM;  bd.rM = rM;  bd.b = bL;  bd.Rm = Rm;  bd.Rch = Rch;
bd.bRc = bm_/Rm;

T0 = st.T0;  p0 = st.p0;  rCu = st.Cu*rIn;  s = 0;
kap = 1/Rm;
H = struct('m', zeros(N+1,1), 'p0', 0, 'p', 0, 'C', 0, 'Cm', 0, 'Cu', 0, 'M', 0, 'cf', 0);
f = fieldnames(H);
for q = 2:numel(f), H.(f{q}) = zeros(N+1,1); end
for i = 1:N+1
    r = rM(i);  b = bL(i);
    Cu = rCu/r;
    x = flowState('total', gas, mdot, T0, p0, 2*pi*r*b, Cu);
    Re = x.rho*x.C*b/gas.mu(x.T);
    cf = opt.k*(1.8e5/max(Re, 1))^0.2;
    H.m(i) = Rm*phi(i);  H.p0(i) = p0;  H.p(i) = x.p;  H.C(i) = x.C;
    H.Cm(i) = x.Cm;  H.Cu(i) = Cu;  H.M(i) = x.M;  H.cf(i) = cf;
    if i == N+1, last = x; break; end
    dm = Rm*dphi;
    dqf = cf*x.C^3/(b*x.Cm)*dm;
    dqc = kap*(p0 - x.p)*x.Cm/(13*x.rho*x.C)*dm;                  % (5-56)
    s   = s + (dqf + dqc)/x.T;
    p0  = st.p0*exp(-s/gas.R);
    rCu = rCu - r*cf*x.C*Cu/(b*x.Cm)*dm;
end
bd.hist = H;
bd.exit = last;
bd.exit.alpha_axial = atan2(last.Cu, last.Cm);     % from axial at exit
bd.p0in = st.p0;  bd.p0out = last.p0;
bd.pin = H.p(1);
bd.omega = (st.p0 - last.p0)/(st.p0 - H.p(1));
bd.rOutExit = rM(end) + bOut/2;  bd.rInExit = rM(end) - bOut/2;  bd.rMeanExit = rM(end);
bd.zExit = zM(end);
% Aungier (5-54) stall-free area check along the passage
rb  = rM.*bL;
rbMax = rb(1)*(1 + 0.16*H.m/bIn);
bd.areaCheckOK = all(rb <= rbMax*(1 + 1e-9));
end
