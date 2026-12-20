function dif = vanelessDiffuser(outer, r2, T0_1, P0_1, varargin)
% VANELESSDIFFUSER  One-dimensional vaneless diffuser design and analysis,
% implementing thesis chapter 6 (Stanitz 1952 formulation, Aungier 2000
% geometry, Japikse 1996 friction model).
%
% Solves the coupled ODE system for compressible flow with wall friction in
% an annular vaneless passage, marching radially outward from the impeller
% discharge:
%   eq (6.25)  d(M^2)/dRD   -- squared Mach number
%   eq (6.29)  d(tan a)/dRD -- absolute flow angle (from meridional)
%   eq (6.33)  d(theta)/dRD -- streamline wrap
% with the static pressure recovered algebraically from eq (6.31) and the
% friction coefficient from Japikse's correlation eq (6.34),
%   Cf = k*(1.8e5/Re)^0.2,  Re = rho*C*b/mu   (eq 6.35)
% and Sutherland's viscosity law (eq 2.11). Integration is 4th-order
% Runge-Kutta (thesis appendix F). No outer iteration is required -- per
% thesis fig. 6.6 the whole procedure is a single forward march.
%
% GEOMETRY (thesis sec. 6.2, "the geometry recommended by Aungier (2000)"):
%   hub     z_h = A + B*r + C*r^2      (eqs 6.36-6.39)
%   shroud  z_s = D + E*r + F*r^2      (eqs 6.41-6.44)
%   with the hub slope at r2 matched to the IMPELLER hub contour slope
%   alphaC2h, the hub becoming purely radial beyond the blend radius r3,
%   and the shroud carrying the pinch. Beyond r3 both walls are straight,
%   the shroud with slope z'3s = (b3-b5)/(r5-r3)   (eq 6.40).
%   NOTE: eq (3.39)-analogue A is implemented as A = z2h - B*r2 - C*r2^2,
%   i.e. the sign on z2h in the extracted text (-z2h) is treated as a
%   transcription artifact -- with A as printed the hub would not pass
%   through the impeller tip. Verified: this form reproduces both stated
%   properties (slope = cot(alphaC2h) at r2, slope = 0 at r3).
%
% Inputs
%   outer   struct from impellerOuterLoop.m (supplies C2, alpha2, T2, P2,
%           T02, P02, rho2, b2 via outer.b2/outer.C2/outer.alpha2/...)
%   r2      impeller tip radius [m]
%   T0_1,P0_1  compressor inlet stagnation state [K, Pa]
%
% Options (name/value) -- thesis sec. 6.3.1 input list
%   'r3_r2'   blend-radius ratio r3/r2                     (default 1.10)
%   'b3_b2'   pinch: passage width ratio b3/b2             (default 0.90)
%   'r5_r2'   discharge-radius ratio r5/r2                 (default 1.80)
%   'b5_b3'   exit width ratio b5/b3 (1 = parallel walls)  (default 1.00)
%   'alphaC2h' impeller hub contour angle at the tip [rad] (default pi/2,
%             i.e. purely radial; pass geo.alphaC2h to stay consistent
%             with the impeller hub actually generated)
%   'b2'      impeller tip width [m] (default outer.b2; pass geo.b2geo to
%             use the geometric, metal-blocked width instead)
%   'k'       friction constant in eq (6.34). Japikse reports 0.0056-0.025;
%             "some experience is needed to pick values suitable to the
%             type of radial compressor being designed."   (default 0.010)
%   'muRef','TRef','Cs'  Sutherland constants for air
%                                   (default 1.716e-5, 273.15 K, 110.4 K)
%   'gamma','R','cp'                (default 1.4, 287, 1005)
%   'Nstep'   RK4 steps                                     (default 400)
%   'ExportDir' folder for CSV export; '' disables         (default 'CAD_export')
%   'Verbose'                                               (default false)
%
% Output struct "dif":
%   RD, r        non-dimensional and dimensional radius [-, m]
%   b, zh, zs    passage width and wall coordinates [m] (z relative to the
%                impeller tip hub, i.e. z = 0 at the impeller hub trailing edge)
%   alphaC       mean streamline slope from axial [rad]
%   alpha, M     absolute flow angle [rad] and Mach number
%   p, T, rho, C, Cm, Ctheta   static state and velocities
%   theta        streamline wrap angle [rad]
%   Cp           static pressure recovery (p5-p2)/(p02-p2)
%   p5,T5,C5,M5,alpha5   discharge conditions
%   r3,b3,r5,b5  resolved geometry [m]
%   choked       true if the meridional Mach number reached 1 (see below)
%
% CHOKE GUARD: the ODE denominator (M^2 - sec^2 a) vanishes when
% M*cos(alpha) = 1, i.e. the MERIDIONAL Mach number reaches unity. That is
% the physical choking condition for the annular passage, not a numerical
% artifact; the march stops and flags it rather than integrating through.

p = inputParser;
p.addParameter('r3_r2', 1.10);
p.addParameter('b3_b2', 0.90);
p.addParameter('r5_r2', 1.80);
p.addParameter('b5_b3', 1.00);
p.addParameter('alphaC2h', pi/2);
p.addParameter('b2', NaN);
p.addParameter('k', 0.010);
p.addParameter('muRef', 1.716e-5);
p.addParameter('TRef', 273.15);
p.addParameter('Cs', 110.4);
p.addParameter('gamma', 1.4);
p.addParameter('R', 287.0);
p.addParameter('cp', 1005.0);
p.addParameter('Nstep', 400);
p.addParameter('ExportDir', 'CAD_export');
p.addParameter('Verbose', false);
p.parse(varargin{:});
gam = p.Results.gamma;  Rg = p.Results.R;  cp = p.Results.cp;
kf  = p.Results.k;      Ns  = p.Results.Nstep;
muRef = p.Results.muRef; TRef = p.Results.TRef; Cs = p.Results.Cs;
expDir = p.Results.ExportDir;  chatty = p.Results.Verbose;
deg = pi/180;

% ---- inlet condition = impeller discharge (thesis sec 6.3.1) ----
C2 = outer.C2;  alpha2 = outer.alpha2;
T2 = outer.T2;  P2 = outer.P2;  T02 = outer.T02;  P02 = outer.P02;
b2 = p.Results.b2;   if isnan(b2), b2 = outer.b2; end
M2 = C2/sqrt(gam*Rg*T2);
if M2*cos(alpha2) >= 1
    error('vanelessDiffuser: meridional Mach number at inlet is %.3f >= 1 (choked).', M2*cos(alpha2));
end

% ---- geometry (eqs 6.36-6.44) ----
r3 = p.Results.r3_r2*r2;   b3 = p.Results.b3_b2*b2;
r5 = p.Results.r5_r2*r2;   b5 = p.Results.b5_b3*b3;
if r3 <= r2 || r5 <= r3
    error('vanelessDiffuser: require r2 < r3 < r5 (got %.4f, %.4f, %.4f m).', r2, r3, r5);
end
aC2h = p.Results.alphaC2h;
z2h = 0;  z2s = z2h - b2;              % b measured as z_h - z_s
Ch  = (cos(aC2h)/sin(aC2h))/(2*(r2 - r3));      % eq (6.37)
Bh  = -2*r3*Ch;                                  % eq (6.38)
Ah  = z2h - Bh*r2 - Ch*r2^2;                     % eq (6.39), see header note
z3h = Ah + Bh*r3 + Ch*r3^2;
z3s = z3h - b3;
zp3s = (b3 - b5)/(r5 - r3);                      % eq (6.40)
Fs = (z2s - z3s + zp3s*(r3 - r2))/(r3 - r2)^2;   % eq (6.42)
Es = zp3s - 2*r3*Fs;                             % eq (6.43)
Ds = z2s - r2*Es - r2^2*Fs;                      % eq (6.44)

    function z = zhub(r)
        if r <= r3, z = Ah + Bh*r + Ch*r^2;
        else,       z = Ah + Bh*r3 + Ch*r3^2;    % radial beyond blend
        end
    end
    function z = zshr(r)
        if r <= r3, z = Ds + Es*r + Fs*r^2;
        else,       z = (Ds + Es*r3 + Fs*r3^2) + zp3s*(r - r3);
        end
    end
    function w = bwid(r), w = zhub(r) - zshr(r); end
    function a = aCloc(r)
        % NOTE: this step MUST NOT be called 'h'. aCloc is a nested
        % function and therefore shares the parent workspace, so a plain
        % assignment to 'h' here silently overwrote the RK4 march step
        % 'h' set at the top of the march, collapsing it from (RDe-1)/Ns
        % to 1e-7*r2 and freezing the integration at RD = 1.
        hs = 1e-7*r2;
        dz = (0.5*(zhub(r+hs)+zshr(r+hs)) - 0.5*(zhub(r-hs)+zshr(r-hs)))/(2*hs);
        a = atan2(1, dz);                        % from axial; pi/2 = radial
    end
% geometry guards
if abs(bwid(r2) - b2) > 1e-9
    warning('vanelessDiffuser: constructed b(r2) = %.4f mm != b2 = %.4f mm.', bwid(r2)*1000, b2*1000);
end
if min([bwid(r2) bwid(r3) bwid(r5)]) <= 0
    error('vanelessDiffuser: non-positive passage width -- check pinch settings.');
end

    function mu = suth(T), mu = muRef*((TRef+Cs)/(T+Cs))*(T/TRef)^1.5; end

% ---- ODE right-hand side (eqs 6.25, 6.29, 6.33) ----
    function [dy, st] = rhs(RD, y)
        M2s = y(1);  tana = y(2);
        a = atan(tana);  sec_a = 1/cos(a);
        r = RD*r2;  BD = bwid(r)/b2;  aC = aCloc(r);
        hh = 1e-6;
        dBD = (bwid((RD+hh)*r2) - bwid((RD-hh)*r2))/(2*hh)/b2;
        T = T02/(1 + (gam-1)/2*M2s);
        Cl = sqrt(M2s*gam*Rg*T);
        % static pressure, eq (6.31)
        pr = (1/(RD*BD))*(cos(alpha2)/cos(a))*(M2/sqrt(M2s)) ...
             *sqrt((1 + (gam-1)/2*M2^2)/(1 + (gam-1)/2*M2s));
        pl = P2*pr;  rhol = pl/(Rg*T);
        Re = rhol*Cl*bwid(r)/suth(T);
        Cf = kf*(1.8e5/max(Re,1))^0.2;                    % eq (6.34)
        Fr = Cf*sec_a/(BD*sin(aC))*(r2/b2);
        den = M2s - sec_a^2;
        dM2  = -2*(1 + (gam-1)/2*M2s)/den ...
               *((gam*M2s - tana^2)*Fr - dBD/BD - sec_a^2/RD)*M2s;   % eq (6.25)
        dtan = (sec_a^2/den) ...
               *((1 + (gam-1)*M2s)*Fr - dBD/BD - M2s/RD)*tana;       % eq (6.29)
        dth  = tana/(RD*sin(aC));                                    % eq (6.33)
        dy = [dM2; dtan; dth];
        st = struct('p',pl,'T',T,'rho',rhol,'C',Cl,'Cf',Cf,'Re',Re,'b',bwid(r),'aC',aC);
    end

% ---- RK4 march (thesis appendix F) ----
RD0 = 1;  RDe = r5/r2;  h = (RDe - RD0)/Ns;
RD = RD0;  y = [M2^2; tan(alpha2); 0];
n = Ns+1;
dif.RD=zeros(n,1); dif.r=zeros(n,1); dif.b=zeros(n,1); dif.zh=zeros(n,1); dif.zs=zeros(n,1);
dif.alphaC=zeros(n,1); dif.alpha=zeros(n,1); dif.M=zeros(n,1); dif.p=zeros(n,1);
dif.T=zeros(n,1); dif.rho=zeros(n,1); dif.C=zeros(n,1); dif.Cm=zeros(n,1);
dif.Ctheta=zeros(n,1); dif.theta=zeros(n,1); dif.Cf=zeros(n,1); dif.Re=zeros(n,1);
choked = false;  nlast = n;
for i = 1:n
    [~, st] = rhs(RD, y);
    a = atan(y(2));  Mloc = sqrt(y(1));
    dif.RD(i)=RD; dif.r(i)=RD*r2; dif.b(i)=st.b;
    dif.zh(i)=zhub(RD*r2); dif.zs(i)=zshr(RD*r2); dif.alphaC(i)=st.aC;
    dif.alpha(i)=a; dif.M(i)=Mloc; dif.p(i)=st.p; dif.T(i)=st.T;
    dif.rho(i)=st.rho; dif.C(i)=st.C; dif.Cm(i)=st.C*cos(a);
    dif.Ctheta(i)=st.C*sin(a); dif.theta(i)=y(3); dif.Cf(i)=st.Cf; dif.Re(i)=st.Re;
    if Mloc*cos(a) >= 0.999
        choked = true;  nlast = i;
        warning('vanelessDiffuser: meridional Mach -> 1 at r/r2 = %.3f; march stopped (choked).', RD);
        break;
    end
    if i == n, break; end
    k1 = rhs(RD, y);
    k2 = rhs(RD + 0.5*h, y + 0.5*h*k1);
    k3 = rhs(RD + 0.5*h, y + 0.5*h*k2);
    k4 = rhs(RD + h,     y + h*k3);
    y  = y + h/6*(k1 + 2*k2 + 2*k3 + k4);
    RD = RD + h;
end
if choked
    f = fieldnames(dif);
    for q = 1:numel(f)
        if isnumeric(dif.(f{q})) && numel(dif.(f{q})) == n
            dif.(f{q}) = dif.(f{q})(1:nlast);
        end
    end
end

dif.choked = choked;
dif.r3=r3; dif.b3=b3; dif.r5=r5; dif.b5=b5; dif.b2=b2; dif.alphaC2h=aC2h; dif.k=kf;
dif.p5=dif.p(end); dif.T5=dif.T(end); dif.C5=dif.C(end);
dif.M5=dif.M(end); dif.alpha5=dif.alpha(end);
dif.Cp = (dif.p5 - P2)/(P02 - P2);          % static pressure recovery
dif.P02 = P02;  dif.P2 = P2;
% stagnation pressure at discharge (adiabatic: T05 = T02)
dif.P05 = dif.p5*(1 + (gam-1)/2*dif.M5^2)^(gam/(gam-1));
dif.PR_stage = dif.P05/P0_1;                % stage total pressure ratio
dif.omega_loss = (P02 - dif.P05)/(P02 - P2);  % total-pressure loss coefficient

if chatty
    fprintf(['vanelessDiffuser: r5/r2=%.2f b3/b2=%.2f  alpha %.1f->%.1f deg  ' ...
             'M %.3f->%.3f  Cp=%.3f  wrap=%.1f deg\n'], ...
        r5/r2, b3/b2, alpha2/deg, dif.alpha5/deg, M2, dif.M5, dif.Cp, dif.theta(end)/deg);
end

dif.files = {};
if ~isempty(expDir)
    if ~exist(expDir,'dir'), mkdir(expDir); end
    fn = fullfile(expDir,'vaneless_diffuser.csv');
    fid = fopen(fn,'w');
    fprintf(fid,'r_mm,r_over_r2,b_mm,z_hub_mm,z_shroud_mm,alpha_deg,M,p_kPa,T_K,C_ms,Cm_ms,Ctheta_ms,theta_deg,Cf\n');
    M_ = [dif.r*1000, dif.RD, dif.b*1000, dif.zh*1000, dif.zs*1000, dif.alpha/deg, ...
          dif.M, dif.p/1000, dif.T, dif.C, dif.Cm, dif.Ctheta, dif.theta/deg, dif.Cf];
    fprintf(fid,'%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.8f\n', M_.');
    fclose(fid);
    dif.files{end+1} = fn;
end
end
