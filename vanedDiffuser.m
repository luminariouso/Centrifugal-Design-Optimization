function vd = vanedDiffuser(st3, r3, b3, Z, mdot, gas, opt)
% VANEDDIFFUSER  Preliminary sizing, vane geometry and 1D performance of a
% conventional (thin, cambered vane, parallel-walled) vaned diffuser,
% after Aungier (2000), Centrifugal Compressors, sec. 6.7 and ch. 9.
%
% ANGLES: as in Aungier ch. 6 and 9, alpha (flow) and beta (vane) are
% measured from the TANGENTIAL direction in this module.
%
% INPUT  st3  flow at the vane leading-edge radius r3 (end of the vaneless
%             gap): T0, p0, p, T, rho, C, Cm, Cu, alpha_t (from tangent)
%        r3, b3  vane leading-edge radius and passage width [m] (b4 = b3)
%        Z       number of vanes
%        opt     i3_deg, twoThetaGrid, ARgrid, Lmax, r4max, K3, K4, tLE,
%                tMax, Npts
%
% PROCEDURE AND SOURCES
% 1 Leading edge   beta3 = alpha3 + i3 (Aungier sec 6.3, i3 = -0.5 deg
%                  preliminary; sec 9.4 "around -1 deg"); successful
%                  designs have 16 <= beta3 <= 22 deg (sec 9.4).
% 2 Discharge      Aungier sec 6.7: with b4 = b3,
%   sizing           tan(theta_c) = pi*(r4 sin b4 - r3 sin b3)/(Z*L_B)  (6-26)
%                    L  = 2*pi*(r3*Cu3 - r4*Cu4)/(Z*L_B*(C3 - C4))     (6-27)
%                    AR = r4 sin b4/(r3 sin b3)                          (6-28)
%                    L_B ~ 2*r3*(R - 1)/(sin b3 + sin b4), R = r4/r3     (9-21)
%                  "values of 2theta_c from 10.5 deg to 7 deg are checked.
%                  For each, AR values from 2.4 to 1.4 are checked, ignoring
%                  values that require r4 to be greater than the maximum...
%                  The first combination of 2theta_c and AR to yield
%                  L <= 1/3 is selected." Limits: 2theta_c <= 11 deg
%                  (9-11), L <= 1/3 (9-12).
%                  Given (2theta_c, AR), (6-26)+(6-28)+(9-21) reduce to a
%                  quadratic in R (derived here, not printed by Aungier):
%                    G*R^2 - (G+1)*R - AR = 0,
%                    G = 2*Z*tan(theta_c)/(pi*sin^2(b3)*(AR - 1))
%                  Grid steps 0.5 deg and 0.1 are this implementation's.
%                  C4, Cu4 in (6-27) use the ideal discharge (isentropic,
%                  flow angle = vane angle), the design-flow approximation
%                  Aungier states with eq (9-5).
% 3 Camberline     theta(eta) = A ln(eta) + B(eta-1) + C(eta^2-1) + D(eta^3-1),
%                  eta = r/r3                                           (9-22)
%                  cot(beta) = A + B*eta + 2C*eta^2 + 3D*eta^3          (9-23)
%                  The four constants are fixed by beta3, beta4 and the
%                  loading parameters K3, K4 at the two ends (9-24); they
%                  are SOLVED here as a 4x4 linear system instead of using
%                  the printed closed form (9-26)-(9-29), which is not fully
%                  legible in our copy. K is taken as the slope of cot(beta)
%                  in eta normalised by its mean slope, so K3 = K4 = 1 gives
%                  cot(beta) linear in eta (uniform loading) -- the
%                  reconstruction of (9-24) to verify against the original.
%                  Blade length L_B = integral dr/sin(beta)              (9-1)
% 4 Performance    Aungier ch. 9 discharge-blockage correlation, validated on
%                  18 vaned diffusers (Fig. 9-6: 15 of 18 within the test
%                  uncertainty):
%                    W = 2*pi*r*sin(beta)/Z                              (9-2)
%                    2theta_c = 2*atan((W4 - W3)/(2*L_B))                (9-3)
%                    B4 = [K1 + K2*(D - 1)]*L_B/W4                       (9-9)
%                    D  = (PR + 1)^2/4                                   (9-10)
%                    K1 = 0.005 + [1 - 1/(C_L*C_theta)]/5                (9-13)
%                    K2 = 2theta_c*[1 - 2theta_c/(22*C_theta)]/(125*C_theta) (9-14)
%                    C_L = max(1, 3L),  C_theta = max(1, 2theta_c/11)    (9-15),(9-16)
%                  (K2 checked: = 0.044 at 2theta_c = 11, C_theta = 1, the
%                  value Aungier quotes with Fig. 9-2.) PR is "the ratio of
%                  the ideal (no loss) inlet-to-discharge velocity
%                  pressures", which for incompressible flow equals AR
%                  (sec 9.1). Since the velocity-pressure ratio itself tends
%                  to AR^2 for incompressible flow, PR is evaluated as the
%                  square root of (p03 - p3)/(p04i - p4i), which satisfies
%                  PR = AR in that limit -- the reading of (9-7) to verify.
%                  As in Aungier's derivation of B4 ("assuming isentropic
%                  flow and perfect guidance"), the discharge static
%                  pressure p4 is the isentropic core passing the blocked
%                  area A4*(1 - B4) at the vane angle; Cp = (p4-p3)/(p03-p3)
%                  (9-8).
% 5 Exit angle     Carter's deviation rule (Saravanamuttoo et al., Gas
%                  Turbine Theory, eq 5.29): delta = m*theta*sqrt(s/c),
%                  m = 0.23*(2a/c)^2 + 0.1*(alpha_out/50), 2a/c = 1,
%                  applied in the conformally mapped plane (alpha_out =
%                  angle from the meridional direction), with solidity
%                  sigma = Z*(r4-r3)/(2*pi*r3*sin(beta_mean)) (Aungier 5-86).
%                  Aungier's own form (5-85) is the same Howell/Carter
%                  family, but its constants are not legible in our copy.
% 6 Mixed-out exit The blocked core is mixed out to the full area at the
%                  discharge static pressure p4 with the deviated flow
%                  angle; this gives p04 for the downstream components.
%                  Constant-pressure mixing is this implementation's
%                  (conservative) closure.
% 7 Choke          throat at the leading edge, A_th = Z*b3*(W3 - tLE);
%                  aerodynamic throat C_r = sqrt(A3 sin b3/A_th), capped at
%                  1 - (x - 1)^2 (Aungier 5-62 with the impeller cap, 5-31);
%                  choke when C_r*A_th = A* (Aungier sec 5.5), margin and
%                  choking-loss onset ratio C_r*A_th/A* >= 1.1 (5-32) reported.

deg = pi/180;
k = gas.gamma/(gas.gamma - 1);
T0 = st3.T0;  p03 = st3.p0;

% ---------------- 1. leading edge ----------------
a3 = st3.alpha_t;                       % flow angle from tangent [rad]
b3d = a3 + opt.i3_deg*deg;              % vane inlet angle
s3  = sin(b3d);
vd.alpha3 = a3;  vd.beta3 = b3d;  vd.i3 = opt.i3_deg*deg;
vd.beta3InWindow = b3d >= 16*deg && b3d <= 22*deg;   % Aungier sec 9.4

% ---------------- 2. discharge sizing scan ----------------
cands = [];
for tt = opt.twoThetaGrid(:)'
    th = tt/2*deg;
    for AR = opt.ARgrid(:)'
        G = 2*Z*tan(th)/(pi*s3^2*(AR - 1));
        R = ((G + 1) + sqrt((G + 1)^2 + 4*G*AR))/(2*G);
        s4 = AR*s3/R;
        if s4 >= 0.999 || R <= 1, continue; end
        b4d = asin(s4);
        r4 = R*r3;
        if r4 > opt.r4max*(1 + 1e-12), continue; end
        LB = 2*r3*(R - 1)/(s3 + s4);                               % (9-21)
        ex = idealExit(r4, b4d);
        if ~ex.ok, continue; end
        L = 2*pi*(r3*st3.Cu - r4*ex.Cu)/(Z*LB*(st3.C - ex.C));    % (6-27)
        cands = [cands; struct('twoTheta', tt, 'AR', AR, 'R', R, 'r4', r4, ...
                 'beta4', b4d, 'LB', LB, 'L', L)]; %#ok<AGROW>
    end
end
if isempty(cands)
    error('vanedDiffuser: no discharge geometry fits inside r4max = %.2f mm.', 1e3*opt.r4max);
end
okL = find([cands.L] <= opt.Lmax);
vd.nCandidates = numel(cands);  vd.nWithinLimits = numel(okL);
if isempty(okL)
    [~, j] = min([cands.L]);  sel = cands(j);  vd.sizingFeasible = false;
    vd.sizingNote = sprintf(['NO combination meets L <= %.3f within r4max; lowest-L ' ...
        'candidate kept (L = %.3f). Aungier: "the designer will need to modify ' ...
        'the impeller tip velocity triangle".'], opt.Lmax, sel.L);
elseif strcmpi(opt.selection, 'aungierFirst')
    sel = cands(okL(1));  vd.sizingFeasible = true;
    vd.sizingNote = 'Aungier sec 6.7 literal: first (2theta_c, AR) in scan order with L <= 1/3';
else
    % 'maxP0': among the candidates inside Aungier's limits, take the one
    % with the highest exit total pressure from the ch. 9 performance
    % evaluation below. Aungier sec 9.5: "Typical practice is to try
    % alternate values of R, AR and z until the best combination of
    % 2theta_c, L and AR are obtained"; sec 9.8 couples the performance
    % analysis into the design loop. The selection criterion (max p04) is
    % this implementation's.
    bestP = -Inf;  sel = cands(okL(1));
    for j = okL(:)'
        try
            tmp = evaluate(cands(j));
            if tmp.p04 > bestP, bestP = tmp.p04;  sel = cands(j); end
        catch
        end
    end
    vd.sizingFeasible = true;
    vd.sizingNote = 'max exit total pressure among candidates with L <= 1/3, 2theta_c <= 11 (Aungier 9.5/9.8)';
end
vd.selection = opt.selection;
vd = mergeStruct(vd, evaluate(sel));
vd.AR_sizing = sel.AR;  vd.twoTheta_sizing = sel.twoTheta;
vd.L_sizing = sel.L;  vd.LB_approx = sel.LB;

% ======================================================================
    function v = evaluate(sel)
v.r3 = r3;  v.b3 = b3;  v.b4 = b3;  v.Z = Z;
v.alpha3 = a3;  v.beta3 = b3d;  v.i3 = opt.i3_deg*deg;
v.beta3InWindow = b3d >= 16*deg && b3d <= 22*deg;   % Aungier sec 9.4
r4 = sel.r4;  b4d = sel.beta4;  R = sel.R;
v.r4 = r4;  v.beta4 = b4d;  v.R = R;
% ---------------- 3. camberline ----------------
Kp = [opt.K3, opt.K4];
c3 = cot(b3d);  c4 = cot(b4d);  dc = c4 - c3;
% unknowns [A B C D]: cot(1)=c3, cot(R)=c4, dcot/deta at 1 and R = K*dc/(R-1)
M = [1 1 2 3;
     1 R 2*R^2 3*R^3;
     0 1 4 9;
     0 1 4*R 9*R^2];
rhs = [c3; c4; Kp(1)*dc/(R-1); Kp(2)*dc/(R-1)];
cf = M\rhs;
eta = linspace(1, R, opt.Npts)';
cotb = cf(1) + cf(2)*eta + 2*cf(3)*eta.^2 + 3*cf(4)*eta.^3;
beta = atan2(1, cotb);                                  % from tangent
thet = cf(1)*log(eta) + cf(2)*(eta - 1) + cf(3)*(eta.^2 - 1) + cf(4)*(eta.^3 - 1);
r = eta*r3;
LB = trapz(r, 1./sin(beta));                            % (9-1)
v.camber.r = r;  v.camber.theta = thet;  v.camber.beta = beta;
v.camber.coef = cf;  v.LB = LB;
% thickness: constant tMax with linear LE taper from tLE over 20% of the length
sArc = [0; cumsum(hypot(diff(r), r(1:end-1).*diff(thet)))];
fr = sArc/sArc(end);
v.camber.thick = opt.tMax - (opt.tMax - opt.tLE)*max(0, 1 - fr/0.2);
v.tLE = opt.tLE;  v.tMax = opt.tMax;

% ---------------- 4. performance: blockage correlation ----------------
W3 = 2*pi*r3*sin(b3d)/Z;  W4 = 2*pi*r4*sin(b4d)/Z;            % (9-2)
twoTh = 2*atan((W4 - W3)/(2*LB))/deg;                          % (9-3) [deg]
exI = idealExit(r4, b4d);                                      % perfect guidance
L   = 2*pi*(r3*st3.Cu - r4*exI.Cu)/(Z*LB*(st3.C - exI.C));     % (9-4),(9-6)
AR  = r4*sin(b4d)/(r3*sin(b3d));
PR  = sqrt((p03 - st3.p)/(exI.p0 - exI.p));   % ideal velocity-pressure ratio^(1/2)
D   = (PR + 1)^2/4;                                            % (9-10)
CL  = max(1, 3*L);  Cth = max(1, twoTh/11);                    % (9-15),(9-16)
K1  = 0.005 + (1 - 1/(CL*Cth))/5;                              % (9-13)
K2  = twoTh*(1 - twoTh/(22*Cth))/(125*Cth);                    % (9-14)
B4  = (K1 + K2*(D - 1))*LB/W4;                                 % (9-9)
B4  = min(max(B4, 0), 0.9);
A4  = 2*pi*r4*v.b4;
if isfield(opt,'debug') && opt.debug, fprintf('dbg: r4 %.4f b4 %.2f deg AR %.3f LB %.4f W4 %.4f 2th %.2f L %.3f PR %.3f D %.3f K1 %.4f K2 %.4f B4 %.3f C3 %.1f C4i %.1f\n', r4, b4d/deg, AR, LB, W4, twoTh, L, PR, D, K1, K2, B4, st3.C, exI.C); end
core = flowState('angle', gas, mdot, T0, p03, A4*(1 - B4), pi/2 - b4d);
p4  = core.p;
Cp  = (p4 - st3.p)/(p03 - st3.p);                              % (9-8)
v.W3 = W3;  v.W4 = W4;  v.twoTheta = twoTh;  v.L = L;  v.AR = AR;
v.PR = PR;  v.D = D;  v.K1 = K1;  v.K2 = K2;  v.B4 = B4;  v.Cp = Cp;
v.limitsOK = twoTh <= 11 + 1e-9 && L <= 1/3 + 1e-9;           % (9-11),(9-12)
v.inPreferredRange = twoTh >= 10 && twoTh <= 11 && L >= 0.3 && L <= 0.33;   % (9-19)

% ---------------- 5. deviation (Carter, mapped plane) ----------------
bm = 0.5*(b3d + b4d);
sigma = Z*(r4 - r3)/(2*pi*r3*sin(bm));                         % Aungier (5-86)
camb  = (b4d - b3d)/deg;                                       % camber [deg]
dlt = 0;
for it = 1:50
    aOut = 90 - (b4d/deg - dlt);                               % from meridional
    m = 0.23 + 0.1*aOut/50;                                    % 2a/c = 1
    dNew = m*camb/sqrt(sigma);
    if abs(dNew - dlt) < 1e-10, dlt = dNew; break; end
    dlt = dNew;
end
a4 = b4d - dlt*deg;
v.sigma = sigma;  v.camberDeg = camb;  v.deviation = dlt*deg;  v.alpha4 = a4;

% ---------------- 6. mixed-out exit at p4 ----------------
ex = flowState('static', gas, mdot, T0, p4, A4, pi/2 - a4);    % angle from meridional
v.exit = ex;  v.p4 = p4;  v.p04 = ex.p0;
v.omega = (p03 - ex.p0)/(p03 - st3.p);
v.T0 = T0;

% ---------------- 7. throat and choke ----------------
Ath = Z*b3*(W3 - opt.tLE);
x   = (2*pi*r3*b3*sin(b3d))/Ath;
Cr  = min(sqrt(x), 1 - (x - 1)^2);
g = gas.gamma;
rho0 = p03/(gas.R*T0);
rhoS = rho0*(2/(g + 1))^(1/(g - 1));
aS   = sqrt(2*g*gas.R*T0/(g + 1));
Astar = mdot/(rhoS*aS);
v.A_th = Ath;  v.x = x;  v.Cr = Cr;  v.Astar = Astar;
v.chokeMargin = Cr*Ath/Astar - 1;
v.CrRatio = Cr*Ath/Astar;
v.chokingLossFree = v.CrRatio >= 1.1;                        % Aungier (5-32)
    end

% ======================================================================
    function ex = idealExit(r4_, b4_)
        % isentropic, unblocked, flow angle = vane angle (Aungier eq 9-5)
        try
            ex = flowState('angle', gas, mdot, T0, p03, 2*pi*r4_*b3, pi/2 - b4_);
            ex.ok = true;
        catch
            ex = struct('ok', false);
        end
    end
end

function a = mergeStruct(a, b)
f = fieldnames(b);
for q = 1:numel(f), a.(f{q}) = b.(f{q}); end
end
