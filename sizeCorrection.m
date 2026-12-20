function sc = sizeCorrection(phi, W1, T1, rho1, c, b2, D2, gas, opt)
% SIZECORRECTION  Efficiency correction for size, Reynolds number,
% roughness and tip clearance, relative to the large machine that the
% global efficiency correlations (Aungier eqs 6-1/6-2, Casey & Robinson
% eq 10.55) describe.
%
% Casey & Robinson (Radial Flow Turbocompressors, sec. 10.7.1): the global
% correlations describe "typical large-scale machines with a diameter
% above 250 mm" and "corrections for the size, Reynolds number, roughness
% and clearance are needed for small-scale stages with impeller diameters
% less than 200 mm". For small machines with poor relative clearance "the
% correlations will certainly be too optimistic".
%
% REFERENCE MACHINE. Both corrections are taken between two conditions of
% the SAME duty (same phi, Mu2, inlet state, blade shape):
%   condition 1: the stage scaled up to D_ref (default 300 mm) with a
%                typical large-machine clearance eps_ref (default 0.4 mm;
%                C&R sec 11.3.1: "typically between 0.3 and 0.5 mm for
%                stages with an impeller diameter above 200 mm")
%   condition 2: the actual stage, diameter D2, clearance eps.
% Absolute roughness Ra is the same in both (same manufacturing process).
%
% 1) REYNOLDS / SIZE / ROUGHNESS  -- C&R eqs (10.23), (10.24), (10.36), (10.37)
%      Re      = W1*c/nu1        mean inlet relative velocity, blade camber
%                                length, inlet kinematic viscosity
%      cd,lam  = 4*k1/sqrt(Re)
%      cd,turb = 0.544 / (-log10(0.2*Ra/c + 12.5/Re))^2.15
%      t = k2*(cd,lam/cd,turb - 1),  P = 1/(1+exp(-t))
%      cd      = P*cd,lam + (1-P)*cd,turb        k1 = 2.656, k2 = 5
%      beta_ref = 0.05 + 0.002/(phi_t1 + 0.0025)     (Dietmann et al. 2020)
%      d_eta_Re = -beta_ref*(cd,2 - cd,1)/cd,ref,  cd,ref = 0.012
%    Check: smooth surface, Re = 1e7 gives cd = 0.0120, the C&R reference.
%
% 2) TIP CLEARANCE  -- C&R eq (8.57)
%      d_eta_cl = Kcl*[(eps/b2) - (eps/b2)_ref],   Kcl = -0.3
%    (Pampreen's exchange rate: +1% relative clearance -> -0.3 points.)
%    Shrouded impellers get no clearance correction.
%
% phi is Aungier's flow coefficient m/(rho01*pi*r2^2*U2); C&R's global
% flow coefficient is phi_t1 = (pi/4)*phi.
%
% Inputs: W1 [m/s], T1 [K] and rho1 [kg/m^3] inlet STATIC state, c blade
% camber length [m], b2 impeller exit width [m], D2 [m], gas struct,
% opt struct with fields enabled, Ra, clearance, Dref, epsRef, Kcl,
% open (true for unshrouded).

sc.enabled = opt.enabled;
phiT1 = pi/4*phi;
nu1   = gas.mu(T1)/rho1;

Re1 = W1*c/nu1;                       % actual machine
Re0 = Re1*(opt.Dref/D2);              % reference machine: c scales with D
cd1 = dissipation(Re1, opt.Ra/c);
cd0 = dissipation(Re0, opt.Ra/(c*opt.Dref/D2));
cdRef   = 0.012;
betaRef = 0.05 + 0.002/(phiT1 + 0.0025);

sc.Re = Re1;  sc.Re_ref = Re0;  sc.nu1 = nu1;  sc.c = c;
sc.cd = cd1;  sc.cd_refMachine = cd0;  sc.betaRef = betaRef;
sc.dEta_Re = -betaRef*(cd1 - cd0)/cdRef;

if opt.open
    sc.epsb2     = opt.clearance/b2;
    sc.epsb2_ref = opt.epsRef/(b2*opt.Dref/D2);   % b2 scales with D
    sc.dEta_cl   = opt.Kcl*(sc.epsb2 - sc.epsb2_ref);
else
    sc.epsb2 = 0;  sc.epsb2_ref = 0;  sc.dEta_cl = 0;
end

sc.dEta_calib = opt.dEta;                         % user calibration offset
sc.dEta_phys  = sc.dEta_Re + sc.dEta_cl;
if ~opt.enabled
    sc.dEta_phys = 0;                             % physical corrections off;
end                                               % calibration offset still applies
sc.dEta = sc.dEta_phys + sc.dEta_calib;
end

% ======================================================================
function cd = dissipation(Re, relRough)
% C&R eqs (10.23)-(10.24) with Dietmann et al. (2020) constants
k1 = 2.656;  k2 = 5;
cdL = 4*k1/sqrt(Re);
cdT = 0.544/(-log10(0.2*relRough + 12.5/Re))^2.15;
t   = k2*(cdL/cdT - 1);
P   = 1/(1 + exp(-t));
cd  = P*cdL + (1 - P)*cdT;
end
