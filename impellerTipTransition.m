function tt = impellerTipTransition(outer, b2geo, r2, mdot, gas, mode)
% IMPELLERTIPTRANSITION  State handed from the impeller tip to the
% diffuser, on the diffuser's GEOMETRIC inlet area (external review ER-08,
% REQ-033).
%
%   tt = impellerTipTransition(outer, b2geo, r2, mdot, gas, mode)
%
% THE PROBLEM. impellerOuterLoop sizes the exit on the BLOCKED area,
% A2 = lambda*mdot/(rho2*Cm2) (Aungier eq 6-4 / thesis eq 3.28), so
% (rho2, Cm2) is the state of the through-flow core. The diffuser, however,
% starts on the full annulus 2*pi*r2*b2geo. Passing (rho2, Cm2) to it
% unchanged puts Q = rho2*Cm2*2*pi*r2*b2geo/mdot (~1.24 for the JetCat
% case) times the design mass flow into the diffuser. Q reflects both the
% tip-distortion blockage (lambda) and the trailing-edge blade metal, since
% b2geo is the full tip width and the diffuser has no blades.
%
% THE MODES. Each conserves mass on 2*pi*r2*b2geo, angular momentum
% (Cu unchanged at r = r2) and total enthalpy (adiabatic). They differ only
% in the fourth relation:
%   'mixedOut'  meridional momentum, the sudden-expansion (jet-wake)
%               mixing of Johnston & Dean (1966): the core at (p2, rho2,
%               Cm2) on its effective area, a wake carrying no meridional
%               momentum, and p2 acting on the full area,
%                   p2*A + mdot*Cm2 = p_m*A + mdot*Cm_m,   A = 2*pi*r2*b2geo.
%               The total-pressure loss is the mixing loss, charged at the
%               impeller tip. Low-Mach limit: Borda-Carnot,
%               dp0 = rho*(Cm2 - Cm_m)^2/2 (runTests checks this).
%   'massAngMom' total pressure held at P02; Cm from continuity on the full
%               area. This is the rule exitSystem already applies at the
%               vane leading edge (Aungier sec 9.4: "conservation of mass
%               and angular momentum ... will basically determine all other
%               fluid dynamics ... at the leading edge"). It assumes the
%               mixing loss is already inside the impeller efficiency.
%   'legacy'    the 5 Dec behaviour: (rho2, Cm2) passed through unchanged;
%               continuity not satisfied (Q ~ 1.24).
%
% OUTPUT tt: a struct with the fields vanelessDiffuser reads from `outer`
% (C2, alpha2, T2, P2, T02, P02), plus Q_in (the mass-flow ratio before
% the transition), Q_out (after; 1 by construction except 'legacy'),
% Cm, Cu, M, Mm, dP0 (total-pressure loss) and mode.
%
% UNITS     SI; angles in rad from the meridional direction.
% NUMERICS (mixedOut)
%   unknown    Cm_m, the mixed meridional velocity
%   residual   momentum balance F(Cm_m) [N]
%   method     fminbnd finds the minimum of F, which separates the subsonic
%              from the supersonic root; fzero then brackets the subsonic
%              one. A bracket is used so the solver cannot land on the wrong
%              root. Tolerances: MATLAB/Octave defaults of fzero.
%   failure    error if F has no subsonic root.
%   check      the balance is a quadratic in Cm_m; solving that quadratic
%              directly gives the same state (verification/independent_chain.py).
%
% WHAT IS PROVEN AND WHAT IS NOT (docs/11, D4 and D5)
%   1. Cm2 = m/(rho2 A2) is the MEAN velocity on the net passage area in
%      Aungier (2000) eqs 4-3, 4-5, 6-20 and Schiff (3.53). With
%      opts.source.tipDistortion = 'work' the code uses it, and Q_in
%      contains blade metal only. The legacy form 'area' sizes A2 =
%      lambda m/(rho2 Cm2), so Q_in contains distortion and metal.
%   2. Aungier's impeller analysis charges distortion and wake mixing
%      losses to the impeller (5-36, 5-39, p. 84). Whether eta_I (6-9)
%      contains them is NOT stated. P. 114 says that lambda, the parasitic
%      work and the leakage were developed with that analysis, and only
%      that eta_I "has been correlated". An earlier version of this header
%      claimed it for eta_I as well; that was a misreading. 'mixedOut' may
%      therefore count a loss twice, or may be needed; no proof either way.
%   The default 'mixedOut' is retained (user decision, Sprint 1).

g = gas.gamma;  cp = gas.cp;  R = gas.R;  k = g/(g - 1);
A   = 2*pi*r2*b2geo;
Cm2 = outer.Cm2;  Cu2 = outer.Cu2;  T02 = outer.T02;  P02 = outer.P02;
p2  = outer.P2;   rho2 = outer.rho2;
tt.mode = lower(mode);
tt.A    = A;
tt.Q_in = rho2*Cm2*A/mdot;

switch tt.mode
    case 'legacy'
        tt.C2 = outer.C2;  tt.alpha2 = outer.alpha2;  tt.T2 = outer.T2;
        tt.P2 = p2;  tt.T02 = T02;  tt.P02 = P02;
        tt.Cm = Cm2;  tt.Cu = Cu2;  tt.rho = rho2;
    case 'massangmom'
        s = flowState('total', gas, mdot, T02, P02, A, Cu2);
        tt.C2 = s.C;  tt.alpha2 = atan2(s.Cu, s.Cm);  tt.T2 = s.T;
        tt.P2 = s.p;  tt.T02 = T02;  tt.P02 = P02;
        tt.Cm = s.Cm;  tt.Cu = s.Cu;  tt.rho = s.rho;
    case 'mixedout'
        lhs = p2*A + mdot*Cm2;                        % momentum flux in
        Tm  = @(x) T02 - (x.^2 + Cu2^2)/(2*cp);
        pm  = @(x) mdot./(A*x).*R.*Tm(x);             % p = rho R T, rho = mdot/(A Cm)
        F   = @(x) pm(x)*A + mdot*x - lhs;
        % Subsonic-meridional root. F falls as Cm_m rises from 0 until the
        % meridional Mach number reaches 1 (momentum-flux minimum), then
        % rises; the physical mixed-out state is the subsonic branch.
        xStar = fminbnd(@(x) F(x), 1e-6*Cm2, sqrt(2*cp*(T02 - Cu2^2/(2*cp)))*0.999999);
        if F(xStar) > 0
            error(['impellerTipTransition: no subsonic mixed-out state ' ...
                   '(impeller exit flow cannot expand to the full area).']);
        end
        xm = fzero(F, [1e-6*Cm2, xStar]);
        T  = Tm(xm);  p = pm(xm);  C = hypot(xm, Cu2);
        tt.C2 = C;  tt.alpha2 = atan2(Cu2, xm);  tt.T2 = T;
        tt.P2 = p;  tt.T02 = T02;  tt.P02 = p*(T02/T)^k;
        tt.Cm = xm;  tt.Cu = Cu2;  tt.rho = p/(R*T);
    otherwise
        error('impellerTipTransition: mode must be ''mixedOut'', ''massAngMom'' or ''legacy''.');
end
a = sqrt(g*R*tt.T2);
tt.M  = tt.C2/a;
tt.Mm = tt.Cm/a;
tt.Q_out = tt.rho*tt.Cm*A/mdot;
tt.dP0   = 1 - tt.P02/P02;                        % fractional total-pressure loss
end
