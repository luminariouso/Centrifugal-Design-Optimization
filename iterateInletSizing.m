function [r1h,r1s,r1m,r_span,beta1_span,mdot_calc,history,i1h,i1s,state] = iterateInletSizing( ...
        m_dot, T01, P01, alpha1_deg, alpha1p_bar_deg, i1_bar_deg, N_rpm, ...
        ZI, tB1, r1h, r1s0, r1m0, Nslice, varargin)
% ITERATEINLETSIZING  Impeller inlet sizing per Schiff/LURC thesis sec. 3.3.2,
% eqs. (3.54)-(3.59).  Converges on the INLET SHROUD RADIUS r1s.
%
% ======================== STRUCTURAL REWRITE =============================
% The previous implementation held r1s FIXED at its initial guess and
% iterated the blade thickness tB1 until the integrated mass flow matched
% m_dot. That is the wrong way round, and it could not converge:
%
%   Cm1 was computed from the UNBLOCKED annulus, Cm1 = m_dot/(rho1*A_ann),
%   and the mass flow was then integrated over the BLOCKED area. Summing the
%   increments, sum((rj^2-ri^2)*pi) = A_ann identically, so the whole march
%   collapsed to
%           mdot_calc = m_dot * (A_ann - A_blockage)/A_ann
%   which is STRICTLY LESS THAN m_dot for every tB1 > 0. The residual was
%   sign-definite: the loop took the "too little flow" branch on every single
%   iteration, ratcheted tB1 down monotonically, and pinned at the clamp
%   floor. Its ONLY root was tB1 = 0. Widening the clamp from 0.4x to 0.05x
%   did not improve the physics, it merely let tB1 slide further toward zero
%   (converged value 0.116 mm, i.e. a numerical artefact, not a blade).
%
% Per thesis sec. 3.3.2, tB1 is a SPECIFIED MECHANICAL INPUT ("the blade
% thickness must be chosen to give sufficient mechanical strength ... the
% blade thickness at inlet tB1 must be specified") and r1s is an OUTPUT
% ("the last radius determined will equal the shroud radius ... the
% calculations are repeated until the shroud radius has converged").
%
% Two changes make the problem well posed:
%
%  (a) Cm1 now comes from KINEMATICS, not continuity. The thesis specifies
%      the mean-radius relative flow angle alpha1'_bar as an INPUT (sec.
%      3.3.1) and states that "the absolute inlet velocity C1 can be
%      determined from the inlet flow angle, the specified mean radius
%      relative flow angle and the rotating speed". With U1m = omega*r1m:
%             Cm1 = omega*r1m / (tan(alpha1) - tan(alpha1'_bar))
%      Previously continuity was spent to obtain Cm1, leaving the system one
%      equation short -- which is exactly why tB1 had to be conscripted as a
%      fake degree of freedom.
%
%  (b) Eq. (3.58) fixes the mass flow PER INCREMENT, A_incr = m_dot/(N*rho1*
%      Cm1), and eq. (3.57) is solved for the "next" radius. Blockage now
%      pushes r_{i+1} further OUT to make room for the metal, instead of
%      subtracting flow from a fixed area. Continuity is therefore satisfied
%      term by term, identically, at every iteration including the first.
%      There is no mass-flow residual left to chase.
%
% The resulting fixed point has negative feedback -- r1m up => Cm1 up =>
% A_total = m_dot/(rho1*Cm1) down => r1s down => r1m down -- so it is
% contractive, and the residual (r1s_marched - r1s_guess) BRACKETS a root
% instead of being sign-definite.
%
% Consequently 'Adj', 'Clamp' and 'TolM' are GONE. There is nothing to clamp
% and no mass-flow tolerance to set.
% =========================================================================
%
% ============ DENSITY BASIS CORRECTION (a second, latent bug) ============
% This function previously received rho1 = P01/(R*T01), the STAGNATION
% density, justified in impellerDesign.m as "the SAME density basis used for
% phi". That conflates two different requirements:
%   * phi MUST use rho00 -- that is Aungier's definition and the work/head
%     correlations in aungierHead() are calibrated on it.
%   * the inlet area march MUST use the STATIC density at the inlet plane --
%     that is the density of the fluid actually crossing the plane.
% Per thesis sec. 3.3.2 ("the stagnation temperature is known together with
% the absolute velocity ... all thermodynamic properties can be determined
% at the inlet as well"), rho1 is now computed internally from the static
% state. At the JetCat P500 design point rho1_static ~ 1.02 vs rho00 = 1.148
% kg/m^3 -- a >12% error that fed straight into the sizing. Hence this
% function now takes T01/P01 rather than a density.
% =========================================================================
%
% Inputs
%   m_dot            target mass flow [kg/s]
%   T01, P01         inlet STAGNATION temperature [K] and pressure [Pa]
%   alpha1_deg       inlet ABSOLUTE flow angle rel. meridional (axial = 0)
%                    [deg]; the pre-whirl/IGV angle BEFORE the rotor.
%   alpha1p_bar_deg  SPECIFIED relative flow angle at the inlet MEAN radius
%                    [deg], given as a POSITIVE MAGNITUDE. Aungier suggests
%                    ~60 deg. This is the input that pins Cm1 and makes the
%                    sizing well posed -- see (a) above. Internally it is
%                    taken as negative, matching the sign convention
%                    alpha1'(r) = atan((Cu1 - omega*r)/Cm1) < 0 used
%                    throughout this file and endwallIncidence.m.
%   i1_bar_deg       mean incidence [deg] (e.g. 0 per Aungier's
%                    reasonable-first-estimate for impellers)
%   N_rpm            rotor speed [RPM]
%   ZI               number of blades
%   tB1              inlet blade thickness [m] -- FIXED MECHANICAL INPUT,
%                    no longer an iteration variable.
%   r1h              hub radius [m] -- fixed input
%   r1s0, r1m0       initial guesses for shroud and mean radius [m]
%   Nslice           number of EQUAL-AREA increments; must be EVEN, since
%                    eq. (3.59) takes r1m = r_span(Nslice/2 + 1)
%
% Optional name/value
%   'MaxIter'   (default 100)
%   'TolR'      radius convergence tolerance [m]            (default 1e-9)
%   'Relax'     under-relaxation on r1s/r1m updates          (default 0.7)
%               1.0 = undamped (converges, but oscillates through the root)
%   'r2'        tip radius [m]; if given, r1s >= r2 is flagged as
%               non-physical                                 (default NaN)
%   'gamma','R','cp'                            (default 1.4 / 287 / 1005)
%   'Verbose'   print iteration trace                        (default false)
%   'AngleLaw'  blade angle between hub and shroud used for the metal
%               blockage (docs/12, section 3):
%               'linear'     Schiff eq (3.54), p. 31; Aungier (1995) p. 4
%                            (default; the published calculation)
%               'generated'  EXPERIMENT, a derivation of this project: the
%                            angle a blade of straight lines really has,
%                            tan(beta) = [(1-f) tan(beta1h) + f q tan(beta1s)]
%                                        / [(1-f) + f q]
%               The hub and shroud angles come from eq (3.55) in both.
%   'SlopeRatio' q = (ds/dzeta)_shroud/(ds/dzeta)_hub at the leading edge,
%               from the generated geometry; used by 'generated' only
%
% Outputs
%   r1h,r1s,r1m   hub / shroud / mean inlet radii [m]  (r1s, r1m are RESULTS)
%   r_span        (Nslice+1)x1 marched radii [m]. NOTE: these are
%                 EQUAL-AREA increments per eq. (3.58), hence NON-UNIFORMLY
%                 spaced in r -- they are no longer a linspace. Consumers
%                 that assumed uniform spacing must use r_span itself.
%   beta1_span    (Nslice+1)x1 blade angles at those radii [rad], eq. (3.54)
%   mdot_calc     mass flow re-integrated over the converged march, as a
%                 VERIFICATION only. It equals m_dot to discretisation error
%                 by construction; it is not a convergence criterion.
%   history       iteration trace (it, r1s, r1m, Cm1, dr1s)
%   i1h,i1s       hub/shroud incidence [rad]
%   state         struct of the converged inlet flow state:
%                 Cm1, Cu1, C1, T1, P1, rho1, W1s, W1m, U1s, U1m,
%                 M1s_rel (shroud relative Mach), A1_ann, A1_eff
%                 -- exported so impellerOuterLoop.m can use a CONSISTENT
%                 Cm1/rho1 instead of recomputing them on stagnation density.

p = inputParser;
p.addParameter('MaxIter', 100);
p.addParameter('TolR',    1e-9);
p.addParameter('TaperRatio', 1.0);   % t_shroud/t_hub, Casey & Robinson eq (19.1)
p.addParameter('Relax',   0.7);
p.addParameter('r2',      NaN);
p.addParameter('gamma',   1.4);
p.addParameter('R',       287.0);
p.addParameter('cp',      1005.0);
p.addParameter('Verbose', false);
p.addParameter('AngleLaw', 'linear');
p.addParameter('SlopeRatio', 1);
p.parse(varargin{:});
MaxIter = p.Results.MaxIter;  TolR  = p.Results.TolR;
relax   = p.Results.Relax;    r2chk = p.Results.r2;
taperR = p.Results.TaperRatio;       % 1.0 = spanwise-uniform (thesis default)
if taperR <= 0 || taperR > 1
    error('iterateInletSizing: TaperRatio must be in (0,1] (got %g).', taperR);
end
gam     = p.Results.gamma;    Rgas  = p.Results.R;   cp = p.Results.cp;
chatty  = p.Results.Verbose;
ruled = strcmpi(p.Results.AngleLaw, 'generated');  q = p.Results.SlopeRatio;
if ~ruled && ~strcmpi(p.Results.AngleLaw, 'linear')
    error('iterateInletSizing: AngleLaw must be ''linear'' or ''generated''.');
end
if ruled && ~(isscalar(q) && isfinite(q) && q > 0)
    error('iterateInletSizing: SlopeRatio must be a positive number.');
end

deg   = pi/180;
omega = N_rpm*2*pi/60;

% ---- input validation ----------------------------------------------------
if mod(Nslice,2) ~= 0
    error(['iterateInletSizing: Nslice must be EVEN so that eq. (3.59), ' ...
           'r1m = r_span(Nslice/2+1), lands on an actual marched radius. Got %d.'], Nslice);
end
if tB1 <= 0
    error('iterateInletSizing: tB1 must be a positive specified blade thickness [m].');
end
if r1s0 <= r1h || r1m0 <= r1h
    error('iterateInletSizing: initial r1s0/r1m0 must exceed the hub radius r1h.');
end

alpha1_abs   = alpha1_deg*deg;
% Taken as a negative magnitude -- see the alpha1p_bar_deg doc above. This
% file has already been bitten twice by sign convention, so the input is
% normalised here rather than trusted.
alpha1p_bar  = -abs(alpha1p_bar_deg)*deg;
i1_bar       = i1_bar_deg*deg;

denomKin = tan(alpha1_abs) - tan(alpha1p_bar);
if denomKin <= 0
    error(['iterateInletSizing: pre-whirl alpha1 = %.2f deg is not less than the ' ...
           'specified mean relative flow angle %.2f deg; the velocity triangle ' ...
           'gives Cm1 <= 0. Reduce alpha1 or increase alpha1p_bar.'], ...
           alpha1_deg, alpha1p_bar/deg);
end

% ---- initialise ----------------------------------------------------------
r1s = r1s0;  r1m = r1m0;
history.it = []; history.r1s = []; history.r1m = []; history.Cm1 = []; history.dr1s = [];
converged = false;
dr1s = NaN;

for it = 1:MaxIter
    % --- 1) KINEMATICS: Cm1 from the specified mean relative flow angle ---
    % Thesis sec. 3.3.2: C1 from the inlet flow angle, the specified mean
    % radius relative flow angle, and the rotational speed.
    %   tan(alpha1)      = Cu1/Cm1
    %   tan(alpha1'_bar) = (Cu1 - omega*r1m)/Cm1
    Cm1 = omega*r1m/denomKin;
    Cu1 = Cm1*tan(alpha1_abs);
    C1  = hypot(Cm1, Cu1);

    % --- 2) STATIC state at the inlet plane -> rho1 (see density note) ----
    T1 = T01 - C1^2/(2*cp);
    if T1 <= 0
        error(['iterateInletSizing: inlet static temperature went non-positive ' ...
               '(C1 = %.1f m/s). The specified alpha1p_bar is driving Cm1 absurdly high.'], C1);
    end
    P1   = P01*(T1/T01)^(gam/(gam-1));
    rho1 = P1/(Rgas*T1);

    % --- 3) relative flow angles at the endwalls (velocity triangle) ------
    alpha1p_h = atan((Cu1 - omega*r1h)/Cm1);
    alpha1p_s = atan((Cu1 - omega*r1s)/Cm1);

    % Self-check: by construction of Cm1 in step 1, the relative angle
    % evaluated at r1m MUST reproduce the specified alpha1p_bar exactly.
    % Guards the step-1 algebra against future edits.
    if abs(atan((Cu1 - omega*r1m)/Cm1) - alpha1p_bar) > 1e-10
        error('iterateInletSizing: Cm1 kinematics inconsistent with alpha1p_bar.');
    end

    % --- 4) eq (3.55) incidence constraint -> endwall blade angles --------
    [i1h,i1s,beta1h,beta1s] = endwallIncidence(alpha1p_h,alpha1p_s,alpha1p_bar, ...
                                               i1_bar,r1h,r1s,r1m);

    % --- 5) eq (3.58): equal area increments straight from continuity -----
    A_incr = m_dot/(Nslice*rho1*Cm1);

    % --- 6) eq (3.57) march: r1h outward, Nslice times --------------------
    % NOTE ON beta INSIDE THE MARCH: eqs. (3.56)/(3.57) as printed evaluate
    % the blockage with beta1,i at the increment's LOWER radius r_i (fig
    % 3.7), so that is what is used here -- no inner iteration, per ch. 3.
    % (Appendix C, fig C.3, does add an inner loop to converge the mean
    % blade angle of each increment; that refinement belongs to the passage
    % area calculation, not the ch. 3 inlet march, and is not applied here.
    % Its absence shows up as the small residual in mdot_calc below.)
    % The linear-beta fraction is normalised on the CURRENT r1s guess, so
    % during transients the march can run past that guess and the fraction
    % would exceed 1, EXTRAPOLATING beta beyond the shroud blade angle. That
    % is unphysical (beta1s is the shroud value by definition) and, with the
    % corrected steep inducer angles, drove cos(beta)->0 and blew the
    % blockage term up. The fraction is therefore clamped to [0,1]. At
    % convergence r_span(end) == r1s exactly, so the clamp is inactive and
    % the converged result is unaffected -- it only tames the transient.
    r_span = zeros(Nslice+1,1);
    r_span(1) = r1h;
    for i = 1:Nslice
        frac   = min(max((r_span(i) - r1h)/(r1s - r1h), 0), 1);
        beta_i = frac*(beta1s - beta1h) + beta1h;
        if ruled, beta_i = ruledAngle(frac, beta1h, beta1s, q); end
        if abs(beta_i) > 85*deg
            error(['iterateInletSizing: blade angle reached %.1f deg during the ' ...
                   'march (increment %d). The blockage term ZI*t/cos(beta) is ' ...
                   'diverging -- check N_rpm, alpha1p_bar and ZI.'], beta_i/deg, i);
        end
        % Local blade thickness at this radial station. In the inducer the
        % span coordinate IS radius, so Casey & Robinson eq (19.1),
        % t = t_h + A(r - r_h), reduces exactly to a linear interpolation on
        % the span fraction. TaperRatio = 1 recovers the thesis's
        % spanwise-uniform tB1 identically.
        t_i  = tB1*(1 + (taperR - 1)*frac);
        k    = ZI*t_i/cos(beta_i);
        disc = (k/(2*pi))^2 - k*r_span(i)/pi + A_incr/pi + r_span(i)^2;
        if disc < 0
            error(['iterateInletSizing: eq (3.57) discriminant negative at increment ' ...
                   '%d. Blade blockage (ZI=%d, tB1=%.4g mm) exceeds the available ' ...
                   'area increment -- reduce ZI or tB1, or raise Nslice.'], i, ZI, tB1*1000);
        end
        r_span(i+1) = k/(2*pi) + sqrt(disc);
    end

    % --- 7) eq (3.59): shroud is the last radius, mean is the middle one --
    r1s_new = r_span(end);
    r1m_new = r_span(Nslice/2 + 1);

    dr1s = r1s_new - r1s;
    dr1m = r1m_new - r1m;

    history.it(end+1)   = it;
    history.r1s(end+1)  = r1s_new;
    history.r1m(end+1)  = r1m_new;
    history.Cm1(end+1)  = Cm1;
    history.dr1s(end+1) = dr1s;

    if chatty
        fprintf(['it=%03d  r1s: %7.4f -> %7.4f mm  r1m: %7.4f -> %7.4f mm  ' ...
                 'Cm1=%7.2f  rho1=%.4f  dr1s=%+.3e\n'], it, r1s*1000, r1s_new*1000, ...
                 r1m*1000, r1m_new*1000, Cm1, rho1, dr1s);
    end

    % Convergence is tested on the RAW residual, before relaxation.
    if max(abs([dr1s, dr1m])) < TolR
        r1s = r1s_new;  r1m = r1m_new;
        converged = true;
        break;
    end

    r1s = r1s + relax*dr1s;
    r1m = r1m + relax*dr1m;

    if r1s <= r1h
        error('iterateInletSizing: shroud radius collapsed to/below the hub during iteration.');
    end
end

% ---- final consistent pass on the converged radii ------------------------
Cm1 = omega*r1m/denomKin;
Cu1 = Cm1*tan(alpha1_abs);
C1  = hypot(Cm1, Cu1);
T1  = T01 - C1^2/(2*cp);
P1  = P01*(T1/T01)^(gam/(gam-1));
rho1 = P1/(Rgas*T1);
alpha1p_h = atan((Cu1 - omega*r1h)/Cm1);
alpha1p_s = atan((Cu1 - omega*r1s)/Cm1);
[i1h,i1s,beta1h,beta1s] = endwallIncidence(alpha1p_h,alpha1p_s,alpha1p_bar, ...
                                           i1_bar,r1h,r1s,r1m);
beta1_span = (r_span - r1h)/(r1s - r1h)*(beta1s - beta1h) + beta1h;   % eq (3.54)
if ruled, beta1_span = ruledAngle((r_span - r1h)/(r1s - r1h), beta1h, beta1s, q); end

% ---- VERIFICATION ONLY: re-integrate the mass flow -----------------------
% Continuity is satisfied by construction (eq 3.58), so this is a check on
% the discretisation, NOT a convergence criterion. It is integrated with the
% MEAN blade angle of each increment (eq 4.54 form), whereas the march used
% beta at the lower radius per eq (3.57); the difference is the O(1/Nslice)
% discretisation error and shrinks as Nslice rises.
mdot_calc = 0.0;
for i = 1:Nslice
    beta_bar = 0.5*(beta1_span(i) + beta1_span(i+1));
    f_lo = min(max((r_span(i)  -r1h)/(r1s-r1h),0),1);
    f_hi = min(max((r_span(i+1)-r1h)/(r1s-r1h),0),1);
    t_bar = tB1*(1 + (taperR - 1)*0.5*(f_lo + f_hi));   % eq (19.1), mean
    A_i = (r_span(i+1)^2 - r_span(i)^2)*pi ...
          - (ZI*t_bar/cos(beta_bar))*(r_span(i+1) - r_span(i));
    mdot_calc = mdot_calc + rho1*Cm1*A_i;
end

% ---- converged inlet flow state (exported for the outer loop) ------------
U1s = omega*r1s;  U1m = omega*r1m;
W1s = hypot(Cm1, Cu1 - U1s);
W1m = hypot(Cm1, Cu1 - U1m);
state.Cm1 = Cm1;   state.Cu1 = Cu1;   state.C1 = C1;
state.T1  = T1;    state.P1  = P1;    state.rho1 = rho1;
state.U1s = U1s;   state.U1m = U1m;
state.W1s = W1s;   state.W1m = W1m;
state.M1s_rel   = W1s/sqrt(gam*Rgas*T1);
state.A1_ann    = pi*(r1s^2 - r1h^2);
state.A1_eff    = m_dot/(rho1*Cm1);
state.alpha1p_h = alpha1p_h;
state.alpha1p_s = alpha1p_s;
state.alpha1p_bar = alpha1p_bar;
state.converged = converged;

% ---- honest reporting ----------------------------------------------------
if ~converged
    fprintf(['\nWARNING (iterateInletSizing): shroud radius did NOT converge to ' ...
             'TolR=%.3g m\nin %d iterations. Last |dr1s| = %.3e m. Try a larger ' ...
             '''MaxIter'' or a smaller ''Relax''.\n'], TolR, MaxIter, abs(dr1s));
end
if ~isnan(r2chk) && r1s >= r2chk
    fprintf(['\nWARNING (iterateInletSizing): converged r1s = %.4f m exceeds the tip ' ...
             'radius r2 = %.4f m\n(r1s/r2 = %.3f), which is not a physical impeller. ' ...
             'The specified\nalpha1p_bar = %.1f deg is too large for this duty, or ' ...
             'r2/N are mismatched to m_dot.\n'], r1s, r2chk, r1s/r2chk, abs(alpha1p_bar_deg));
elseif ~isnan(r2chk) && r1s/r2chk > 0.75
    fprintf(['\nNOTE (iterateInletSizing): r1s/r2 = %.3f is high (typical inducer ' ...
             'designs\nsit near 0.5-0.65). Consider a smaller alpha1p_bar.\n'], r1s/r2chk);
end
if state.M1s_rel > 1.0
    fprintf(['\nNOTE (iterateInletSizing): shroud relative Mach number M1s_rel = %.3f ' ...
             '> 1.\nInducer is transonic; the thesis ch.4 procedure optimises r1s to ' ...
             'minimise\nthis quantity, which the ch.3 procedure implemented here does ' ...
             'not.\n'], state.M1s_rel);
end

end

% ======================================================================
function b = ruledAngle(f, bh, bs, q)
% Leading-edge angle of a blade made of straight lines (leadingEdgeIncidence.m
% derives it). f span fraction; angles in rad from meridional.
b = atan(((1 - f).*tan(bh) + f.*q.*tan(bs))./((1 - f) + f.*q));
end
