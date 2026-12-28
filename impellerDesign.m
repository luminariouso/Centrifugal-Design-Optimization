function design = impellerDesign(m_dot, T0_1, P0_1, alpha1_deg, N_rpm, r2, r1h, varargin)
% IMPELLERDESIGN  Preliminary impeller INLET sizing, wiring together
% endwallIncidence.m and iterateInletSizing.m.
%
% Implements the inlet-sizing branch of the Schiff/LURC preliminary design
% procedure (thesis fig. 3.5, eqs. 3.54-3.59): given the mean-line duty
% (mass flow, inlet stagnation state, pre-whirl, speed and a fixed hub
% radius r1h), it SOLVES FOR the inducer shroud radius r1s, the mean radius
% r1m, and the hub-to-shroud blade angle distribution beta1(r).
%
% ========================= SIGNATURE CHANGE ==============================
% This function previously took `rho1` as its second argument and passed it
% through to iterateInletSizing. It now takes the inlet STAGNATION state
% (T0_1, P0_1) instead, and the static inlet density is computed internally
% by iterateInletSizing from the converged velocity triangle.
%
% Reason: the old header justified passing the stagnation density as "the
% SAME density basis used for phi ... so that the inlet sizing here is
% consistent with the mean-line work/head correlations". That conflated two
% genuinely different requirements. phi MUST use rho00 (Aungier's
% definition; aungierHead() is calibrated on it), but the inlet area march
% MUST use the STATIC density at the inlet plane, since that is the density
% of the fluid actually crossing it. Using rho00 for the march overstated
% the density by >12% at the JetCat P500 point, straight into r1s.
%
% Also GONE: the 'Adj' option and the associated CAVEAT paragraph. In the
% old 'blockage' mode r1s was held fixed and blade thickness was tuned to
% match mass flow, so design.r1s just echoed the initial guess -- the header
% admitted as much. That mode could not converge in principle (see the
% STRUCTURAL REWRITE note in iterateInletSizing.m). r1s is now a genuine
% result of eqs. (3.57)/(3.58), and tB1 is a fixed mechanical input.
% =========================================================================
%
% The outer blade-number / backsweep loop of thesis fig. 3.5 is implemented
% SEPARATELY in impellerOuterLoop.m; Meanline_V4.m calls this function first
% for the inlet, then impellerOuterLoop, then re-runs this function at the
% converged blade count. NOTE that unlike before, ZI now genuinely moves the
% answer: it enters the blockage term of eq. (3.57), so r1s, r1m and the
% blade angles all shift between the two passes.
%
% Required inputs
%   m_dot       mass flow rate [kg/s]
%   T0_1, P0_1  inlet STAGNATION temperature [K] and pressure [Pa]
%   alpha1_deg  inlet absolute (pre-whirl / IGV) flow angle [deg], 0 = axial
%   N_rpm       rotational speed [RPM]
%   r2          impeller tip radius [m] -- used to scale default guesses and
%               to sanity-check r1s/r2
%   r1h         impeller inlet hub radius [m] -- fixed input
%
% Optional name/value pairs
%   'ZI'              number of blades                        (default 15)
%   'tB1'             inlet blade thickness [m] -- a MECHANICAL input, now
%                     fixed rather than solved      (default 0.02*r2 = 1.27
%                     mm at r2 = 63.5 mm; override with the real value)
%   'alpha1p_bar_deg' SPECIFIED relative flow angle at the inlet mean radius
%                     [deg, positive magnitude]. This is a thesis sec. 3.3.1
%                     INPUT and is what makes the sizing well posed -- see
%                     iterateInletSizing.m note (a). Aungier suggests ~60.
%                                                              (default 60)
%   'i1_bar_deg'      mean inlet incidence [deg]                (default 0,
%                     per Aungier's reasonable-first-estimate for impellers)
%   'r1s0'            initial shroud radius GUESS [m]     (default 0.55*r2).
%                     Only a starting point now; the converged r1s does not
%                     depend on it.
%   'r1m0'            initial mean radius guess [m]    (default 0.5*(r1h+r1s0))
%   'Nslice'          number of equal-area increments, must be EVEN
%                                                              (default 40)
%   'Relax'           under-relaxation on the r1s/r1m update  (default 0.7)
%   'Verbose'         print iteration trace                 (default false)
%
% Output "design" struct fields:
%   r1h, r1s, r1m       hub (input) / shroud (RESULT) / mean (RESULT) radii [m]
%   r_span              marched radii [m] -- EQUAL-AREA, non-uniformly spaced
%   beta1_span          blade angle at each radius [rad]
%   beta1h, beta1s      hub/shroud blade angles [rad]
%   i1h, i1s            hub/shroud incidence [rad]
%   ZI, tB1             blade count / blade thickness used (both inputs now)
%   mdot_calc           mass flow re-integrated over the march -- a
%                       VERIFICATION of the discretisation, not a residual
%   state               converged inlet flow state (Cm1, rho1, W1s, M1s_rel,
%                       ...) -- pass this to impellerOuterLoop so it uses a
%                       consistent inlet velocity instead of recomputing one
%   history             iteration trace from iterateInletSizing

p = inputParser;
p.addParameter('ZI', 15);
p.addParameter('tB1', 0.02*r2);
p.addParameter('alpha1p_bar_deg', 60);
p.addParameter('i1_bar_deg', 0);
p.addParameter('r1s0', 0.55*r2);
p.addParameter('r1m0', NaN);
p.addParameter('Nslice', 40);
p.addParameter('TaperRatio', 1.0);   % t_shroud/t_hub, forwarded to the eq (3.56) march
p.addParameter('Relax', 0.7);
p.addParameter('Verbose', false);
p.addParameter('AngleLaw', 'linear');   % see iterateInletSizing; 'generated' is an experiment
p.addParameter('SlopeRatio', 1);
p.parse(varargin{:});

ZI          = p.Results.ZI;
tB1         = p.Results.tB1;
a1p_bar_deg = p.Results.alpha1p_bar_deg;
i1_bar_deg  = p.Results.i1_bar_deg;
r1s0        = p.Results.r1s0;
r1m0        = p.Results.r1m0;
Nslice      = p.Results.Nslice;
relax       = p.Results.Relax;
taperR      = p.Results.TaperRatio;
chatty      = p.Results.Verbose;

if isnan(r1m0), r1m0 = 0.5*(r1h + r1s0); end

if r1s0 <= r1h
    error(['impellerDesign: initial shroud guess r1s0 (%.4g m) must exceed hub ' ...
           'radius r1h (%.4g m).'], r1s0, r1h);
end

[r1h_out, r1s, r1m, r_span, beta1_span, mdot_calc, history, i1h, i1s, state] = ...
    iterateInletSizing(m_dot, T0_1, P0_1, alpha1_deg, a1p_bar_deg, i1_bar_deg, ...
                       N_rpm, ZI, tB1, r1h, r1s0, r1m0, Nslice, ...
                       'Relax', relax, 'r2', r2, 'TaperRatio', taperR, ...
                       'AngleLaw', p.Results.AngleLaw, 'SlopeRatio', p.Results.SlopeRatio, ...
                       'Verbose', chatty);

% Hub/shroud blade angles come from the endpoints of the converged span, so
% they are guaranteed consistent with the march rather than a separate,
% potentially-stale re-evaluation. i1h/i1s are forwarded directly from
% iterateInletSizing (computed there against the correct radius-dependent
% relative flow angle alpha1'(r) via the velocity triangle) rather than
% re-derived here against a single uniform absolute angle, which would
% silently reproduce the alpha1'(r) = alpha1 bug fixed earlier.
design.r1h        = r1h_out;
design.r1s        = r1s;
design.r1m        = r1m;
design.r_span     = r_span;
design.beta1_span = beta1_span;
design.beta1h     = beta1_span(1);
design.beta1s     = beta1_span(end);
design.i1h        = i1h;
design.i1s        = i1s;
design.ZI         = ZI;
design.tB1        = tB1;
design.taperRatio = taperR;
design.mdot_calc  = mdot_calc;
design.state      = state;
design.history    = history;
design.angleLaw   = lower(p.Results.AngleLaw);

if chatty
    fprintf(['impellerDesign: converged r1h=%.5f r1s=%.5f r1m=%.5f m in %d iters; ' ...
             'mdot check %.5f kg/s (target %.5f)\n'], design.r1h, design.r1s, ...
             design.r1m, numel(history.it), design.mdot_calc, m_dot);
end

end
