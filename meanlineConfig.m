function cfg = meanlineConfig(mode, varargin)
% MEANLINECONFIG  Build a complete, frozen input configuration.
%
% No prompts, no printing, no solving. Everything the pipeline needs is
% assembled here so that meanlineSolve() is a pure function of cfg -- which
% is what makes parameter sweeps, regression tests and batch validation
% possible without editing the driver.
%
% Usage
%   cfg = meanlineConfig(1, 'model', 'jetcat')          % built-in case
%   cfg = meanlineConfig(2, 'm_dot',0.9, 'PR',3.6, ...) % explicit inputs
%   cfg = meanlineConfig(3, 'm_dot',0.9, 'PR',3.6, ...) % PR-target solve
%   cfg = meanlineConfig(1, 'model','jetcat', 'opts.outer.BLmax', 0.85)
%
% MODES
%   1  Built-in validation case. 'model' is 'jetcat' (default) or 'nasa'.
%   2  Explicit duty and geometry: r2 and N are GIVEN.
%   3  PR-target design point: r2 and N are SOLVED by designPoint.m to
%      meet PR_target at maximum polytropic efficiency, subject to the
%      constraints in opts.designPoint. This is the mode in which PR is
%      genuinely a target rather than an input that has nowhere to go.
%
% OVERRIDES
%   Any top-level cfg field may be overridden by name. Nested option fields
%   use dotted names, e.g. 'opts.diffuser.k', 0.015. This is the hook the
%   sensitivity study uses -- every knob that governs the result is
%   reachable from here without touching a module.
%
% The returned cfg is validated (see validateConfig below) so that a bad
% input fails here with a clear message rather than deep inside a loop.
%
% UNITS     SI, except names ending in _deg and N [rpm].
% NUMERICS (mode 3 only)
%   trimStagePR: secant on ln(PR_stage/PR_target) against N at fixed r2.
%   Start: designPoint's N and one step from ln(PR) ~ N^2. Tolerance
%   matchTol = 1e-4 relative, at most matchMaxIter = 12 steps, each limited
%   to a factor 0.5 to 1.5. The logarithm makes the response nearly linear.
%   On failure trim.converged = false, a warning, and the gate rejects the
%   design. The integer blade count makes PR(N) piecewise smooth; the
%   secant tolerates the small steps.
% EMPIRICAL CONSTANTS. Every default below is sourced in docs/02 or listed
%   there as an engineering assumption.

if nargin < 1 || isempty(mode), mode = 1; end

% MATLAB string scalars ("N", "vaned") are converted to char vectors once,
% here, so getOpt and applyOverrides see one type. Before 2026-12-20 getOpt
% tested ischar() only, so a string key such as "N" was silently ignored
% and the model default used instead (external review ER-18).
varargin = stringsToChars(varargin);

% ---------------- gas ----------------
cfg.mode = mode;
cfg.gas  = gasProperties('air');

% ---------------- expert knobs, with the modules' own defaults ----------
% These previously lived as hardcoded inputParser defaults inside each
% module, invisible to any caller. Values here are unchanged from those
% defaults, so behaviour is identical until something is overridden.
cfg.opts.inlet.ZI_guess         = 15;
cfg.opts.inlet.tB1              = NaN;      % NaN -> 0.02*r2, module default
cfg.opts.inlet.alpha1p_bar_deg  = 60;
cfg.opts.inlet.i1_bar_deg       = 0;
cfg.opts.inlet.i1_basis         = '';       % where a manual incidence came from, in words. Text such
                                            % as 'D7 bound, frozen target' makes the design
                                            % exploratory (kept out of the ordinary ranking).
                                            % 'independent' declares that it was not taken from the
                                            % D7 hypothesis (meanlineSolve).
cfg.opts.inlet.r1s0_r2          = 0.55;
cfg.opts.inlet.Nslice           = 40;
cfg.opts.inlet.Relax            = 0.7;

cfg.opts.outer.BLmax            = 0.9;
cfg.opts.outer.LBratio          = 1.0;      % L_B/r2: starting value only, unless camberLength = 'fixedRatio'
cfg.opts.outer.Z0               = 15;
cfg.opts.outer.beta2_0_deg      = -30;
cfg.opts.outer.MaxIter          = 60;
cfg.opts.outer.TolZ             = 1e-4;
cfg.opts.outer.Zforce           = NaN;      % integer: solve at exactly this count
cfg.opts.outer.LBmaxPass        = 40;       % passes of the blade-length loop per blade count (D2)
cfg.opts.outer.LBrelax          = 1;        % starting relaxation of that loop; 1 = plain substitution

cfg.opts.geom.Krake             = 'auto';
cfg.opts.geom.ShroudMethod      = 'spline';
cfg.opts.geom.tB1               = NaN;      % NaN -> inherit inlet tB1
cfg.opts.geom.tB2               = NaN;      % NaN -> 2*tB1
cfg.opts.geom.Npts              = 101;
% Blade thickness law -- see bladeThickness.m for sources and the scope
% warning on 'naca66'. Default 'schiff' reproduces the thesis law exactly;
% 'tapered' is the recommended law for new work (Casey & Robinson eq 19.1
% spanwise taper + elliptical LE blend).
cfg.opts.geom.ThicknessLaw      = 'schiff';
cfg.opts.geom.TaperRatio        = 0.40;    % t_shroud/t_hub ('tapered')
cfg.opts.geom.thickness_basis   = '';      % where the blade thickness comes from, in words (report and CSV only)
cfg.opts.geom.LEfrac            = 0.10;
cfg.opts.geom.TEfrac            = 0;       % 0 disables the TE blend
cfg.opts.geom.Nchi              = 40;      % steps along a quasi-normal, Schiff (3.61), (C.8)

cfg.opts.diffuser.r3_r2         = 1.10;
cfg.opts.diffuser.b3_b2         = 0.90;
cfg.opts.diffuser.r5_r2         = 1.80;
cfg.opts.diffuser.b5_b3         = 1.00;
cfg.opts.diffuser.k             = 0.010;
cfg.opts.diffuser.Nstep         = 400;

cfg.opts.designPoint.r2max      = Inf;
cfg.opts.designPoint.Nmax       = Inf;
cfg.opts.designPoint.M1s_max    = Inf;
cfg.opts.designPoint.deHaller_min = 0;
cfg.opts.designPoint.phiRange   = [0.04 0.18];
cfg.opts.designPoint.Nphi       = 15;
cfg.opts.designPoint.optimizeInlet = true;
% Throat choke constraint for mode 3 (see impellerThroat.m):
%   'off'       no throat check during the search (default; fast)
%   'geometric' design flow must pass the geometric throat,
%               mdot_choke > mdot  (Casey & Robinson eqs 11.30-11.33)
%   'aungier'   contracted throat must clear Aungier's choking-loss onset,
%               Cr*A_th/A* >= 1.1  (Aungier eqs 5-31, 5-32)
% Any setting other than 'off' runs a full solve per candidate point.
cfg.opts.designPoint.chokeCheck = 'off';

% ---- vaned diffuser + radial-to-axial exit system (diffuserType 'vaned') ----
% See exitSystem.m / vanedDiffuser.m / radialAxialBend.m / deswirlCascade.m
cfg.opts.vaned.r3_r2        = NaN;        % NaN -> Aungier (6-25)
cfg.opts.vaned.i3_deg       = -0.5;       % Aungier sec 6.3 preliminary value
cfg.opts.vaned.i3max_deg    = 4.0;        % raise i3 up to this for choke margin
cfg.opts.vaned.CrMin        = 1.1;        % Cr*A_th/A* target, Aungier (5-32) onset
cfg.opts.vaned.Z            = NaN;        % NaN -> Aungier sec 6.7 rule
cfg.opts.vaned.twoThetaGrid = 10.5:-0.5:7;   % Aungier sec 6.7 scan [deg]
cfg.opts.vaned.ARgrid       = 2.4:-0.1:1.4;  % Aungier sec 6.7 scan
cfg.opts.vaned.Lmax         = 1/3;        % Aungier (9-12)
cfg.opts.vaned.selection    = 'maxP0';    % 'maxP0' | 'aungierFirst' (sec 6.7 literal)
cfg.opts.vaned.K3           = 1;          % camberline loading parameters
cfg.opts.vaned.K4           = 1;          % (9-24); 1 = cot(beta) linear in r
cfg.opts.vaned.tLE          = NaN;        % [m] NaN -> 0.01*r2
cfg.opts.vaned.tMax         = NaN;        % [m] NaN -> 0.02*r2
cfg.opts.vaned.Npts         = 41;
cfg.opts.vaned.debug        = false;
cfg.opts.exit.axial         = true;       % add 90 deg bend + deswirl vanes
cfg.opts.exit.b5_b4         = 1.0;        % bend exit / inlet width
cfg.opts.exit.Rch           = NaN;        % [m] NaN -> (b4 + b5)/2, Aungier (6-30)
cfg.opts.exit.fillToCasing  = true;       % vaneless passage r4 -> bend (Aungier 6.7)
cfg.opts.casing.rmax        = NaN;        % [m] max gas-path radius (engine casing)
cfg.opts.deswirl.alpha6_deg = 15;         % exit swirl, C&R 13.8
cfg.opts.deswirl.DF         = 0.45;       % Lieblein design value, C&R 7.5.10
cfg.opts.deswirl.aspect     = 1.0;        % h/c
cfg.opts.deswirl.AR         = 1.0;        % exit/inlet annulus height
cfg.opts.deswirl.CDp        = 0.018;      % profile drag, Saravanamuttoo Fig 5.29
cfg.opts.deswirl.sigmaMin   = 0.5;
cfg.opts.deswirl.sigmaMax   = 4.0;
cfg.opts.deswirl.rows       = 'auto';     % 1, 2 or 'auto' (C&R 13.8 double row)
cfg.opts.deswirl.M6max      = 0.25;       % combustor inlet, C&R 1.5.1
cfg.opts.deswirl.swirlMax   = 20;         % [deg] combustor inlet, C&R 1.5.1

% Stage-PR trim for mode 3. designPoint places (r2, N) with Aungier's STAGE
% efficiency correlation; the analysed stage (impeller eta_I + vaneless
% diffuser march) then delivers a somewhat different PR. With matchStagePR
% the speed N is trimmed at FIXED r2 (r2 is the packaging constraint) until
% the analysed diffuser-exit PR equals PR_target. Secant on ln(PR).
cfg.opts.designPoint.matchStagePR = true;
cfg.opts.designPoint.matchTol     = 1e-4;  % relative PR error
cfg.opts.designPoint.matchMaxIter = 12;

% Loss bookkeeping (see impellerOuterLoop note 3 and polytropic.m)
%   impellerHead  'etaI'  impeller tip from Aungier eq (6-9): eta_I on blade
%                         work, parasitic work as heat only (default)
%                 'stage' OLD: stage target mu_p applied at the impeller tip
%   headRelation  'polytropic'  P0x/P01 = tau^(eta_p*g/(g-1))   (default)
%                 'thesis'      Schiff eq (3.17) as printed (old)
% 'stage' + 'thesis' reproduce the pre-2026-11-24 package numbers.
cfg.opts.loss.impellerHead      = 'etaI';
cfg.opts.loss.headRelation      = 'polytropic';
% Stage efficiency TARGET (large machine), see stageTargetEta.m:
%   'aungier'        eqs (6-1)/(6-2), phi only (default, as before)
%   'caseyRobinson'  C&R eq (10.55), phi and Mu2 -- recommended when
%                    Mu2 > 1 or when splitting PR with an axial stage
cfg.opts.loss.stageTarget       = 'aungier';

% Size, Reynolds, roughness and clearance corrections (sizeCorrection.m,
% C&R eqs 8.57, 10.23-10.24, 10.36-10.37). Reference machine = the same
% duty scaled to Dref with clearance epsRef, same absolute roughness.
cfg.opts.corr.enabled           = true;
cfg.opts.corr.Ra                = 1.6e-6;   % [m] CLA roughness; C&R: ks = Ra
cfg.opts.corr.clearance         = 0.2e-3;   % [m] tip gap; micro GT typical
                                            % 0.15-0.2 mm (Czarnecki & Olsen 2018)
cfg.opts.corr.Dref              = 0.30;     % [m] correlation reference size
cfg.opts.corr.epsRef            = 0.4e-3;   % [m] C&R 11.3.1: 0.3-0.5 mm, D2>200 mm
cfg.opts.corr.Kcl               = -0.3;     % C&R eq 8.57 exchange rate
cfg.opts.corr.dEta              = 0;        % calibration offset on eta_p,imp

% Blade work input. 'correlation' = Aungier I_B(phi) (default);
% 'specified' = I_B given here, backsweep solved to deliver it. Use it to
% calibrate against an engine whose wheel absorbs a different work.
cfg.opts.work.mode              = 'correlation';
cfg.opts.work.I_B               = NaN;

% Impeller throat and choke margin (impellerThroat.m)
cfg.opts.throat.enabled         = true;
cfg.opts.throat.Nlayers         = 21;      % span layers for the throat area
cfg.opts.throat.ZetaMax         = 0.6;     % throat search window on the blade

cfg.opts.export.dir             = 'CAD_export';
cfg.opts.export.writeCSV        = true;
cfg.opts.export.writeBladeGen   = true;
cfg.opts.export.name            = 'impeller';
cfg.opts.export.writeSurfaces   = true;    % pressure/suction surfaces
cfg.opts.export.Nlayers         = 5;       % spanwise layers: surfaces CSV and BladeGen file
cfg.opts.export.trailingEdge    = 'normal';  % 'constantRadius' adds files with both flanks cut at r2 (docs/16); analysis unchanged
cfg.opts.export.sections        = 'spanFraction';  % 'revolution': same cut flanks, profiles on surfaces of revolution, common r and z of both edge points (docs/16)

cfg.opts.verbose                = false;

% ---------------- Sprint 1 corrections and their compatibility switches --
% Each correction made on 2026-12-20 (external review ER-xx) has a switch
% here. 'legacy' reproduces the 5 Dec package bit-for-bit, so runTests can
% prove that each correction is the only thing that moved its numbers.
% New work should leave all of them at their defaults.
%   shroudSpline  'corrected' end-slope term of M2 over (X3 - X1)  (ER-17)
%                 'legacy'    over (X3 - X2): slope jump at the knot
%   bladeCount    'integer'   ZI = ceil(Z) from BL <= BLmax, inlet and
%                             outer loop re-converged at that count (ER-05)
%                 'legacy'    continuous Z in the outer loop, inlet only
%                             re-run at round(Z)
%   selector      'consistent' mode-3 candidates evaluated with the same
%                             inlet/outer settings as the final solve,
%                             optimised inlet angle carried over (ER-04)
%                 'legacy'    designPoint's own fixed settings
cfg.opts.compat.shroudSpline    = 'corrected';
cfg.opts.compat.bladeCount      = 'integer';
cfg.opts.compat.selector        = 'consistent';
%   diffuserInlet state handed from the impeller tip to the diffuser on
%                 its geometric area 2*pi*r2*b2geo (ER-08, REQ-033); see
%                 impellerTipTransition.m:
%                 'mixedOut'   mass + angular momentum + energy + meridional
%                              momentum (Johnston & Dean 1966 sudden-
%                              expansion mixing; the loss is charged here)
%                 'massAngMom' mass + angular momentum + energy, P0 held
%                              (Aungier sec 9.4 rule, as at the vane LE)
%                 'legacy'     blocked core passed unchanged (Q ~ 1.24)
cfg.opts.compat.diffuserInlet   = 'mixedOut';

% ---------------- source formulations (decisions D1-D4, D7) --------------
% D1 to D4 together are the DEFAULT since the migration of docs/13: the
% second value of each line, the form of the cited source. The first value
% is the legacy form, the default up to commit dab6c51; all five together
% reproduce testReference.mat. Name them with verification/sourceOptions.m,
% 'legacy' or 'thesis'. docs/11 has equations, pages and results.
%   shroudStations 'rotatedX'  | 'arcLength'   equal meridional fractions,
%                  Schiff App. B, p. 131                          (D1, F1)
%   midArea        'gross'     | 'net'         local blade metal removed at
%                  mid passage, Schiff (3.61), p. 34              (D1, F6)
%   exitW2         'alongBlade'| 'triangle'    W2 from the tip velocity
%                  triangle, Schiff fig 3.5, p. 29                (D3, F3)
%   camberLength   'fixedRatio'| 'geometry'    L_B of the generated blade,
%                  Schiff App. C, p. 135-140; the blade count is then
%                  searched over independently converged integers  (D2, F2)
%   tipDistortion  'area'      | 'work'        lambda in the work equation,
%                  Aungier (1995) eq (17), p. 5                   (D4, F4)
%   incidenceLimit 'off' (default) | 'meridionalHypothesis'  HYPOTHESIS, not a
%                  published relation: Aungier (1995) eq (12) read with the
%                  meridional velocity. The printed form is always evaluated
%                  and reported (design.checks.incidenceLimit).   (D7, F7)
cfg.opts.source.shroudStations  = 'arcLength';
cfg.opts.source.midArea         = 'net';
cfg.opts.source.exitW2          = 'triangle';
cfg.opts.source.camberLength    = 'geometry';
cfg.opts.source.tipDistortion   = 'work';
cfg.opts.source.incidenceLimit  = 'off';

% ---------------- inlet experiment (docs/12, section 3) -----------------
% Derivations of this project, NOT published methods, off by default. A
% design that uses them is exploratory and never in the ordinary ranking. They need
% opts.source.camberLength = 'geometry' (the geometry is in the loop).
%   inletAngleLaw   'linear' (Schiff 3.54) | 'generated': size the inlet with
%                   the angles the straight-line blade really has, so that
%                   continuity and the equal-area mean radius hold for it
%   generatedTarget 'off' | 'prescribed' | 'D7bound': solve the requested
%                   incidence so that the GENERATED mean incidence equals
%                     prescribed  generatedIncidence_deg (a fixed number)
%                     D7bound     the hypothetical bound, recomputed at the
%                                 flow state of every pass (HYPOTHESIS)
%   maxPass         passes of the coupled loop per blade count
cfg.opts.experiment.inletAngleLaw          = 'linear';
cfg.opts.experiment.generatedTarget        = 'off';
cfg.opts.experiment.generatedIncidence_deg = NaN;
cfg.opts.experiment.maxPass                = 40;

% ---------------- acceptance gate (ER-06, ER-10, ER-19; REQ-034) --------
% meanlineSolve evaluates every limit on the FINAL state and records the
% result in design.accept. With requireForExport = true, a design that
% fails is never written to the accepted export folder: opts.accept.onFail
% decides whether it goes to a REJECTED_ folder or nowhere. false exports
% every design as before (reasons still listed in design.accept).
cfg.opts.accept.requireForExport = true;
% Impeller choke criterion used by the gate:
%   'geometric' design flow passes the geometric throat, margin_geo > 0
%               (Casey & Robinson eqs 11.30-11.34) -- physical capacity
%   'aungier'   contracted throat clears the onset of choking loss,
%               Cr*A_th/A* >= 1.1 (Aungier eqs 5-31, 5-32) -- stricter
%   'off'       not checked
cfg.opts.accept.choke            = 'geometric';
% Where files of a design that FAILS go (see meanlineSolve):
%   'rejectedFolder'  <dir>/REJECTED_<name>/ + REJECTED_reasons.txt
%   'none'            nothing written
cfg.opts.accept.onFail           = 'rejectedFolder';

% ---------------- diffuser / impeller type ----------------
% diffuserType selects the impeller EXIT FLOW ANGLE correlation and gates
% the diffuser module:
%   'vaneless' -> eq (3.22), alpha2 = atan(1/(0.26 + 3*phi))
%   'vaned'    -> eq (3.23), alpha2 = 72 - 0.5*ln(phi) - 585*phi^2  [deg]
% Each type is self-consistent end to end: 'vaneless' runs the thesis
% ch. 6 vaneless diffuser; 'vaned' (added 2026-11-25) runs the vaned
% diffuser + 90 deg bend + axial deswirl system of exitSystem.m, after
% Aungier sec 6.7 / ch. 9 and C&R sec 13.8. Mixing them (impeller sized
% for one, diffuser of the other) disagrees by ~6.5 deg in alpha2.
cfg.diffuserType = 'vaneless';
cfg.impellerType = 'unshrouded';

% ---------------- inlet stagnation state ----------------
% 'inletModel': 'fixed' uses T0_1/P0_1 directly; 'altitude' calls
% altFunction(alt). Flight Mach is carried but UNUSED by altFunction in the
% current package -- it is kept so a ram-recovery model can be added
% without another signature change, and flagged rather than silently
% implying it does something.
cfg.inletModel = 'fixed';
cfg.alt        = 1000;
cfg.mach       = 0.3;         % NOT used by the current altFunction
cfg.T0_1       = 287;
cfg.P0_1       = 94598;

% ---------------- duty and geometry per mode ----------------
% A built-in 'model' supplies the DEFAULT duty and geometry; any of those
% names given explicitly overrides it, in every mode. (Before 2026-12-05,
% mode 1 silently ignored overrides of N, r2, m_dot, PR, eta, r1h and
% alpha1_deg, so a mode-1 sweep of, e.g., N returned a flat result.)
if mode == 1
    model = getOpt(varargin, 'model', 'jetcat');
else
    model = getOpt(varargin, 'model', '');
end
switch lower(model)
    case 'jetcat'
        def = struct('caseName', 'JetCat P500', 'm_dot', 0.9, 'PR', 3.6, 'eta', 0.87, ...
                     'r2', 0.127/2, 'r1h', 0.012, 'alpha1_deg', 0, 'N', 80000);
    case 'nasa'
        def = struct('caseName', 'NASA 8:1', 'm_dot', 0.9072, 'PR', 8, 'eta', 0.87, ...
                     'r2', 0.127/2, 'r1h', 0.012, 'alpha1_deg', 0, 'N', 90000);
    case ''
        def = struct('caseName', 'user', 'm_dot', 0.9, 'PR', 3.6, 'eta', 0.87, ...
                     'r2', 0.127/2, 'r1h', 0.012, 'alpha1_deg', 0, 'N', 80000);
    otherwise
        error('meanlineConfig: unknown model "%s" (use jetcat|nasa).', model);
end
if ~any(mode == [1 2 3])
    error('meanlineConfig: mode must be 1, 2 or 3 (got %g).', mode);
end
dn = fieldnames(def);
for q = 1:numel(dn)
    cfg.(dn{q}) = getOpt(varargin, dn{q}, def.(dn{q}));
end

% ---------------- apply overrides ----------------
cfg = applyOverrides(cfg, varargin);

% ---------------- resolve inlet stagnation state ----------------
if strcmpi(cfg.inletModel, 'altitude')
    if exist('altFunction', 'file') ~= 2
        error(['meanlineConfig: inletModel = ''altitude'' needs altFunction.m, ' ...
               'which is not on the MATLAB path.']);
    end
    [cfg.T0_1, cfg.P0_1, cfg.rho_1] = altFunction(cfg.alt);
else
    cfg.rho_1 = cfg.P0_1/(cfg.gas.R*cfg.T0_1);
end

% ---------------- mode 3: solve for r2 and N ----------------
% Done here, not in meanlineSolve, so that by the time cfg leaves this
% function the geometry is fixed in every mode and the solve stage is
% identical for all three. cfg.designPoint keeps the full sweep for
% reporting and for the efficiency-vs-phi plot.
if mode == 3
    dpo = cfg.opts.designPoint;
    % Throat constraint: designPoint itself only runs inlet + outer loop,
    % so the throat needs a full solve at each candidate (r2, N). Built
    % here because only this function holds the complete cfg.opts.
    consistent = strcmpi(cfg.opts.compat.selector, 'consistent');
    % The old selector sizes its candidates with the legacy forms (the
    % fallback values of impellerOuterLoop.m), whatever opts.source says.
    if ~consistent && ~(strcmpi(cfg.opts.source.exitW2, 'alongBlade') && ...
            strcmpi(cfg.opts.source.camberLength, 'fixedRatio') && strcmpi(cfg.opts.source.tipDistortion, 'area'))
        error(['meanlineConfig: opts.compat.selector = ''legacy'' in mode 3 needs the legacy formulation ' ...
               '(verification/sourceOptions.m, ''legacy''); otherwise search and final design use different forms.']);
    end
    chokeFn = [];
    if ~strcmpi(dpo.chokeCheck, 'off')
        if consistent
            chokeFn = @(r2, N, a1p) chokeAt(cfg, r2, N, a1p);
        else
            chokeFn = @(r2, N) chokeAt(cfg, r2, N, NaN);
        end
    end
    % Candidate evaluator: the final solve's own impeller chain (ER-04).
    chainFn = [];
    if consistent
        chainFn = @(r2, N, a1p) chainAt(cfg, r2, N, a1p);
    end
    dp = designPoint(cfg.m_dot, cfg.T0_1, cfg.P0_1, cfg.PR, ...
                     cfg.impellerType, cfg.diffuserType, ...
                     'r2max',           dpo.r2max, ...
                     'Nmax',            dpo.Nmax, ...
                     'M1s_max',         dpo.M1s_max, ...
                     'deHaller_min',    dpo.deHaller_min, ...
                     'r1h',             cfg.r1h, ...
                     'alpha1p_bar_deg', cfg.opts.inlet.alpha1p_bar_deg, ...
                     'optimizeInlet',   dpo.optimizeInlet, ...
                     'phiRange',        dpo.phiRange, ...
                     'Nphi',            dpo.Nphi, ...
                     'gamma',           cfg.gas.gamma, ...
                     'R',               cfg.gas.R, ...
                     'cp',              cfg.gas.cp, ...
                     'ChokeFn',         chokeFn, ...
                     'ChokeCheck',      dpo.chokeCheck, ...
                     'ImpellerHead',    cfg.opts.loss.impellerHead, ...
                     'HeadRelation',    cfg.opts.loss.headRelation, ...
                     'StageTarget',     cfg.opts.loss.stageTarget, ...
                     'WorkIB',          workIBarg(cfg), ...
                     'ChainFn',         chainFn, ...
                     'Verbose',         cfg.opts.verbose);
    cfg.designPoint = dp;
    cfg.r2 = dp.r2;
    cfg.N  = dp.N;
    % The inlet angle designPoint optimised is part of the selected design:
    % carry it into cfg so the trim and the final solve use it (ER-04; the
    % review found that carrying it alone lifts the JetCat throat margin
    % from -31.25 % to -25.48 %).
    if consistent
        cfg.opts.inlet.alpha1p_bar_deg = dp.alpha1p_bar_deg;
    end
    if ~dp.feasible
        warning(['meanlineConfig: designPoint returned an INFEASIBLE point ' ...
                 '(binding: %s). Proceeding with the least-violating (r2,N).'], ...
                 strjoin(cellstr(dp.binding), ', '));
    end
    % ---- trim N so the ANALYSED stage meets PR_target at the diffuser exit
    if dpo.matchStagePR
        cfg.designPoint.trim = trimStagePR(validateConfig(cfg));
        cfg.N = cfg.designPoint.trim.N;
        if isfinite(dpo.Nmax) && cfg.N > dpo.Nmax*(1+1e-9)
            warning(['meanlineConfig: stage-PR trim needs N = %.0f RPM, above ' ...
                     'Nmax = %.0f RPM.'], cfg.N, dpo.Nmax);
        end
    else
        cfg.designPoint.trim = struct('applied', false, 'N0', cfg.N, 'N', cfg.N, ...
            'reason', 'matchStagePR off, or no diffuser model (vaned)');
    end
end

cfg = validateConfig(cfg);
end

% ======================================================================
function ch = chainAt(cfg, r2, N, a1p)
% Impeller chain at a candidate (r2, N, inlet angle) for designPoint: the
% final solve's own calculation on the caller's complete cfg.
c = cfg;
c.mode = 2;  c.r2 = r2;  c.N = N;
c.opts.inlet.alpha1p_bar_deg = a1p;
c.opts.verbose = false;
c = validateConfig(c);
ws = warning('off', 'all');
try
    ch = impellerChain(c);
catch err
    warning(ws);  rethrow(err);
end
warning(ws);
end

% ======================================================================
function ch = chokeAt(cfg, r2, N, a1p)
% Full solve at a candidate (r2, N) for designPoint's throat constraint.
% Uses the caller's complete cfg.opts so the throat is evaluated on exactly
% the geometry the final design would get; all file output is switched off.
% a1p = NaN keeps cfg's inlet angle (legacy selector).
c = cfg;
c.mode = 2;  c.r2 = r2;  c.N = N;
if ~isnan(a1p), c.opts.inlet.alpha1p_bar_deg = a1p; end
c.opts.export.writeCSV      = false;
c.opts.export.writeBladeGen = false;
c.opts.export.writeSurfaces = false;
c.opts.throat.enabled       = true;
c.opts.verbose              = false;
c = validateConfig(c);
ws = warning('off', 'all');
try
    d  = meanlineSolve(c);
    th = d.throat;
    ch.margin_geo = th.margin_geo;
    ch.CrRatio    = th.CrRatio;
    ch.CrValid    = th.CrValid;
catch err
    ch.margin_geo = -Inf;  ch.CrRatio = -Inf;  ch.CrValid = false;
    ch.error      = err.message;
end
warning(ws);
end

% ======================================================================
function v = workIBarg(cfg)
v = NaN;
if strcmpi(cfg.opts.work.mode, 'specified'), v = cfg.opts.work.I_B; end
end

% ======================================================================
function tr = trimStagePR(cfg)
% Secant on f(N) = ln(PR_stage(N)/PR_target) at fixed r2. Each evaluation
% is a full meanlineSolve with all file output off. Holding r2 (not phi)
% keeps the r2max packaging constraint exact; phi moves slightly and every
% correlation is re-evaluated at the new phi inside the solve.
dpo  = cfg.opts.designPoint;
PRt  = cfg.PR;
tr.applied = true;  tr.N0 = cfg.N;  tr.converged = false;  tr.reason = '';
tr.hist.N = [];  tr.hist.PR = [];
f = @(N) log(stagePRat(cfg, N)/PRt);
try
    N0 = cfg.N;               f0 = f(N0);
    tr.hist.N(end+1) = N0;    tr.hist.PR(end+1) = PRt*exp(f0);
    % first step: at fixed geometry ln(PR) scales roughly with U2^2, i.e.
    % d ln(PR)/d ln(N) ~ 2*ln(PR)
    N1 = N0*exp(-f0/(2*log(PRt)));
    f1 = f(N1);
    tr.hist.N(end+1) = N1;    tr.hist.PR(end+1) = PRt*exp(f1);
    for it = 1:dpo.matchMaxIter
        if abs(exp(f1) - 1) < dpo.matchTol, tr.converged = true; break; end
        if f1 == f0, break; end
        N2 = N1 - f1*(N1 - N0)/(f1 - f0);
        N2 = min(max(N2, 0.5*N1), 1.5*N1);    % guard against wild steps
        N0 = N1;  f0 = f1;  N1 = N2;  f1 = f(N1);
        tr.hist.N(end+1) = N1;  tr.hist.PR(end+1) = PRt*exp(f1);
    end
    tr.N = N1;
    if ~tr.converged
        tr.reason = 'secant did not reach matchTol';
        warning('meanlineConfig: stage-PR trim did not converge (PR err %+.2e).', exp(f1)-1);
    end
catch err
    tr.N = cfg.N;
    tr.reason = ['trim failed: ' err.message];
    warning('meanlineConfig: stage-PR trim failed (%s); keeping designPoint N.', err.message);
end
tr.dN_pct = 100*(tr.N/tr.N0 - 1);
end

% ======================================================================
function PRs = stagePRat(cfg, N)
c = cfg;
c.mode = 2;  c.N = N;
c.opts.export.writeCSV      = false;
c.opts.export.writeBladeGen = false;
c.opts.export.writeSurfaces = false;
c.opts.throat.enabled       = false;
c.opts.verbose              = false;
ws = warning('off', 'all');
try
    d = meanlineSolve(c);
catch err
    warning(ws);  rethrow(err);
end
warning(ws);
if (isempty(d.diffuser) || d.diffuser.choked) && isempty(d.exitSys)
    error('stage PR undefined at N = %.0f RPM (diffuser missing or choked)', N);
end
PRs = d.stage.PR_stage;
end

% ======================================================================
function c = stringsToChars(c)
% Equivalent of MATLAB's convertStringsToChars for a cell of name/value
% pairs, written out because Octave has no string class (isa(x,'string')
% is simply false there). Non-scalar string arrays are rejected rather than
% guessed at.
for k = 1:numel(c)
    if isa(c{k}, 'string')
        if ~isscalar(c{k})
            error('meanlineConfig: argument %d is a string ARRAY; pass a scalar string or char vector.', k);
        end
        c{k} = char(c{k});
    end
end
end

% ======================================================================
function val = getOpt(args, name, default)
val = default;
for k = 1:2:numel(args)-1
    if ischar(args{k}) && strcmpi(args{k}, name)
        val = args{k+1};
    end
end
end

% ======================================================================
function cfg = applyOverrides(cfg, args)
% Applies name/value overrides, including dotted paths into cfg.opts.
% Names consumed by the mode blocks above are skipped here.
consumed = {'model','caseName','m_dot','PR','eta','r2','r1h','alpha1_deg','N'};
for k = 1:2:numel(args)-1
    name = args{k};
    if ~ischar(name) && ~isstring(name)
        error('meanlineConfig: override names must be strings.');
    end
    name = char(name);
    if any(strcmpi(name, consumed)), continue; end
    val = args{k+1};
    parts = strsplit(name, '.');
    if numel(parts) == 1
        if ~isfield(cfg, parts{1})
            error('meanlineConfig: unknown override "%s".', name);
        end
        cfg.(parts{1}) = val;
    else
        % verify the path exists before writing, so a typo is caught here
        probe = cfg;
        for q = 1:numel(parts)
            if ~isstruct(probe) || ~isfield(probe, parts{q})
                error('meanlineConfig: unknown override path "%s".', name);
            end
            probe = probe.(parts{q});
        end
        cfg = setfield(cfg, parts{:}, val);  %#ok<SFLD>
    end
end
end

% ======================================================================
function cfg = validateConfig(cfg)
mustBePos = {'m_dot','PR','r2','r1h','N','T0_1','P0_1'};
for k = 1:numel(mustBePos)
    v = cfg.(mustBePos{k});
    if ~isscalar(v) || ~isfinite(v) || v <= 0
        error('meanlineConfig: %s must be a positive finite scalar (got %g).', ...
              mustBePos{k}, v);
    end
end
if cfg.eta <= 0 || cfg.eta > 1
    error(['meanlineConfig: eta must be a FRACTION in (0,1], got %g. ' ...
           'If you meant percent, divide by 100.'], cfg.eta);
end
if cfg.r1h >= cfg.r2
    error('meanlineConfig: r1h (%.4g m) must be smaller than r2 (%.4g m).', ...
          cfg.r1h, cfg.r2);
end
if ~any(strcmpi(cfg.diffuserType, {'vaneless','vaned'}))
    error('meanlineConfig: diffuserType must be ''vaneless'' or ''vaned''.');
end
if ~any(strcmpi(cfg.impellerType, {'unshrouded','open','shrouded','covered','closed'}))
    error('meanlineConfig: invalid impellerType "%s".', cfg.impellerType);
end
if ~any(strcmpi(cfg.opts.geom.ThicknessLaw, {'schiff','tapered','naca66'}))
    error(['meanlineConfig: opts.geom.ThicknessLaw must be ''schiff'', ' ...
           '''tapered'' or ''naca66'' (got ''%s'').'], cfg.opts.geom.ThicknessLaw);
end
if ~any(strcmpi(cfg.opts.loss.impellerHead, {'etaI','stage'}))
    error('meanlineConfig: opts.loss.impellerHead must be ''etaI'' or ''stage''.');
end
if ~any(strcmpi(cfg.opts.loss.headRelation, {'polytropic','thesis'}))
    error('meanlineConfig: opts.loss.headRelation must be ''polytropic'' or ''thesis''.');
end
if ~any(strcmpi(cfg.opts.loss.stageTarget, {'aungier','caseyRobinson'}))
    error('meanlineConfig: opts.loss.stageTarget must be ''aungier'' or ''caseyRobinson''.');
end
if ~any(strcmpi(cfg.opts.work.mode, {'correlation','specified'}))
    error('meanlineConfig: opts.work.mode must be ''correlation'' or ''specified''.');
end
if strcmpi(cfg.opts.work.mode, 'specified') && ...
        ~(isscalar(cfg.opts.work.I_B) && isfinite(cfg.opts.work.I_B) && cfg.opts.work.I_B > 0)
    error('meanlineConfig: opts.work.mode = ''specified'' needs a positive opts.work.I_B.');
end
c = cfg.opts.corr;
if c.clearance < 0 || c.Ra < 0 || c.Dref <= 0 || c.epsRef < 0
    error('meanlineConfig: opts.corr values must be non-negative (Dref > 0).');
end
if ~any(strcmpi(cfg.opts.designPoint.chokeCheck, {'off','geometric','aungier'}))
    error(['meanlineConfig: opts.designPoint.chokeCheck must be ''off'', ' ...
           '''geometric'' or ''aungier'' (got ''%s'').'], cfg.opts.designPoint.chokeCheck);
end
if cfg.opts.geom.TaperRatio <= 0 || cfg.opts.geom.TaperRatio > 1
    error('meanlineConfig: opts.geom.TaperRatio must be in (0,1] (got %g).', ...
          cfg.opts.geom.TaperRatio);
end
chkC = cfg.opts.compat;
if ~any(strcmpi(chkC.shroudSpline, {'corrected','legacy'}))
    error('meanlineConfig: opts.compat.shroudSpline must be ''corrected'' or ''legacy''.');
end
if ~any(strcmpi(chkC.bladeCount, {'integer','legacy'}))
    error('meanlineConfig: opts.compat.bladeCount must be ''integer'' or ''legacy''.');
end
if ~any(strcmpi(chkC.selector, {'consistent','legacy'}))
    error('meanlineConfig: opts.compat.selector must be ''consistent'' or ''legacy''.');
end
if ~any(strcmpi(chkC.diffuserInlet, {'mixedOut','massAngMom','legacy'}))
    error('meanlineConfig: opts.compat.diffuserInlet must be ''mixedOut'', ''massAngMom'' or ''legacy''.');
end
ex = cfg.opts.experiment;
if ~any(strcmpi(ex.inletAngleLaw, {'linear','generated'})) || ...
        ~any(strcmpi(ex.generatedTarget, {'off','prescribed','D7bound'})) || ~(ex.maxPass >= 1)
    error(['meanlineConfig: opts.experiment.inletAngleLaw must be ''linear'' or ''generated'', ' ...
           'generatedTarget ''off'', ''prescribed'' or ''D7bound'', maxPass >= 1.']);
end
if strcmpi(ex.generatedTarget, 'prescribed') ~= isfinite(ex.generatedIncidence_deg)
    error('meanlineConfig: opts.experiment.generatedIncidence_deg belongs to generatedTarget = ''prescribed'', and only to it.');
end
if ~(strcmpi(ex.inletAngleLaw, 'linear') && strcmpi(ex.generatedTarget, 'off'))
    if ~strcmpi(cfg.opts.source.camberLength, 'geometry')
        error('meanlineConfig: opts.experiment needs opts.source.camberLength = ''geometry''.');
    end
    if ~strcmpi(cfg.opts.source.incidenceLimit, 'off')
        error('meanlineConfig: opts.experiment and opts.source.incidenceLimit both set the incidence; use one.');
    end
end
if ~ischar(cfg.opts.geom.thickness_basis)
    error('meanlineConfig: opts.geom.thickness_basis must be text.');
end
if ~ischar(cfg.opts.inlet.i1_basis)
    error('meanlineConfig: opts.inlet.i1_basis must be text.');
end
src = cfg.opts.source;
allowed = {'shroudStations', {'rotatedX','arcLength'}; 'midArea', {'gross','net'}; ...
           'exitW2', {'alongBlade','triangle'}; 'camberLength', {'fixedRatio','geometry'}; ...
           'tipDistortion', {'area','work'}; 'incidenceLimit', {'off','meridionalHypothesis'}};
for q = 1:size(allowed, 1)
    if ~any(strcmpi(src.(allowed{q,1}), allowed{q,2}))
        error('meanlineConfig: opts.source.%s must be ''%s'' or ''%s'' (got ''%s'').', ...
              allowed{q,1}, allowed{q,2}{1}, allowed{q,2}{2}, src.(allowed{q,1}));
    end
end
if strcmpi(src.camberLength, 'geometry') && strcmpi(chkC.bladeCount, 'legacy')
    error(['meanlineConfig: opts.source.camberLength = ''geometry'' needs opts.compat.bladeCount = ''integer''. ' ...
           'The old count goes with the legacy formulation, verification/sourceOptions.m, ''legacy''.']);
end
if strcmpi(cfg.opts.geom.ShroudMethod, 'offset') && ...
        ~(strcmpi(src.shroudStations, 'rotatedX') && strcmpi(src.midArea, 'gross'))
    error(['meanlineConfig: opts.source.shroudStations and midArea apply to ShroudMethod ''spline'' only. ' ...
           '''offset'' needs ''rotatedX'' and ''gross''.']);
end
if ~(cfg.opts.outer.LBmaxPass >= 1) || ~(cfg.opts.outer.LBrelax > 0)
    error('meanlineConfig: opts.outer.LBmaxPass must be >= 1 and opts.outer.LBrelax > 0.');
end
zf = cfg.opts.outer.Zforce;
if ~(isscalar(zf) && (isnan(zf) || (zf == round(zf) && zf >= 2)))
    error('meanlineConfig: opts.outer.Zforce must be NaN or an integer >= 2.');
end
if ~any(strcmpi(cfg.opts.accept.onFail, {'rejectedFolder','none'}))
    error('meanlineConfig: opts.accept.onFail must be ''rejectedFolder'' or ''none''.');
end
if ~any(strcmpi(cfg.opts.accept.choke, {'geometric','aungier','off'}))
    error('meanlineConfig: opts.accept.choke must be ''geometric'', ''aungier'' or ''off''.');
end
if mod(cfg.opts.inlet.Nslice, 2) ~= 0
    error('meanlineConfig: opts.inlet.Nslice must be EVEN (got %d).', cfg.opts.inlet.Nslice);
end
end
