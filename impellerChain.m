function ch = impellerChain(cfg)
% IMPELLERCHAIN  The impeller part of the design pipeline, from the duty to
% the converged impeller tip state: work/head coefficients, inlet sizing,
% outer blade-number/backsweep loop, size correction and the integer blade
% count. Pure function of cfg; no printing, no files.
%
%   ch = impellerChain(cfg)
%
% Called by meanlineSolve for the design and by meanlineConfig's mode-3
% selector for every candidate (r2, N), so the point that is selected and
% the point that is solved are the SAME calculation with the SAME settings
% (external review ER-04: the selector used to run its own inlet/outer
% calls with zero prewhirl, a different blade thickness, default outer-loop
% options and no size correction).
%
% OUTPUT ch
%   coeff        phi, I, I_par, I_B, mu_p, ... (as design.coeff)
%   inlet        inlet design at the FINAL blade count
%   inlet_pass1  inlet design at opts.inlet.ZI_guess (diagnostics)
%   outer        outer-loop result at the FINAL blade count
%   outer_free   outer-loop result with ZI free (real-valued)
%   corr         size/Reynolds/roughness/clearance correction (converged)
%   bladeCount   how the integer blade count was set (see below)
%
% BLADE COUNT (opts.compat.bladeCount)
%   The outer loop solves ZI from the blade loading limit, BL = BLmax
%   (thesis eqs 3.32-3.33). BL scales as 1/ZI, so the smallest integer
%   count that respects BL <= BLmax is ceil(ZI). 'integer' (default) takes
%   that count, re-sizes the inlet at it (blade blockage, eq 3.56) and
%   re-converges beta2, sigma and lambda with ZI held there
%   (impellerOuterLoop 'ZFixed'), stepping to ZI + 1 if the re-sized inlet
%   pushes BL above BLmax. With ZI fixed, the inlet depends on ZI only, so
%   one inlet pass and one outer pass at the final count are mutually
%   consistent -- the inlet <-> outer coupling of thesis fig. 3.5 is closed.
%   'legacy' reproduces the 5 Dec package: the outer loop keeps the real
%   ZI (slip and blockage at a non-integer count) and only the inlet is
%   re-run at round(ZI) (ER-05).
%
% BLADE COUNT WITH THE GENERATED CAMBER LENGTH (decision D2)
%   opts.source.camberLength = 'geometry' closes the loop of Schiff figs
%   3.5 and 3.6 (p. 29, 32): the blade loading uses the mean camberline
%   length of the blade that is built, so the geometry is inside the loop.
%   Letting Z float in that loop is unsafe: with an integer count the map
%   can jump back and forth between two counts and never settle, and the
%   result then depends on where the iteration was stopped. Therefore each
%   INTEGER count is converged on its own (convergeCount):
%     fixed      Z, and with it the inlet (blockage depends on Z only)
%     unknown    L_B [m]
%     residual   L_B(generated blade) - L_B(used), tolerance 1e-9 m
%     update     substitution; under-relaxed by 0.5 if the residual
%                alternates in sign without shrinking (flag 'oscillated')
%     limit      opts.outer.LBmaxPass = 40; then converged = false, reason kept
%                (LBmaxPass and LBrelax exist so that exhaustion and
%                oscillation can be tested; leave them at 40 and 1)
%   Selection: the smallest count that converged and has BL <= BLmax, and
%   whose predecessor was tested and fails. "Blades are added until the
%   blade loading is less or equal to the set value" (Schiff p. 106).
%   The search stops after 15 counts, or after three failures in a row.
%   Every tested count, including failed ones, is kept in
%   bladeCount.candidates; a count that did not converge is never selected.
% FORCED COUNT
%   opts.outer.Zforce = n solves at exactly n blades, with no search, for
%   comparisons. BL may then exceed BLmax: bladeCount.BLok = false and the
%   acceptance gate rejects the design.
% EXPERIMENT (opts.experiment, docs/12): the requested incidence and the slope
%   ratio of the ruled blade become unknowns of the loop of each count, see
%   convergeExperiment below. Off by default.
% INCIDENCE
%   opts.source.incidenceLimit = 'meridionalHypothesis' raises the mean
%   incidence until the hypothetical bound in incidenceLimit.m is met.
%   Default 'off': opts.inlet.i1_bar_deg is used unchanged.
%
% INPUTS   cfg from meanlineConfig (SI units; angles in opts in degrees).
% EQUATIONS (functions called, sources)
%   phi = m_dot/(rho01 pi r2^2 U2)           Schiff (3.1); Aungier's phi
%   I, I_B, mu_p(phi)      aungierHead       Aungier (6-1), (6-2), (6-6), (6-8)
%   inlet radii, angles    impellerDesign    Schiff (3.54)-(3.59)
%   Z, beta2, sigma, lambda impellerOuterLoop Schiff (3.20)-(3.33)
%   size correction        sizeCorrection    C&R (8.57), (10.23)-(10.37)
%
% ITERATION 1, size correction <-> outer loop (outerWithCorrection)
%   variable   d_eta, the correction to the impeller polytropic efficiency
%   start      0
%   residual   |d_eta(new) - d_eta|, dimensionless; tolerance 1e-7
%   update     fixed point, no relaxation; at most 6 passes. It contracts
%              quickly because d_eta moves b2 by well under 1 %: the
%              validation cases take 4 passes.
%   failure    corr.converged = false; the gate then rejects the design.
% ITERATION 2, integer blade count
%   ZI = ceil(free ZI), then +1 until BL <= BLmax*(1 + 1e-6), at most the
%   number of steps coded below. The step cannot cycle: Z only rises.
%   failure    bladeCount.BLok = false; the gate rejects the design.
%
% ASSUMPTIONS AND LIMITS
%   The integer rule (round UP) is Schiff's: "blades are added until the
%   blade loading is less or equal to the set value" (p. 106).
%   In the legacy form (camberLength = 'fixedRatio', the default until
%   docs/13) the camber length L_B is LBratio*r2, NOT the length of the
%   generated blade, although the source recomputes it here (Schiff figs
%   3.5, 3.6, p. 35). Finding F2 in docs/04.

gas   = cfg.gas;
omega = 2*pi*cfg.N/60;
U2    = omega*cfg.r2;

% --------------------------------------------------------------- coeff --
% Flow coefficient, thesis eq (3.1), on the INLET STAGNATION density.
phi = cfg.m_dot/(cfg.rho_1*pi*cfg.r2^2*U2);
[I, I_par, I_B, mu_p, dh_aungier, eta_p_corr] = ...
    aungierHead(phi, U2, cfg.impellerType, cfg.diffuserType);
coeff.workMode = lower(cfg.opts.work.mode);
if strcmpi(cfg.opts.work.mode, 'specified')
    I_B = cfg.opts.work.I_B;
    I   = I_B + I_par;
    mu_p = eta_p_corr*I;
    dh_aungier = I*U2^2;
end
coeff.phi        = phi;
coeff.I          = I;
coeff.I_par      = I_par;
coeff.I_B        = I_B;
coeff.mu_p       = mu_p;
coeff.dh_aungier = dh_aungier;
coeff.eta_p_corr = eta_p_corr;
coeff.U2         = U2;
coeff.omega      = omega;

% --------------------------------------------------------- inlet pass 1 --
inlet1 = runInlet(cfg, cfg.opts.inlet.ZI_guess);

% ------------------------------------------------------------ blade count --
BLmax   = cfg.opts.outer.BLmax;
bc.rule = lower(cfg.opts.compat.bladeCount);
Zforce  = cfg.opts.outer.Zforce;
bc.candidates = struct([]);
bc.forced     = ~isnan(Zforce);
if strcmpi(cfg.opts.source.camberLength, 'geometry')
    [cand, sel, bc.converged, bc.note] = searchCount(cfg, coeff, inlet1, Zforce, BLmax);
    outer = sel.outer;  corr = sel.corr;  inlet = sel.inlet;
    outerFree = outerWithCorrection(cfg, coeff, inlet, NaN, sel.LB);  % real Z at this L_B
    bc.ZI_free = outerFree.ZI;
    bc.passes  = numel(cand);
    bc.candidates = rmfield(cand, {'outer', 'corr', 'inlet'});
else
    % L_B = LBratio*r2: the 5 Dec / Sprint 1 procedure, unchanged
    [outerFree, corrFree] = outerWithCorrection(cfg, coeff, inlet1, NaN, NaN);
    bc.ZI_free   = outerFree.ZI;
    bc.converged = true;
    switch bc.rule
        case 'legacy'
            outer = outerFree;  corr = corrFree;
            inlet = runInlet(cfg, outerFree.ZI_round);
            bc.passes = 0;
            bc.note = 'legacy: outer loop at real ZI; inlet re-run at round(ZI)';
        case 'integer'
            Zint = ceil(outerFree.ZI*(1 - 1e-6));
            if bc.forced, Zint = Zforce; end
            for pass = 1:4
                inlet = runInlet(cfg, Zint);
                [outer, corr] = outerWithCorrection(cfg, coeff, inlet, Zint, NaN);
                if bc.forced || outer.BL <= BLmax*(1 + 1e-6), break; end
                Zint = Zint + 1;            % re-sized inlet raised BL past BLmax
            end
            bc.passes = pass;
            bc.note = sprintf(['integer: ZI = %d = smallest count with BL <= BLmax ' ...
                               '(free ZI %.3f); inlet and outer loop re-converged at it'], ...
                              Zint, outerFree.ZI);
            if bc.forced, bc.note = sprintf('forced: ZI = %d (opts.outer.Zforce)', Zint); end
        otherwise
            error('impellerChain: opts.compat.bladeCount must be ''integer'' or ''legacy''.');
    end
end
bc.ZI    = outer.ZI_round;
bc.BL    = outer.BL;
bc.BLmax = BLmax;
bc.BLok  = outer.BL <= BLmax*(1 + 1e-6);

ch.coeff       = coeff;
ch.inlet       = inlet;
ch.inlet_pass1 = inlet1;
ch.outer       = outer;
ch.outer_free  = outerFree;
ch.corr        = corr;
ch.bladeCount  = bc;
end

% ======================================================================
function inlet = runInlet(cfg, ZI, i1x, qx)
% i1x [deg], qx: requested incidence and slope ratio of the experiment
% (convergeExperiment); absent in the ordinary calculation.
args = inletOptionArgs(cfg, ZI);
if nargin > 2
    args{find(strcmp(args, 'i1_bar_deg')) + 1} = i1x;
    args = [args, {'AngleLaw', cfg.opts.experiment.inletAngleLaw, 'SlopeRatio', qx}];
end
solveIn = @(a) impellerDesign(cfg.m_dot, cfg.T0_1, cfg.P0_1, cfg.alpha1_deg, ...
                              cfg.N, cfg.r2, cfg.r1h, a{:});
inlet = solveIn(args);
i1 = cfg.opts.inlet.i1_bar_deg;
if nargin > 2, i1 = i1x; end
inlet.limitActive = false;  inlet.limitConverged = true;
if strcmpi(cfg.opts.source.incidenceLimit, 'meridionalHypothesis')
    % Fixed point on the mean incidence: the bound depends on Cm1 and a1*'
    % at the mean radius, which move slightly with the blade blockage.
    % Tolerance 1e-9 deg, at most 50 passes.
    deg = pi/180;  inlet.limitConverged = false;
    for it = 1:50
        L = incidenceLimit(inlet, i1*deg, cfg.gas);
        if ~L.meridional.attainable, break; end          % reported, input kept
        i1n = max(cfg.opts.inlet.i1_bar_deg, L.meridional.i1_required/deg);
        done = abs(i1n - i1) < 1e-9;
        i1 = i1n;
        a = args;  a{find(strcmp(a, 'i1_bar_deg')) + 1} = i1;
        la = inlet.limitActive;  inlet = solveIn(a);
        inlet.limitActive = la || i1 > cfg.opts.inlet.i1_bar_deg;
        inlet.limitConverged = done;
        if done, break; end
    end
end
inlet.i1_bar_deg = i1;                                   % incidence requested of the blade
end

% ======================================================================
function [cand, sel, ok, note] = searchCount(cfg, coeff, inlet1, Zforce, BLmax)
% Search over integer blade counts, each converged independently.
cand = struct([]);
if ~isnan(Zforce)
    cand = convergeCount(cfg, coeff, Zforce, BLmax, cfg.opts.outer.LBratio*cfg.r2);
    sel = cand;  ok = sel.converged;
    note = sprintf('forced: ZI = %d (opts.outer.Zforce); L_B from the generated blade', Zforce);
    return
end
o0 = outerWithCorrection(cfg, coeff, inlet1, NaN, NaN);  % starting estimate only
Z  = max(ceil(o0.ZI*(1 - 1e-6)), 5);
LB = cfg.opts.outer.LBratio*cfg.r2;
seen = [];  k = [];
for pass = 1:15
    c = convergeCount(cfg, coeff, Z, BLmax, LB);
    if isempty(cand), cand = c; else, cand(end+1) = c; end          %#ok<AGROW>
    seen(end+1) = Z;                                                %#ok<AGROW>
    if c.converged, LB = c.LB; end
    good = [cand.converged] & [cand.BLok];
    k = [];
    if numel(cand) >= 3 && ~any([cand(end-2:end).converged]), break; end   % three failures in a row
    if any(good)
        Zs = min(seen(good));
        if Zs <= 5 || any(seen == Zs - 1), k = find(seen == Zs, 1); break; end
        Z = Zs - 1;                       % the next lower count must be shown to fail
        if c.BLok && c.converged          % jump towards the estimated limit
            Z = min(Z, max(5, ceil(c.Z*c.BL/BLmax*(1 - 1e-6))));
            if any(seen == Z), Z = Zs - 1; end
        end
    else
        Z = max(max(seen) + 1, ceil(c.Z*c.BL/BLmax*(1 - 1e-6)));
        if ~isfinite(Z), Z = max(seen) + 1; end
    end
end
[~, order] = sort([cand.Z]);  zs = [cand.Z];
if isempty(k)                             % nothing acceptable: show the best attempt
    ok = false;
    [~, k] = min([cand.BL] + 1e3*(~[cand.converged]));
    note = 'geometry: NO tested count both converged and met BL <= BLmax';
else
    ok = true;
    note = sprintf('geometry: ZI = %d = smallest converged count with BL <= BLmax; tested %s', ...
                   zs(k), sprintf('%d ', zs(order)));
end
sel  = cand(k);
for q = 1:numel(cand), cand(q).selected = ok && cand(q).Z == sel.Z; end
cand = cand(order);
end

% ======================================================================
function c = convergeCount(cfg, coeff, Z, BLmax, LB)
% One integer count: inlet at Z, then L_B <-> outer loop <-> geometry.
c = struct('Z', Z, 'converged', false, 'iters', 0, 'residual', NaN, 'oscillated', false, ...
           'reason', '', 'LB', NaN, 'BL', NaN, 'BLok', false, 'W1', NaN, 'W2', NaN, ...
           'beta2', NaN, 'lambda', NaN, 'sigma', NaN, 'b2geo', NaN, 'r1s', NaN, ...
           'selected', ~isnan(cfg.opts.outer.Zforce), 'outer', [], 'corr', [], 'inlet', []);
inlet = runInlet(cfg, Z);
gArgs = geometryArgs(cfg);
if experimentOn(cfg)
    c = convergeExperiment(cfg, coeff, Z, BLmax, LB, inlet, gArgs, c);
    return
end
omegaLB = cfg.opts.outer.LBrelax;  R = [];
for it = 1:cfg.opts.outer.LBmaxPass
    [outer, corr] = outerWithCorrection(cfg, coeff, inlet, Z, LB);
    geo = impellerGeometry(inlet, outer, cfg.r2, cfg.r1h, coeff.phi, gArgs{:}, ...
                           'ExportDir', '', 'Quiet', true);
    ms  = meanStreamline(geo, Z, 'Nchi', cfg.opts.geom.Nchi);
    r   = ms.LB - LB;  R(end+1) = r;                                %#ok<AGROW>
    if ~isfinite(r), c.reason = 'camber length not finite'; break; end
    if abs(r) < 1e-9, c.converged = true; break; end
    if it >= 4 && all(diff(sign(R(end-3:end))) ~= 0) && abs(R(end)) > 0.8*abs(R(end-2))
        c.oscillated = true;  omegaLB = 0.5*omegaLB;
    end
    LB = LB + omegaLB*r;
end
c.iters = it;  c.residual = r;
if ~c.converged && isempty(c.reason), c.reason = 'camber length iteration exhausted'; end
c = finishCount(c, inlet, outer, corr, geo, BLmax);
end

% ======================================================================
function on = experimentOn(cfg)
x = cfg.opts.experiment;
on = ~(strcmpi(x.inletAngleLaw, 'linear') && strcmpi(x.generatedTarget, 'off'));
end

% ======================================================================
function c = convergeExperiment(cfg, coeff, Z, BLmax, LB, inlet, gArgs, c)
% One integer count with the inlet inside the geometry loop. EXPERIMENT, a
% derivation of this project (docs/12, section 3), not a published method.
%   unknowns   L_B [m]; i1, the requested mean incidence [deg]; q, the slope
%              ratio at the leading edge [-]
%   residuals  L_B(blade) - L_B                              < 1e-9 m
%              target - generated mean incidence             < 1e-10 rad
%              q(blade) - q                                  < 1e-9
%              The second applies with a generatedTarget, the third with
%              inletAngleLaw = 'generated'; otherwise they are zero.
%   target     'prescribed': the number given.  'D7bound': the incidence at
%              which sin(beta1) = 1.2 Cm1/a1*' for the CURRENT inlet state
%              (HYPOTHESIS); it moves with Cm1 and r1m until all settle.
%   update     substitution, all three at once, no relaxation. d(generated)/
%              d(requested) is 0.85 to 0.95 here, so each pass removes most
%              of the error.
%   inlet      r1s and r1m are re-solved inside runInlet at every pass, so
%              continuity and the equal-area radius belong to the same state
%   failure    maxPass exhausted, an unattainable bound, a requested
%              incidence outside +-25 deg, or an error in the geometry: the
%              count is marked not converged, with the reason and the last
%              residuals. It is never selected or ranked.
x = cfg.opts.experiment;  deg = pi/180;
useQ = strcmpi(x.inletAngleLaw, 'generated');  useT = ~strcmpi(x.generatedTarget, 'off');
i1 = cfg.opts.inlet.i1_bar_deg;  q = 1;  if useQ, q = 0.65; end        % start only
e = struct('law', lower(x.inletAngleLaw), 'target', lower(x.generatedTarget), 'target_deg', NaN, 'i1_requested_deg', i1, ...
           'i1_generated_deg', NaN, 'q', q, 'resLB', NaN, 'resInc', NaN, 'resQ', NaN, 'converged', false, 'passes', 0, 'trace', zeros(0, 5));
outer = [];
for it = 1:x.maxPass
    c.iters = it;
    try
        inletN = runInlet(cfg, Z, i1, q);
        [outerN, corrN] = outerWithCorrection(cfg, coeff, inletN, Z, LB);
        geo = impellerGeometry(inletN, outerN, cfg.r2, cfg.r1h, coeff.phi, gArgs{:}, 'ExportDir', '', 'Quiet', true);
        ms  = meanStreamline(geo, Z, 'Nchi', cfg.opts.geom.Nchi);
        le  = leadingEdgeIncidence(geo, inletN, Z);
    catch err
        c.reason = ['experiment stopped: ' err.message];  break;
    end
    inlet = inletN;  outer = outerN;  corr = corrN;  geoL = geo;
    e.resLB = ms.LB - LB;  e.resInc = 0;  e.resQ = 0;
    e.i1_requested_deg = i1;  e.i1_generated_deg = le.station(2).i_real/deg;  e.q = q;
    if useT
        if strcmpi(x.generatedTarget, 'prescribed')
            e.target_deg = x.generatedIncidence_deg;
        else
            L = incidenceLimit(inlet, i1*deg, cfg.gas);
            if ~L.meridional.attainable, c.reason = 'hypothetical bound not attainable at this flow state'; break; end
            e.target_deg = L.meridional.i1_required/deg;
        end
        e.resInc = e.target_deg*deg - le.station(2).i_real;
    end
    if useQ, e.resQ = le.sPrime(2)/le.sPrime(1) - q; end
    e.trace(end+1,:) = [i1, q, e.resLB, e.resInc, e.resQ];
    if ~all(isfinite([e.resLB, e.resInc, e.resQ])), c.reason = 'residual not finite'; break; end
    if abs(e.resLB) < 1e-9 && abs(e.resInc) < 1e-10 && abs(e.resQ) < 1e-9, c.converged = true; break; end
    LB = LB + e.resLB;  i1 = i1 + e.resInc/deg;  q = q + e.resQ;
    if abs(i1) > 25, c.reason = sprintf('requested incidence left +-25 deg (%.1f)', i1); break; end
end
c.residual = e.resLB;  c.oscillated = false;
if isempty(outer)                          % not even one pass: keep the plain inlet, marked failed
    [outer, corr] = outerWithCorrection(cfg, coeff, inlet, Z, LB);
    geoL = impellerGeometry(inlet, outer, cfg.r2, cfg.r1h, coeff.phi, gArgs{:}, 'ExportDir', '', 'Quiet', true);
end
if ~c.converged && isempty(c.reason), c.reason = 'generated-incidence iteration exhausted'; end
c = finishCount(c, inlet, outer, corr, geoL, BLmax);
e.converged = c.converged;  e.passes = c.iters;
c.inlet.experiment = e;
end

% ======================================================================
function c = finishCount(c, inlet, outer, corr, geo, BLmax)
% Flags and results of one count, the same for both loops.
sub = {inlet.state.converged, 'inlet not converged'; inlet.limitConverged, 'incidence limit not met'; ...
       outer.converged, 'outer loop not converged'; corr.converged, 'size correction not converged'; ...
       geo.shroudFit.converged, 'mid-passage area not converged'};
for q = 1:size(sub, 1)
    if ~sub{q,1}, c.converged = false; c.reason = strtrim([c.reason ' ' sub{q,2}]); end
end
c.LB = outer.LB;  c.BL = outer.BL;  c.BLok = outer.BL <= BLmax*(1 + 1e-6);
c.W1 = outer.W1;  c.W2 = outer.W2;  c.beta2 = outer.beta2;  c.lambda = outer.lambda;
c.sigma = outer.sigma;  c.b2geo = geo.b2geo;  c.r1s = inlet.r1s;
c.outer = outer;  c.corr = corr;  c.inlet = inlet;
end

% ======================================================================
function [outer, corr] = outerWithCorrection(cfg, c, inlet, Zfix, LB)
% Outer loop iterated to a fixed point with the size/Reynolds/roughness/
% clearance correction (sizeCorrection.m). The correction needs the exit
% width, which the outer loop produces, and the outer loop needs the
% corrected efficiency for P02 (hence rho2 and b2). The residual is now
% stored and the loop reports whether it actually converged (ER-21: it
% used to stop after 6 passes without saying so).
gas = cfg.gas;  o = cfg.opts.outer;
outerFn = @(dEta) impellerOuterLoop(cfg.m_dot, cfg.T0_1, cfg.P0_1, c.phi, c.U2, cfg.r2, ...
                          c.I, c.I_B, c.mu_p, c.dh_aungier, ...
                          inlet, cfg.diffuserType, cfg.impellerType, ...
                          'N_rpm',      cfg.N, ...
                          'alpha1_deg', cfg.alpha1_deg, ...
                          'BLmax',      o.BLmax, ...
                          'LBratio',    o.LBratio, ...
                          'Z0',         o.Z0, ...
                          'beta2_0',    o.beta2_0_deg*pi/180, ...
                          'MaxIter',    o.MaxIter, ...
                          'TolZ',       o.TolZ, ...
                          'gamma',      gas.gamma, ...
                          'R',          gas.R, ...
                          'cp',         gas.cp, ...
                          'ImpellerHead', cfg.opts.loss.impellerHead, ...
                          'HeadRelation', cfg.opts.loss.headRelation, ...
                          'EtaCorrection', dEta, ...
                          'ZFixed',     Zfix, ...
                          'LB',         LB, ...
                          'W2Model',    cfg.opts.source.exitW2, ...
                          'TipDistortion', cfg.opts.source.tipDistortion, ...
                          'tB2',        tipThickness(cfg, inlet), ...
                          'Verbose',    cfg.opts.verbose);
cOpt = cfg.opts.corr;
cOpt.open = any(strcmpi(cfg.impellerType, {'unshrouded','open'}));
dEta = 0;  resid = NaN;  conv = false;
for kc = 1:6
    outer = outerFn(dEta);
    corr  = sizeCorrection(c.phi, inlet.state.W1m, inlet.state.T1, inlet.state.rho1, ...
                           outer.LB, outer.b2, 2*cfg.r2, gas, cOpt);
    resid = abs(corr.dEta - dEta);
    if resid < 1e-7
        conv = true;
        break;
    end
    dEta = corr.dEta;
    if kc == 6
        outer = outerFn(dEta);
    end
end
corr.applied   = outer.etaCorrection;
corr.passes    = kc;
corr.residual  = resid;
corr.converged = conv;
end

% ======================================================================
function args = inletOptionArgs(cfg, ZI)
% Assembles the impellerDesign name/value list from cfg.opts.inlet.
i = cfg.opts.inlet;
% The inlet march and the geometry module must use the SAME spanwise
% taper, or they size the same leading edge from different metal areas
% (42.9% apart at TaperRatio = 0.40). The geometry law is the single
% source; 'schiff' is spanwise-uniform so it forwards 1.0.
if strcmpi(cfg.opts.geom.ThicknessLaw, 'schiff')
    taperR = 1.0;
else
    taperR = cfg.opts.geom.TaperRatio;
end
args = {'ZI',              ZI, ...
        'TaperRatio',      taperR, ...
        'alpha1p_bar_deg', i.alpha1p_bar_deg, ...
        'i1_bar_deg',      i.i1_bar_deg, ...
        'r1s0',            i.r1s0_r2*cfg.r2, ...
        'Nslice',          i.Nslice, ...
        'Relax',           i.Relax, ...
        'Verbose',         cfg.opts.verbose};
if ~isnan(i.tB1)
    args = [args, {'tB1', i.tB1}];
end
end

% ======================================================================
function t = tipThickness(cfg, inlet)
% Span-effective tip thickness, exactly as impellerGeometry computes it.
g = cfg.opts.geom;
tB1 = inlet.tB1;  if ~isnan(g.tB1), tB1 = g.tB1; end
tB2 = 2*tB1;      if ~isnan(g.tB2), tB2 = g.tB2; end
if strcmpi(g.ThicknessLaw, 'naca66')
    ws = warning('off', 'all');
else
    ws = [];
end
th = bladeThickness([0; 1], g.ThicknessLaw, 'tB1', tB1, 'tB2', tB2, ...
                    'TaperRatio', g.TaperRatio, 'LEfrac', g.LEfrac, 'TEfrac', g.TEfrac);
if ~isempty(ws), warning(ws); end
t = th.eff(end);
end
