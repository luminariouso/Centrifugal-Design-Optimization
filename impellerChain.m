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
%   The integer rule (round UP) is an engineering decision, not a published
%   rule: BL <= 0.9 is an upper limit, so rounding down would break it.
%   The camber length L_B is LBratio*r2, NOT the length of the generated
%   blade, although the source recomputes it here (Schiff figs 3.5, 3.6,
%   p. 35). This overstates Z by 3 to 4 blades. Finding F2 in docs/04.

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

% ------------------------------------------------- outer, ZI free (real) --
[outerFree, corrFree] = outerWithCorrection(cfg, coeff, inlet1, NaN);

% ------------------------------------------------------------ blade count --
BLmax = cfg.opts.outer.BLmax;
bc.rule   = lower(cfg.opts.compat.bladeCount);
bc.ZI_free = outerFree.ZI;
switch bc.rule
    case 'legacy'
        outer = outerFree;  corr = corrFree;
        inlet = runInlet(cfg, outerFree.ZI_round);
        bc.passes = 0;
        bc.note = 'legacy: outer loop at real ZI; inlet re-run at round(ZI)';
    case 'integer'
        Zint = ceil(outerFree.ZI*(1 - 1e-6));
        for pass = 1:4
            inlet = runInlet(cfg, Zint);
            [outer, corr] = outerWithCorrection(cfg, coeff, inlet, Zint);
            if outer.BL <= BLmax*(1 + 1e-6), break; end
            Zint = Zint + 1;            % re-sized inlet raised BL past BLmax
        end
        bc.passes = pass;
        bc.note = sprintf(['integer: ZI = %d = smallest count with BL <= BLmax ' ...
                           '(free ZI %.3f); inlet and outer loop re-converged at it'], ...
                          Zint, outerFree.ZI);
    otherwise
        error('impellerChain: opts.compat.bladeCount must be ''integer'' or ''legacy''.');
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
function inlet = runInlet(cfg, ZI)
args = inletOptionArgs(cfg, ZI);
inlet = impellerDesign(cfg.m_dot, cfg.T0_1, cfg.P0_1, cfg.alpha1_deg, ...
                       cfg.N, cfg.r2, cfg.r1h, args{:});
end

% ======================================================================
function [outer, corr] = outerWithCorrection(cfg, c, inlet, Zfix)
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
