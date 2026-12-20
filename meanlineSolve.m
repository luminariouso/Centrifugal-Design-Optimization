function design = meanlineSolve(cfg)
% MEANLINESOLVE  Run the full preliminary design pipeline. PURE: no prompts,
% no printing, no file writes unless cfg.opts.export asks for them.
%
%   cfg    = meanlineConfig(1);
%   design = meanlineSolve(cfg);
%   meanlineReport(design);
%
% Being a pure function of cfg is the point: parameter sweeps, regression
% tests and batch validation all become loops over cfg rather than edits to
% a driver script.
%
% PIPELINE (thesis fig. 3.5 order)
%   duty      thermoCalc        cycle enthalpy rise from PR and eta
%   coeff     aungierHead       work/head coefficients at phi
%   check     consistency gate  cycle dh vs Aungier dh
%   inlet     impellerDesign    eqs 3.54-3.59, solves r1s/r1m/beta1(r)
%   outer     impellerOuterLoop eqs 3.20-3.33, ZI/beta2/sigma/lambda
%   inlet'    impellerDesign    re-run at the converged ZI (see below)
%   geom      impellerGeometry  contours, camberlines, CAD export
%   diffuser  vanelessDiffuser  thesis ch. 6, if diffuserType is vaneless
%   stage     loss bookkeeping  impeller-exit vs diffuser-exit PR and
%                               efficiency, analysis vs Aungier stage target
%
% LOSS BOOKKEEPING (2026-11-24). Three stations, one owner each:
%   0_1 -> 0_2  impeller. T02 from ALL work I (blade + parasitic);
%               P02 from the impeller internal efficiency eta_I on blade
%               work I_B (Aungier eq 6-9). See impellerOuterLoop note 3.
%   0_2 -> 0_5  vaneless diffuser. Adiabatic (T05 = T02); total-pressure
%               loss from the wall-friction march (thesis ch. 6).
%   0_1 -> 0_5  stage. Its efficiency is now an OUTPUT of the two above
%               and is compared against Aungier's stage TARGET eta_p(phi)
%               (eqs 6-1/6-2) -- the comparison Aungier makes in his
%               Fig. 6-11 between design targets and performance analysis.
% design.stage holds all of it; PR_target (cfg.PR) is a STAGE quantity.
%
% Returns the single `design` struct documented in RESTRUCTURE_PLAN.md.
% Convergence flags from every loop are collected in design.converged so a
% caller can gate on them without parsing console text.

gas = cfg.gas;

% ---------------------------------------------------------------- duty --
omega = 2*pi*cfg.N/60;
U2    = omega*cfg.r2;
rho_1 = cfg.rho_1;

[T0_2, P0_2, dh] = thermoCalc(cfg.P0_1, cfg.T0_1, cfg.PR, cfg.eta, gas);

design.cfg        = cfg;
design.gas        = gas;
design.duty.T0_2  = T0_2;
design.duty.P0_2  = P0_2;
design.duty.dh    = dh;
design.duty.P_in  = cfg.m_dot*dh;      % shaft power [W]
design.duty.omega = omega;
design.duty.U2    = U2;

% --------------------------------------------------------------- coeff --
% Flow coefficient, thesis eq (3.1), on the INLET STAGNATION density. The
% same density basis is reused for the inlet sizing so that the geometry
% chain and the correlation chain see one consistent phi.
phi = cfg.m_dot/(rho_1*pi*cfg.r2^2*U2);

[I, I_par, I_B, mu_p, dh_aungier, eta_p_corr] = ...
    aungierHead(phi, U2, cfg.impellerType, cfg.diffuserType);

% Specified blade work (opts.work.mode = 'specified'). Aungier's I_B(phi)
% is a calibrated reference-design value; a real wheel with more or less
% backsweep absorbs a different blade work at the same phi. Overriding I_B
% keeps I_par on the correlation and lets the outer loop solve the
% backsweep that delivers it (eq 3.31). The efficiency correlation is then
% applied off its reference design -- report it as such.
design.coeff.workMode = lower(cfg.opts.work.mode);
if strcmpi(cfg.opts.work.mode, 'specified')
    I_B = cfg.opts.work.I_B;
    I   = I_B + I_par;
    mu_p = eta_p_corr*I;
    dh_aungier = I*U2^2;
end

design.coeff.phi        = phi;
design.coeff.psi_cycle  = dh/U2^2;     % cycle work coefficient (NOT I)
design.coeff.I          = I;
design.coeff.I_par      = I_par;
design.coeff.I_B        = I_B;         % blade work input coefficient
design.coeff.mu_p       = mu_p;
design.coeff.dh_aungier = dh_aungier;
design.coeff.eta_p_corr = eta_p_corr;  % mu_p/I -- function of phi alone

% Cycle/correlation consistency gate. Two independent routes to the
% enthalpy rise: duty-driven (what the target PR demands) and
% geometry-driven (what a wheel at this phi and U2 absorbs). A matched
% design is where they agree; everything downstream uses the Aungier side.
design.coeff.mismatch_pct = (dh - dh_aungier)/dh_aungier*100;

% Polytropic efficiency per eq (3.16), eta_p = mu_p*U2^2/dh. Only a
% faithful estimate once dh and dh_aungier agree -- with a large mismatch
% it can exceed unity, because numerator and denominator come from
% different machines. eta_p_corr above is the mismatch-free alternative.
design.coeff.eta_p = mu_p*U2^2/dh;
design.coeff.eta_p_valid = abs(design.coeff.mismatch_pct) <= 5;

% --------------------------------------------------------------- inlet --
inletArgs = inletOptionArgs(cfg, cfg.opts.inlet.ZI_guess);
inlet = impellerDesign(cfg.m_dot, cfg.T0_1, cfg.P0_1, cfg.alpha1_deg, ...
                       cfg.N, cfg.r2, cfg.r1h, inletArgs{:});

% --------------------------------------------------------------- outer --
o = cfg.opts.outer;
outerFn = @(dEta) impellerOuterLoop(cfg.m_dot, cfg.T0_1, cfg.P0_1, phi, U2, cfg.r2, ...
                          I, I_B, mu_p, dh_aungier, ...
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
                          'Verbose',    cfg.opts.verbose);

% Size / Reynolds / roughness / clearance correction (sizeCorrection.m).
% It needs the exit width, which the outer loop produces, and the outer
% loop needs the corrected efficiency for P02 (hence rho2 and b2), so the
% two are iterated to a fixed point -- typically 2-3 passes, because b2
% responds only weakly to the efficiency.
cOpt = cfg.opts.corr;
cOpt.open = any(strcmpi(cfg.impellerType, {'unshrouded','open'}));
dEta = 0;  corr = [];
for kc = 1:6
    outer = outerFn(dEta);
    corr  = sizeCorrection(phi, inlet.state.W1m, inlet.state.T1, inlet.state.rho1, ...
                           outer.LB, outer.b2, 2*cfg.r2, gas, cOpt);
    if abs(corr.dEta - dEta) < 1e-7
        break;
    end
    dEta = corr.dEta;
    if kc == 6
        outer = outerFn(dEta);
    end
end
corr.applied = outer.etaCorrection;
corr.passes  = kc;
design.corr  = corr;

% Re-run the inlet at the CONVERGED blade count, per thesis fig. 3.5 where
% the inlet iteration sits inside the main loop. Only the final pass is
% retained: reporting the pass-1 inlet alongside pass-2 results was the
% source of the inconsistent inlet table in the old driver.
inlet_pass1 = inlet;
inletArgs = inletOptionArgs(cfg, outer.ZI_round);
inlet = impellerDesign(cfg.m_dot, cfg.T0_1, cfg.P0_1, cfg.alpha1_deg, ...
                       cfg.N, cfg.r2, cfg.r1h, inletArgs{:});

design.inlet       = inlet;
design.inlet_pass1 = inlet_pass1;   % kept for diagnostics, not reported
design.outer       = outer;

% ---------------------------------------------------------------- geom --
g = cfg.opts.geom;
geoArgs = {'Krake',        g.Krake, ...
           'ShroudMethod', g.ShroudMethod, ...
           'Npts',         g.Npts, ...
           'ThicknessLaw', g.ThicknessLaw, ...
           'TaperRatio',   g.TaperRatio, ...
           'LEfrac',       g.LEfrac, ...
           'TEfrac',       g.TEfrac, ...
           'Verbose',      cfg.opts.verbose};
if ~isnan(g.tB1), geoArgs = [geoArgs, {'tB1', g.tB1}]; end
if ~isnan(g.tB2), geoArgs = [geoArgs, {'tB2', g.tB2}]; end
if cfg.opts.export.writeCSV
    geoArgs = [geoArgs, {'ExportDir', cfg.opts.export.dir}];
else
    geoArgs = [geoArgs, {'ExportDir', ''}];
end

geo = impellerGeometry(inlet, outer, cfg.r2, cfg.r1h, phi, geoArgs{:});
design.geom = geo;

% -------------------------------------------------------------- throat --
% Geometric throat from the 3D blade surfaces, choke mass flow (Casey &
% Robinson eqs 11.30-11.34), contraction ratio and choking-loss onset
% (Aungier eqs 5-31, 5-32), inducer stall indicator (Aungier eq 5-29).
% Computed for every design: the inlet sizing conserves mass at the leading
% edge only, so without this nothing checks the throat downstream of it.
if isfield(cfg.opts, 'throat') && cfg.opts.throat.enabled
    design.throat = impellerThroat(geo, inlet, outer.ZI_round, cfg.m_dot, ...
                        cfg.T0_1, cfg.P0_1, gas, design.duty.omega, ...
                        'Nlayers', cfg.opts.throat.Nlayers, ...
                        'ZetaMax', cfg.opts.throat.ZetaMax);
else
    design.throat = [];
end

% ------------------------------------------------------------ diffuser --
if strcmpi(cfg.diffuserType, 'vaneless')
    d = cfg.opts.diffuser;
    difArgs = {'alphaC2h', geo.alphaC2h, ...
               'b2',       geo.b2geo, ...
               'r3_r2',    d.r3_r2, ...
               'b3_b2',    d.b3_b2, ...
               'r5_r2',    d.r5_r2, ...
               'b5_b3',    d.b5_b3, ...
               'k',        d.k, ...
               'Nstep',    d.Nstep, ...
               'muRef',    gas.muRef, ...
               'TRef',     gas.TRef, ...
               'Cs',       gas.Cs, ...
               'gamma',    gas.gamma, ...
               'R',        gas.R, ...
               'cp',       gas.cp, ...
               'Verbose',  cfg.opts.verbose};
    if cfg.opts.export.writeCSV
        difArgs = [difArgs, {'ExportDir', cfg.opts.export.dir}];
    else
        difArgs = [difArgs, {'ExportDir', ''}];
    end
    design.diffuser = vanelessDiffuser(outer, cfg.r2, cfg.T0_1, cfg.P0_1, difArgs{:});
    design.exitSys  = [];
else
    % vaned diffuser + radial-to-axial bend + deswirl vanes (exitSystem.m)
    design.diffuser = [];
    design.exitSys  = exitSystem(outer, geo, cfg, outer.ZI_round);
end

% --------------------------------------------------------------- stage --
design.stage = stageBookkeeping(cfg, design.coeff, outer, design.diffuser, gas, ...
                                design.corr, design.exitSys);

% ------------------------------------------------------------ envelope --
design.envelope = checkEnvelope(design);

% -------------------------------------------------------------- export --
design.files = {};
if isfield(geo, 'files'), design.files = [design.files, geo.files]; end
if ~isempty(design.diffuser) && isfield(design.diffuser, 'files')
    design.files = [design.files, design.diffuser.files];
end
% Blade pressure/suction surfaces: thickness imposed normal to the blade
% MEAN surface per Aungier sec. 7.5, rather than left as a CAD instruction.
if cfg.opts.export.writeSurfaces
    sdir = '';
    if cfg.opts.export.writeCSV, sdir = cfg.opts.export.dir; end
    design.surface = bladeSurface(geo, ...
                                 'Nlayers',   cfg.opts.export.Nlayers, ...
                                 'ExportDir', sdir, ...
                                 'Name',      cfg.opts.export.name, ...
                                 'Verbose',   cfg.opts.verbose);
    design.files = [design.files, design.surface.files];
else
    design.surface = [];
end

if ~isempty(design.exitSys) && (cfg.opts.export.writeBladeGen || cfg.opts.export.writeCSV)
    design.files = [design.files, exportExitSystem(design.exitSys, geo, ...
                        cfg.opts.export.dir, cfg.opts.export.name, struct('tc', 0.08))];
end
if cfg.opts.export.writeBladeGen
    bgFiles = exportBladeGen(geo, outer.ZI_round, ...
                             'Dir',     cfg.opts.export.dir, ...
                             'Name',    cfg.opts.export.name, ...
                             'Verbose', cfg.opts.verbose);
    design.files = [design.files, bgFiles];
end

% --------------------------------------------------- convergence roll-up --
% One place to ask "did everything converge?", so callers (runTests, sweep)
% need not parse console output.
design.converged.outer = outer.converged;
if isfield(inlet, 'history') && isfield(inlet.history, 'converged')
    design.converged.inlet = inlet.history.converged;
else
    design.converged.inlet = true;   % module reports failure by warning
end
if ~isempty(design.diffuser)
    design.converged.diffuser = ~design.diffuser.choked;
else
    design.converged.diffuser = true;
end
design.converged.all = design.converged.inlet && design.converged.outer ...
                       && design.converged.diffuser;
end

% ======================================================================
function st = stageBookkeeping(cfg, c, outer, dif, gas, corr, exs)
% Station-by-station pressure ratio and efficiency. Efficiencies are always
% reported on the TRUE polytropic relation (polytropic.m), whatever
% opts.loss.headRelation was used to build P02, so legacy and corrected
% runs are compared on the same yardstick.
tau = outer.T02/cfg.T0_1;                     % adiabatic: T05 = T02
k   = gas.gamma/(gas.gamma - 1);
st.tau         = tau;
st.PR_target   = cfg.PR;                      % cycle requirement, STAGE exit
st.PR_imp      = outer.P02/cfg.P0_1;
st.eta_p_imp   = polytropic('eta', st.PR_imp, tau, gas, 'polytropic');
st.etaI        = outer.etaI;                  % Aungier eq (6-9), blade work
% Stage TARGET for a large machine (Aungier or Casey & Robinson), then
% corrected to this machine's size and clearance (physical part only; the
% calibration offset belongs to the analysis chain, not to the target).
a01 = sqrt(gas.gamma*gas.R*cfg.T0_1);
st.Mu2 = (2*pi*cfg.N/60*cfg.r2)/a01;
[st.eta_p_target_raw, tinfo] = stageTargetEta(cfg.opts.loss.stageTarget, c.phi, ...
                                   st.Mu2, cfg.impellerType, cfg.diffuserType);
st.targetSource = tinfo.source;
st.dEta_size    = corr.dEta_phys;
st.eta_p_target = st.eta_p_target_raw + st.dEta_size;
st.PR_target_corr = polytropic('PR', tau, st.eta_p_target, gas, 'polytropic');
st.dEta_implied = st.eta_p_imp - st.eta_p_target;   % loss the target leaves
                                                     % for the diffuser
if ~isempty(exs)
    st.PR_stage    = exs.PR_stage;
    st.eta_p_stage = polytropic('eta', st.PR_stage, tau, gas, 'polytropic');
    st.eta_s_stage = (st.PR_stage^(1/k) - 1)/(tau - 1);
    st.dEta_diffuser = st.eta_p_imp - st.eta_p_stage;
    st.dP0_diffuser  = 1 - exs.P0out/outer.P02;
    st.source = sprintf('analysis: impeller + vaned diffuser system to station %s', exs.stationOut);
elseif ~isempty(dif)
    st.PR_stage    = dif.PR_stage;
    st.eta_p_stage = polytropic('eta', st.PR_stage, tau, gas, 'polytropic');
    st.eta_s_stage = (st.PR_stage^(1/k) - 1)/(tau - 1);
    st.dEta_diffuser = st.eta_p_imp - st.eta_p_stage;   % what the march lost
    st.dP0_diffuser  = 1 - dif.P05/outer.P02;           % total-pressure loss
    st.source = 'analysis: impeller eta_I + vaneless diffuser march';
else
    % no diffuser model (vaned): the only stage estimate is the correlation
    st.PR_stage    = st.PR_target_corr;
    st.eta_p_stage = st.eta_p_target;
    st.eta_s_stage = (st.PR_stage^(1/k) - 1)/(tau - 1);
    st.dEta_diffuser = NaN;  st.dP0_diffuser = NaN;
    st.source = 'correlation: Aungier stage target (no diffuser model)';
end
st.PR_err = st.PR_stage/st.PR_target - 1;     % delivered vs required
st.eta_err_vs_target = st.eta_p_stage - st.eta_p_target;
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
