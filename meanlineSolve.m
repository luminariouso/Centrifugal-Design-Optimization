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
%
% INPUT     cfg from meanlineConfig (SI). OUTPUT design (SI, angles in rad
%           unless named _deg).
% ASSUMPTIONS  Steady, adiabatic outside the shaft work, calorically
%   perfect gas, one-dimensional mean flow with correlations for loss.
%   Total temperature is constant from the impeller tip outwards.
% NUMERICS  No iteration of its own. Every loop below it reports into
%   design.converged; design.converged.all is their logical AND.
% LIMITS    The efficiency of the impeller comes from a correlation in phi
%   plus the size correction. Blade shape, throat margin and incidence do
%   not feed back into it (docs/07, docs/09).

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

% ------------------------------------------- impeller (impellerChain) --
% Coefficients, inlet sizing, outer loop, size correction and the integer
% blade count, in one function shared with the mode-3 selector so that the
% selected and the solved design are the same calculation (ER-04, ER-05).
chn   = impellerChain(cfg);
inlet = chn.inlet;
outer = chn.outer;
phi   = chn.coeff.phi;

design.coeff            = chn.coeff;
design.coeff.psi_cycle  = dh/U2^2;     % cycle work coefficient (NOT I)
% Cycle/correlation consistency gate. Two independent routes to the
% enthalpy rise: duty-driven (what the target PR demands) and
% geometry-driven (what a wheel at this phi and U2 absorbs). A matched
% design is where they agree; everything downstream uses the Aungier side.
design.coeff.mismatch_pct = (dh - chn.coeff.dh_aungier)/chn.coeff.dh_aungier*100;
% Polytropic efficiency per eq (3.16), eta_p = mu_p*U2^2/dh. Only a
% faithful estimate once dh and dh_aungier agree -- with a large mismatch
% it can exceed unity, because numerator and denominator come from
% different machines. eta_p_corr is the mismatch-free alternative.
design.coeff.eta_p = chn.coeff.mu_p*U2^2/dh;
design.coeff.eta_p_valid = abs(design.coeff.mismatch_pct) <= 5;

design.corr        = chn.corr;
design.inlet       = inlet;
design.inlet_pass1 = chn.inlet_pass1;   % kept for diagnostics, not reported
design.outer       = outer;
design.outer_free  = chn.outer_free;    % real-valued ZI, for diagnostics
design.bladeCount  = chn.bladeCount;

% ---------------------------------------------------------------- geom --
% Built WITHOUT file output. Files are written at the end, and only for a
% design that passes the acceptance gate (REQ-034); the geometry call is
% deterministic, so the exported files are the geometry analysed here.
geoArgs = geometryArgs(cfg);
geo = impellerGeometry(inlet, outer, cfg.r2, cfg.r1h, phi, geoArgs{:}, 'ExportDir', '');
design.geom = geo;

% -------------------------------------- checks of the generated blade --
% Mean camberline length (Schiff App. C), incidence and leading-edge metal
% of the blade actually generated, and Aungier's incidence bound. These
% report; they change nothing.
Zb = outer.ZI_round;
design.checks.camber = meanStreamline(geo, Zb, 'Nchi', cfg.opts.geom.Nchi);
design.checks.camber.LBused = outer.LB;
design.checks.leadingEdge    = leadingEdgeIncidence(geo, inlet, Zb);
design.checks.incidenceLimit = incidenceLimit(inlet, inlet.i1_bar_deg*pi/180, gas, ...
                                              design.checks.leadingEdge.station(2).beta_real);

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

% Contraction ratio with the leading-edge area of the generated blade, next
% to the one impellerThroat forms with the requested blade angle. Reported
% only: th.CrRatio, which the 'aungier' choke criterion reads, is unchanged.
if ~isempty(design.throat)
    x = design.checks.leadingEdge.metal.ALE_real/design.throat.A_th;    % Aungier (5-31)
    design.checks.CrRatio_real = max(min(sqrt(x), 1 - (x - 1)^2), 0)*design.throat.A_th/design.throat.Astar;
    design.checks.throatRatios = throatRatios(design.throat, x, design.checks.CrRatio_real, cfg.opts.accept.choke);
end

% ------------------------------------------------------------ diffuser --
difArgs = {};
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
    % Impeller tip -> diffuser inlet on the geometric area (ER-08).
    design.tipTransition = impellerTipTransition(outer, geo.b2geo, cfg.r2, cfg.m_dot, ...
                                                 gas, cfg.opts.compat.diffuserInlet);
    design.diffuser = vanelessDiffuser(design.tipTransition, cfg.r2, cfg.T0_1, cfg.P0_1, ...
                                       difArgs{:}, 'ExportDir', '');
    % A march that reached meridional Mach 1 stopped short of r5: its last
    % point is NOT the diffuser exit (ER-10).
    design.diffuser.complete = ~design.diffuser.choked;
    design.exitSys  = [];
else
    % vaned diffuser + radial-to-axial bend + deswirl vanes (exitSystem.m)
    design.diffuser = [];
    design.exitSys  = exitSystem(outer, geo, cfg, outer.ZI_round);
    design.tipTransition = design.exitSys.tipTransition;
end

% --------------------------------------------------------------- stage --
design.stage = stageBookkeeping(cfg, design.coeff, outer, design.diffuser, gas, ...
                                design.corr, design.exitSys);

design.lossTrace = lossTrace(design);

% ------------------------------------------------------------ envelope --
design.envelope = checkEnvelope(design);

% --------------------------------------------------- convergence roll-up --
% Read from the fields the modules actually write (ER-03). Before
% 2026-12-20 the inlet flag was read from inlet.history.converged, a field
% iterateInletSizing never writes, so it defaulted to TRUE and a
% non-converged inlet was reported as converged.
cv.inletPass1 = logical(design.inlet_pass1.state.converged);
cv.inlet      = logical(inlet.state.converged);
cv.outerFree  = logical(design.outer_free.converged);
cv.outer      = logical(outer.converged);
cv.corr       = logical(design.corr.converged);
% Added 2026-12-27 (audit): the geometry has an iteration of its own (the
% shroud control point that sets the mid-passage area). It could stop at
% its limit unnoticed.
cv.geom       = logical(geo.shroudFit.converged);
if ~isempty(design.diffuser)
    cv.diffuser = logical(design.diffuser.complete);
elseif ~isempty(design.exitSys)
    cv.diffuser = logical(design.exitSys.marchesComplete);
else
    cv.diffuser = true;
end
% Added 2026-12-27: the blade-count search with the generated camber length.
% True when that option is off, because there is then nothing to converge.
cv.bladeCount = logical(design.bladeCount.converged);
cv.incidence  = logical(inlet.limitConverged);
cv.all = cv.inletPass1 && cv.inlet && cv.outerFree && cv.outer && cv.corr && cv.geom && ...
         cv.diffuser && cv.bladeCount && cv.incidence;
design.converged = cv;

% Results that rest on an unpublished reading of a source carry its name.
% The origin of a manual incidence is what the user declares:
%   opts.inlet.i1_basis = text            the user names the origin
%   opts.inlet.i1_basis = 'independent'   the user declares it owes nothing
%                                         to the D7 hypothesis
%   opts.inlet.i1_basis = ''              not declared. A notice says so.
% The size of a number proves no origin, so a value close to the
% hypothetical bound is NOT called a hypothesis (changed 2026-12-28).
% If it is not declared and sits on the bound (left side within 2e-4 of
% it, about 0.01 deg, requested or generated), the design is held as
% exploratory under design.undeclared until the user says where the number
% came from. A copy that no longer sits on a bound, like +8.98 deg, gives
% only the notice: naming the basis is the only complete record.
design.hypotheses = {};  design.experiments = {};  design.notices = {};  design.undeclared = {};
design.provenance = struct('incidence', incidenceSetting(cfg, inlet), 'thickness', thicknessBasis(cfg));
if strcmpi(cfg.opts.source.incidenceLimit, 'meridionalHypothesis')
    design.hypotheses{end+1} = 'incidence set by the meridional reading of Aungier (1995) eq (12)';
end
if isfield(inlet, 'experiment')
    x = inlet.experiment;
    if strcmp(x.target, 'd7bound')
        design.hypotheses{end+1} = 'generated incidence solved for the meridional reading of Aungier (1995) eq (12), bound updated at the final state';
    elseif strcmp(x.target, 'prescribed')
        design.experiments{end+1} = sprintf('requested incidence solved for a generated mean incidence of %.4g deg', x.target_deg);
    end
    if strcmp(x.law, 'generated')
        design.experiments{end+1} = 'inlet sized with the angles of the generated straight-line blade (derivation, docs/12)';
    end
end
basis = strtrim(cfg.opts.inlet.i1_basis);
ck    = design.checks.incidenceLimit.check(2);
onBound = cfg.opts.inlet.i1_bar_deg ~= 0 && ck.attainable && ...
          min(abs([ck.residualRequested, ck.residualGenerated])) < 2e-4*ck.rhs;
if strcmpi(basis, 'independent')
    if onBound, design.notices{end+1} = 'the manual incidence sits on the hypothetical bound; declared independent of it'; end
elseif ~isempty(basis)
    design.hypotheses{end+1} = ['manual incidence, basis: ' basis];
elseif strcmp(design.provenance.incidence.declared, 'not declared')
    design.notices{end+1} = sprintf('manual incidence %+.4g deg, origin not declared (opts.inlet.i1_basis)', cfg.opts.inlet.i1_bar_deg);
    if onBound
        design.undeclared{end+1} = ['manual incidence that sits on the hypothetical bound. That may be chance or a copy: ' ...
                                    'declare its origin (opts.inlet.i1_basis)'];
    end
end

% ---------------------------------------------------------- acceptance --
design.accept = acceptanceGate(design, cfg);

% -------------------------------------------------------------- export --
design.files = {};
design.surface = [];
% (surfaces write files only together with writeCSV)
wantFiles = cfg.opts.export.writeCSV || cfg.opts.export.writeBladeGen;
% A design that fails acceptance is never written where an accepted one
% goes (REQ-034). opts.accept.onFail:
%   'rejectedFolder' (default) files go to <dir>/REJECTED_<name>/ with a
%                    REJECTED_reasons.txt, so the geometry can still be
%                    inspected in BladeGen/CAD but cannot be mistaken for
%                    an accepted design
%   'none'           nothing is written
% An EXPLORATORY design (it rests on a hypothesis or an experiment,
% designStatus.m) is not an accepted one either. It passes the ordinary
% checks, so its files go to <dir>/EXPLORATORY_<name>/ with an
% EXPLORATORY_reasons.txt; onFail = 'none' writes nothing. So do those of a
% design whose incidence has an open question of origin (design.undeclared).
% opts.accept.requireForExport = false bypasses the gate entirely, but the
% note that names the hypothesis is still written.
eDir = cfg.opts.export.dir;
design.exportRejected    = false;
design.exportSuppressed  = false;
design.exportExploratory = false;
restsOn = [design.hypotheses, design.experiments, design.undeclared];
if wantFiles && cfg.opts.accept.requireForExport && design.accept.ok && ~isempty(restsOn)
    if strcmpi(cfg.opts.accept.onFail, 'none')
        design.exportSuppressed = true;
    else
        design.exportExploratory = true;
        eDir = fullfile(cfg.opts.export.dir, ['EXPLORATORY_' cfg.opts.export.name]);
    end
    warning('meanlineSolve:exploratory', 'meanlineSolve: EXPLORATORY design (%s). %s', strjoin(restsOn, '; '), ...
            ternary(design.exportSuppressed, 'No CAD/BladeGen files written.', ...
                    sprintf('Files written to %s, NOT to the accepted export folder.', eDir)));
end
if wantFiles && cfg.opts.accept.requireForExport && ~design.accept.ok
    if strcmpi(cfg.opts.accept.onFail, 'none')
        design.exportSuppressed = true;
    else
        design.exportRejected = true;
        eDir = fullfile(cfg.opts.export.dir, ['REJECTED_' cfg.opts.export.name]);
    end
    warning('meanlineSolve:acceptanceFailed', ...
            ['meanlineSolve: design FAILS acceptance (%s). %s'], ...
            strjoin(design.accept.failed, '; '), ...
            ternary(design.exportSuppressed, 'No CAD/BladeGen files written.', ...
                    sprintf('Files written to %s, NOT to the accepted export folder.', eDir)));
end
design.exportDir = eDir;
if design.exportSuppressed
    if cfg.opts.export.writeSurfaces          % analysis output, no files
        design.surface = bladeSurface(geo, 'Nlayers', cfg.opts.export.Nlayers, ...
                                     'ExportDir', '', 'Name', cfg.opts.export.name, ...
                                     'Verbose', false);
    end
else
    if design.exportRejected || (wantFiles && ~isempty(restsOn))
        design.files = [design.files, {writeRejectionNote(eDir, design, cfg)}];
    end
    if cfg.opts.export.writeCSV
        geoX = impellerGeometry(inlet, outer, cfg.r2, cfg.r1h, phi, geoArgs{:}, 'ExportDir', eDir);
        if isfield(geoX, 'files'), design.files = [design.files, geoX.files]; end
        if ~isempty(design.diffuser)
            difX = vanelessDiffuser(design.tipTransition, cfg.r2, cfg.T0_1, cfg.P0_1, ...
                                    difArgs{:}, 'ExportDir', eDir);
            design.files = [design.files, difX.files];
        end
    end
    % Blade pressure/suction surfaces: thickness imposed normal to the blade
    % MEAN surface per Aungier sec. 7.5, rather than left as a CAD instruction.
    if cfg.opts.export.writeSurfaces
        sdir = '';
        if cfg.opts.export.writeCSV, sdir = eDir; end
        design.surface = bladeSurface(geo, ...
                                     'Nlayers',   cfg.opts.export.Nlayers, ...
                                     'ExportDir', sdir, ...
                                     'Name',      cfg.opts.export.name, ...
                                     'Verbose',   cfg.opts.verbose);
        design.files = [design.files, design.surface.files];
    end
    if ~isempty(design.exitSys) && (cfg.opts.export.writeBladeGen || cfg.opts.export.writeCSV)
        design.files = [design.files, exportExitSystem(design.exitSys, geo, ...
                            eDir, cfg.opts.export.name, struct('tc', 0.08))];
    end
    if cfg.opts.export.writeBladeGen
        bgFiles = exportBladeGen(geo, outer.ZI_round, ...
                                 'Dir',     eDir, ...
                                 'Name',    cfg.opts.export.name, ...
                                 'Nlayers', cfg.opts.export.Nlayers, ...
                                 'TrailingEdge', cfg.opts.export.trailingEdge, 'Sections', cfg.opts.export.sections, ...
                                 'Verbose', cfg.opts.verbose);
        design.files = [design.files, bgFiles];
    end
end
end

% ======================================================================
function fn = writeRejectionNote(eDir, design, cfg)
% Plain-text record of why the exported geometry was rejected, or of the
% hypothesis or experiment it rests on, written next to the files so it
% travels with them.
if ~exist(eDir, 'dir'), mkdir(eDir); end
kind = ternary(design.exportRejected || ~design.accept.ok, 'REJECTED', 'EXPLORATORY');
fn = fullfile(eDir, [kind '_reasons.txt']);
fid = fopen(fn, 'w');
if fid < 0
    error('meanlineSolve: cannot write %s.', fn);
end
if strcmp(kind, 'REJECTED')
    fprintf(fid, 'REJECTED DESIGN -- this geometry FAILED the acceptance gate.\n');
else
    fprintf(fid, ['EXPLORATORY DESIGN -- it passes the ordinary checks but rests on the unpublished\n' ...
                  'assumptions or the open question below. It is not an accepted design and is kept out of the\n' ...
                  'ordinary ranking.\n']);
end
for k = 1:numel(design.hypotheses),  fprintf(fid, 'HYPOTHESIS: %s\n', design.hypotheses{k});  end
for k = 1:numel(design.experiments), fprintf(fid, 'EXPERIMENT: %s\n', design.experiments{k}); end
for k = 1:numel(design.undeclared),  fprintf(fid, 'NOT DECLARED: %s\n', design.undeclared{k});  end
fprintf(fid, 'Incidence setting: %s\nBlade thickness: %s\n', design.provenance.incidence.text, design.provenance.thickness);
le = design.checks.leadingEdge.station(2);  ck = design.checks.incidenceLimit.check;
fprintf(fid, 'Mean incidence: requested %+.3f deg, of the generated blade %+.3f deg\n', le.i_req*180/pi, le.i_real*180/pi);
for k = 1:numel(ck)
    fprintf(fid, 'Aungier (1995) eq (12), %s: needs %.4f; requested %.4f (%s), generated %.4f (%s)\n', ck(k).name, ck(k).rhs, ...
            ck(k).lhsRequested, ternary(ck(k).passRequested, 'met', 'NOT met'), ck(k).lhsGenerated, ternary(ck(k).passGenerated, 'met', 'NOT met'));
end
fprintf(fid, 'Case: %s   mode %d   r2 = %.4f mm   N = %.0f rpm   m_dot = %.4f kg/s\n', ...
        cfg.caseName, cfg.mode, cfg.r2*1000, cfg.N, cfg.m_dot);
fprintf(fid, 'Diffuser: %s   choke criterion: %s\n\n', cfg.diffuserType, cfg.opts.accept.choke);
fprintf(fid, '%-58s %14s  %-26s %s\n', 'check', 'value', 'limit', 'status');
for k = 1:numel(design.accept.items)
    it = design.accept.items(k);
    fprintf(fid, '%-58s %14.6g  %-26s %s   [%s]\n', it.name, it.value, it.limit, ...
            ternary(it.ok, 'pass', 'FAIL'), it.source);
end
fclose(fid);
end

% ======================================================================
function t = thicknessBasis(cfg)
% Where the blade thickness comes from. No alloy, process, tolerance or
% minimum finished thickness has been chosen, so no value here is a
% production choice. The basis is what the user or sourceOptions.m
% declares; it is not inferred from the numbers.
t = strtrim(cfg.opts.geom.thickness_basis);
if isempty(t)
    if isnan(cfg.opts.inlet.tB1) && isnan(cfg.opts.geom.tB1) && isnan(cfg.opts.geom.tB2)
        t = 'package default';
    else
        t = 'user values, basis not declared (opts.geom.thickness_basis)';
    end
end
t = [t '; not a production choice'];
end

% ======================================================================
function R = throatRatios(th, xGen, crGen, chk)
% Three ratios of throat capacity to need, side by side. All use the same
% flow-normal throat area A_th (3D minimum blade-to-blade distance, summed
% over the span) and the same sonic area A* (rothalpy at the mean inlet
% radius, blade speed at the rms radius of the throat).
%   geometric            A_th/A* = 1 + margin_geo, Casey & Robinson (2021)
%                        eqs 11.30-11.34. No blockage.
%   contracted, sizing   C_r A_th/A*, Aungier (2000) eq (5-31), p. 83, with
%                        the leading-edge area formed from the blade-angle
%                        law of the inlet sizing. Same as throat.CrRatio.
%   contracted, generated  the same with the angles of the generated surface
% C_r models the aerodynamic blockage of the throat; it is a correlation.
% unity = sonic in the respective model. 1.1 = onset of Aungier's choking
% loss, eq (5-32), used only if opts.accept.choke = 'aungier'.
R = struct('geometric', th.A_th/th.Astar, 'contractedSizing', th.CrRatio, 'contractedGenerated', crGen, ...
           'x_sizing', th.x_contraction, 'x_generated', xGen, 'Cr_sizing', th.Cr, ...
           'Cr_generated', max(min(sqrt(xGen), 1 - (xGen - 1)^2), 0), 'limb_sizing', limb(th.x_contraction), 'limb_generated', limb(xGen), ...
           'validSizing', th.CrValid, 'validGenerated', ~th.capBinding && xGen > 0 && xGen < 2, 'unity', 1, 'lossOnset', 1.1, 'governs', '');
switch lower(chk)
    case 'geometric', R.governs = 'geometric ratio > 1 (margin_geo > 0)';
    case 'aungier',   R.governs = 'contracted ratio, sizing law >= 1.1';
    otherwise,        R.governs = 'none, the choke check is off';
end
end

function t = limb(x)
if sqrt(x) <= 1 - (x - 1)^2, t = 'sqrt(x)'; else, t = '1-(x-1)^2'; end
end

% ======================================================================
function s = ternary(c, a, b)
if c, s = a; else, s = b; end
end

% ======================================================================
function A = acceptanceGate(design, cfg)
% Every limit evaluated on the FINAL state (REQ-034; external review
% ER-06, ER-10, ER-19). Each item: name, value, limit, ok, source. A limit
% the user has not set (Inf / 0 defaults) is listed as 'not set' and does
% not fail. An item that could not be evaluated (e.g. throat switched
% off) FAILS, because a design cannot be accepted on a check never run.
%
% Each item also has a KIND, read by designStatus.m:
%   'numerical'   a loop or march finished; if not, no number is usable
%   'evaluation'  a check the physics needs was actually run
%   'physical'    the flow can exist (choke, continuity)
%   'constraint'  a design rule or a limit set by the user
%   'hypothesis'  a criterion that rests on an unpublished reading. Shown
%                 only when the user switched it on, and NOT part of A.ok or
%                 A.failed: such a design is exploratory whatever it says
%                 (designStatus.m). A.hypothesisOK and .hypothesisFailed.
items = struct('kind', {}, 'name', {}, 'value', {}, 'limit', {}, 'ok', {}, 'source', {});
add = @(items, kind, n, v, l, ok, src) [items, struct('kind', kind, 'name', n, ...
          'value', v, 'limit', l, 'ok', logical(ok), 'source', src)];
cv = design.converged;
items = add(items, 'numerical', 'inlet sizing converged (both passes)', double(cv.inletPass1 && cv.inlet), ...
            '1', cv.inletPass1 && cv.inlet, 'iterateInletSizing, thesis eqs 3.54-3.59');
items = add(items, 'numerical', 'outer loop converged', double(cv.outerFree && cv.outer), '1', ...
            cv.outerFree && cv.outer, 'impellerOuterLoop, thesis Fig. 3.6');
items = add(items, 'numerical', 'size-correction fixed point converged', design.corr.residual, ...
            '< 1e-7', cv.corr, 'sizeCorrection / outer-loop coupling');
items = add(items, 'numerical', 'shroud mid-passage area converged', design.geom.shroudFit.residual, ...
            '|err| < 1e-10 m^2', cv.geom, 'impellerGeometry, Aungier sec 6.5');
if strcmpi(cfg.opts.source.camberLength, 'geometry')
    items = add(items, 'numerical', 'blade count converged with the generated camber length', ...
                design.checks.camber.LB - design.outer.LB, '|dL_B| < 1e-8 m', ...
                cv.bladeCount && abs(design.checks.camber.LB - design.outer.LB) < 1e-8, ...
                'impellerChain/convergeCount; Schiff figs 3.5, 3.6');
end
if strcmpi(cfg.opts.source.incidenceLimit, 'meridionalHypothesis') || strcmpi(cfg.opts.experiment.generatedTarget, 'D7bound')
    ck = design.checks.incidenceLimit.check(2);
    items = add(items, 'numerical', 'requested incidence converged on the hypothetical bound', ...
                double(cv.incidence), '1', cv.incidence, 'impellerChain/runInlet');
    items = add(items, 'hypothesis', 'requested incidence meets the hypothetical bound', ck.lhsRequested, ...
                sprintf('>= %.4f', ck.rhs), ck.passRequested, 'HYPOTHESIS on Aungier (1995) eq (12), not published');
    items = add(items, 'hypothesis', 'generated blade meets the hypothetical bound', ck.lhsGenerated, ...
                sprintf('>= %.4f', ck.rhs), ck.passGenerated, 'the same, with the surface tangent at the mean radius');
end
mt = design.checks.leadingEdge.metal;
items = add(items, 'constraint', 'leading-edge metal: inlet sizing = generated blade', ...
            max(abs([diff(mt.t_hub), diff(mt.t_shr)])), '< 1e-12 m', mt.consistent, ...
            'same thickness in Schiff (3.56) and in the blade (opts.inlet.tB1, opts.geom.tB1)');
items = add(items, 'constraint', 'blade rake balance found (K in [-0.4, 1])', double(design.geom.rakeFound), ...
            '1', design.geom.rakeFound, 'Aungier sec 6.5, eq 6-17');
items = add(items, 'constraint', 'blade loading at the integer count', design.bladeCount.BL, ...
            sprintf('<= BLmax = %.3g', design.bladeCount.BLmax), design.bladeCount.BLok, ...
            'thesis eqs 3.32-3.33 (Aungier blade loading)');

% impeller throat / choke
th = design.throat;  chk = lower(cfg.opts.accept.choke);
if strcmp(chk, 'off')
    items = add(items, 'evaluation', 'impeller throat (not required)', NaN, 'off', true, 'opts.accept.choke');
elseif isempty(th)
    items = add(items, 'evaluation', 'impeller throat evaluated', NaN, 'opts.throat.enabled', false, ...
                'cannot accept a design whose throat was not checked');
elseif strcmp(chk, 'geometric')
    items = add(items, 'physical', 'impeller geometric throat passes the design flow', th.margin_geo, ...
                '> 0', th.margin_geo > 0, 'Casey & Robinson eqs 11.30-11.34');
else
    items = add(items, 'constraint', 'impeller contracted throat clears choking-loss onset', th.CrRatio, ...
                '>= 1.1', th.CrValid && th.CrRatio >= 1.1, 'Aungier eqs 5-31, 5-32');
end

% user-set hard limits (opts.designPoint), evaluated on the final state
dpo = cfg.opts.designPoint;
if isfinite(dpo.r2max)
    items = add(items, 'constraint', 'r2 <= r2max', cfg.r2, sprintf('%.6g m', dpo.r2max), ...
                cfg.r2 <= dpo.r2max*(1 + 1e-9), 'opts.designPoint.r2max');
end
if isfinite(dpo.Nmax)
    items = add(items, 'constraint', 'N <= Nmax', cfg.N, sprintf('%.6g rpm', dpo.Nmax), ...
                cfg.N <= dpo.Nmax*(1 + 1e-9), 'opts.designPoint.Nmax');
end
if isfinite(dpo.M1s_max)
    items = add(items, 'constraint', 'inducer shroud relative Mach', design.inlet.state.M1s_rel, ...
                sprintf('<= %.3g', dpo.M1s_max), design.inlet.state.M1s_rel <= dpo.M1s_max, ...
                'opts.designPoint.M1s_max');
end
if dpo.deHaller_min > 0
    items = add(items, 'constraint', 'impeller de Haller W2/W1', design.outer.deHaller, ...
                sprintf('>= %.3g', dpo.deHaller_min), design.outer.deHaller >= dpo.deHaller_min, ...
                'opts.designPoint.deHaller_min');
end

% PR: a requirement only where it is matched (mode 3 with the trim); in
% modes 1/2 PR is an output and PR_err is reported, not enforced.
if cfg.mode == 3 && isfield(cfg, 'designPoint') && isfield(cfg.designPoint, 'trim') ...
        && cfg.designPoint.trim.applied
    items = add(items, 'constraint', 'stage PR matches PR_target', design.stage.PR_err, ...
                sprintf('|err| < %.3g', dpo.matchTol), abs(design.stage.PR_err) < dpo.matchTol, ...
                'opts.designPoint.matchTol');
end

% mass flow handed to the diffuser on its geometric area (REQ-033)
tt = design.tipTransition;
items = add(items, 'physical', 'diffuser inlet continuity rho*Cm*A/mdot', tt.Q_out, '1 +/- 0.001', ...
            abs(tt.Q_out - 1) < 1e-3, 'mass conservation, impeller tip -> diffuser (ER-08)');

% diffuser / exit system
if ~isempty(design.diffuser)
    items = add(items, 'physical', 'vaneless march reached r5 (not choked)', double(design.diffuser.complete), ...
                '1', design.diffuser.complete, 'thesis ch. 6; ER-10');
elseif ~isempty(design.exitSys)
    ex = design.exitSys;
    items = add(items, 'physical', 'exit-system marches complete (gap, extension)', double(ex.marchesComplete), ...
                '1', ex.marchesComplete, 'thesis ch. 6 march; ER-10');
    items = add(items, 'physical', 'vane throat not choked', ex.vd.CrRatio, '> 1', ~ex.choked, ...
                'Aungier eqs 5-31, 5-32: C_r*A_th/A* = 1 is sonic');
    items = add(items, 'constraint', 'vane throat clears choking-loss onset', ex.vd.CrRatio, ...
                sprintf('>= %.3g', cfg.opts.vaned.CrMin), ex.chokeTargetMet, ...
                'Aungier (5-32), sec 6.3 / 9.4');
    items = add(items, 'constraint', 'vane sizing found L <= Lmax within r4max', double(ex.vd.sizingFeasible), ...
                '1', ex.vd.sizingFeasible, 'Aungier sec 6.7, (9-12)');
    items = add(items, 'constraint', 'vane divergence and loading limits', double(ex.vd.limitsOK), '1', ...
                ex.vd.limitsOK, 'Aungier (9-11), (9-12): 2theta_c <= 11 deg, L <= 1/3');
    items = add(items, 'constraint', 'gas path inside the casing', ex.rOuterMax, ...
                sprintf('<= %.6g m', cfg.opts.casing.rmax), ex.fitsCasing, 'opts.casing.rmax');
    if ~isempty(ex.bend)
        items = add(items, 'physical', 'bend area check', double(ex.bend.areaCheckOK), '1', ...
                    ex.bend.areaCheckOK, 'Aungier (5-54)');
    end
    if ~isempty(ex.deswirl)
        items = add(items, 'constraint', 'combustor inlet swirl and Mach', ex.deswirl.M6, ...
                    sprintf('M6 <= %.3g, swirl <= %g deg', cfg.opts.deswirl.M6max, ...
                            cfg.opts.deswirl.swirlMax), ex.deswirl.combustorOK, ...
                    'C&R sec 1.5.1 (REQ-011)');
        items = add(items, 'constraint', 'deswirl diffusion factor', max([ex.deswirl.rows.DF]), '<= 0.65', ...
                    ex.deswirl.allRowsDFok, 'Saravanamuttoo (5.7); C&R 7.5.10');
    end
end

A.items  = items;
hyp      = strcmp({items.kind}, 'hypothesis');
A.ok     = all([items(~hyp).ok]);
A.failed = {items(~[items.ok] & ~hyp).name};
A.reasons = A.failed;
A.hypothesisOK     = all([items(hyp).ok]);        % true when none applies
A.hypothesisFailed = {items(~[items.ok] & hyp).name};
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
