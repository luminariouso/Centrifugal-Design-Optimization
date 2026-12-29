function pass = runTests(varargin)
% RUNTESTS  Regression harness for the design package.
%
%   runTests                 % run all checks against stored references
%   runTests('Update',true)  % write the baseline of the defaults, only if the
%                            % file does not exist (writeReference.m)
%   runTests('Mode3',false)  % skip the (slower) mode-3 stage-PR trim test
%   runTests('FixtureDir',d) % read the baselines from folder d (used by
%                            % testInletChecks with damaged temporary copies)
%
% A comparison run never writes a baseline (since 2026-12-28). A missing
% file, case or field, or a value that is not a finite real number on either
% side, is a FAILURE (compareReference.m, loadReference.m). Before, a missing
% file was created or skipped, a missing case was skipped, and a NaN passed
% because NaN > tol is false.
%
% testReference_legacy.mat holds the pre-2026-11-24 baseline. It is never
% overwritten: the legacy-reproduction check runs both cases with
% opts.loss = 'stage' + 'thesis' and must match it, proving the loss
% bookkeeping change is the ONLY thing that moved the new baseline.
%
% Two kinds of check:
%   (a) INVARIANTS -- relationships that must hold for any valid design,
%       independent of the numbers. These encode the four documented
%       physics corrections, so a regression that reintroduces one of them
%       fails here even if nobody remembers why the line was written.
%   (b) REFERENCE VALUES -- the converged results for both validation
%       cases, compared to a stored baseline within tolerance. These catch
%       changes that are internally consistent but move the answer.
%
% Re-baseline ONLY when a change is intended and understood; the diff
% printed on failure tells you what moved. The new values go to a NEW file.
%
% FIXTURES (all MATLAB-readable binary since 2026-12-20, ER-12)
%   testReference_thesis.mat      package defaults, D1 to D4 (docs/13)
%   testReference_mode3.mat       Mode 3, defaults and legacy formulation
%                                 (verification/mode3Reference.m)
%   testReference.mat             defaults from 2026-12-20 to docs/13; frozen,
%                                 reproduced with the legacy formulation
%   testReference_2026-12-05.mat  5 Dec package; reproduced with the legacy
%                                 formulation and every opts.compat switch 'legacy'
%   testReference_2026-11-24.mat  the same with the corrections off
%   testReference_legacy.mat      pre-2026-11-24; the same with the old loss switches
% The frozen fixtures prove that each correction is the ONLY thing that
% moved its numbers. 'Legacy formulation' means the five fields that
% sourceOptions('legacy') sets; every comparison reads them back from the
% finished configuration (formulationOf.m) and fails if they are not as named.
%
% WHAT THE CHECKS PROVE (docs/06 keeps these apart)
%   code verification     formulae against worked values and exact limits
%   regression            today's numbers equal a stored earlier run. This
%                         shows nothing moved. It is NOT validation.
%   design checks         lines marked DESIGN report the state of the
%                         design, not of the code. Both cases FAIL the throat
%                         check; the failure is genuine and is kept visible.
%   No test here compares with experiment. None is available for either case.
% INPUT/OUTPUT  options above; returns pass (logical). Tolerance 1e-6
%   relative on stored values, 1e-12 for the 5 Dec reproduction; Mode 3 see
%   mode3Reference.m. The last line 'COMPLETED runTests' shows that the
%   suite ran to its end (verification/suiteEvidence.m).

p = inputParser;
p.addParameter('Update', false);
p.addParameter('Tol', 1e-6);      % relative
p.addParameter('Mode3', true);
p.addParameter('FixtureDir', '');
p.parse(varargin{:});
doUpdate = p.Results.Update;
tol      = p.Results.Tol;

fx = p.Results.FixtureDir;
if doUpdate && ~isempty(fx), error('runTests: Update writes the real baseline; do not combine it with FixtureDir.'); end
refFile = fullfile(fx, 'testReference_thesis.mat');    % the defaults
m3File  = fullfile(fx, 'testReference_mode3.mat');     % Mode 3, both formulations
if doUpdate && exist(refFile, 'file') == 2 && exist(m3File, 'file') == 2
    error('runTests: %s and %s exist. A stored baseline is never replaced.', refFile, m3File);
end
addpath(fullfile(fileparts(mfilename('fullpath')), 'verification'));
deg = 180/pi;
cases = {'jetcat','nasa'};
legacySource = sourceOptions('legacy');                % the five old forms of D1 to D4
% every 2026-12-20 correction switched back to the 5 Dec behaviour as well
legacyCompat = [legacySource, {'opts.compat.shroudSpline',  'legacy', ...
                'opts.compat.bladeCount',    'legacy', ...
                'opts.compat.selector',      'legacy', ...
                'opts.compat.diffuserInlet', 'legacy'}];

results = struct();
pass = true;

fprintf('\n=== REGRESSION TESTS ===\n');

% Overrides of duty/geometry must win over a built-in model in every mode;
% sensitivityStudy depends on it (mode 1 used to drop them silently).
fprintf('\n[config]\n');
cOv = meanlineConfig(1, 'model', 'jetcat', 'N', 70000, 'r2', 0.06, 'm_dot', 0.8);
pass = check(pass, 'mode-1 overrides of N, r2, m_dot reach cfg', ...
             cOv.N == 70000 && cOv.r2 == 0.06 && cOv.m_dot == 0.8);
cDef = meanlineConfig(1, 'model', 'jetcat');
pass = check(pass, 'mode-1 model defaults unchanged without overrides', ...
             cDef.N == 80000 && abs(cDef.r2 - 0.0635) < 1e-12 && cDef.m_dot == 0.9);
bad = false;
try, meanlineConfig(3, 'model', 'jetcat', 'opts.compat.selector', 'legacy'); catch, bad = true; end
pass = check(pass, 'mode 3: the old selector is refused with the new formulation (it sizes with the old one)', bad);

for ci = 1:numel(cases)
    name = cases{ci};
    fprintf('\n[%s]\n', name);

    cfg = meanlineConfig(1, 'model', name, ...
                         'opts.export.writeCSV',      false, ...
                         'opts.export.writeBladeGen', false);
    design = meanlineSolve(cfg);
    pass = check(pass, 'effective formulation of the defaults: thesis (D1 to D4, all five fields)', ...
                 strcmp(formulationOf(design.cfg), 'thesis'));

    in = design.inlet;  o = design.outer;  g = design.geom;  c = design.coeff;

    % ---------------- (a) invariants ----------------
    % 1. Endwall incidence ratio is Aungier's 0.25, not 4 (the corrected
    %    value; 4 contradicted the printed 1-0.75f denominator).
    pass = check(pass, 'incidence ratio i1s/i1h = 0.25', ...
                 abs(in.i1s/in.i1h - 0.25) < 1e-6);

    % 2. Backsweep must be NEGATIVE. The printed eq 3.29 sign gives a
    %    forward-swept wheel, which contradicts the Euler equation.
    pass = check(pass, 'beta2 is backswept (negative)', o.beta2 < 0);

    % 3. Blade loading. The free (real-valued) ZI is solved from
    %    BL = BLmax, so there BL == BLmax by construction; at the integer
    %    count actually built, BL <= BLmax (ER-05: round() could exceed it).
    pass = check(pass, 'free ZI: BL == BLmax by construction', ...
                 abs(design.outer_free.BL - cfg.opts.outer.BLmax) < 1e-3);
    pass = check(pass, 'integer ZI: BL <= BLmax (ER-05)', ...
                 o.BL <= cfg.opts.outer.BLmax*(1 + 1e-6));
    pass = check(pass, 'ZI is an integer, the smallest meeting BLmax (ceil, or +1)', ...
                 o.ZI == round(o.ZI) && o.ZFixed && ...
                 any(o.ZI == ceil(design.outer_free.ZI*(1 - 1e-6)) + [0 1]));
    pass = check(pass, 'inlet sized at the same integer ZI as the outer loop', ...
                 in.ZI == o.ZI);

    % 4. Offset shroud reproduces eq 3.60 exit width exactly.
    b2_360 = o.A2/(2*pi*cfg.r2 - o.ZI_round*g.tB2/cos(o.beta2));
    pass = check(pass, 'b2geo reproduces eq 3.60', ...
                 abs(g.b2geo - b2_360)/b2_360 < 1e-6);

    % 5. Hub contour reaches the impeller tip.
    pass = check(pass, 'hub contour endpoint at (dzI, r2)', ...
                 abs(g.hub_z(end) - g.dzI) < 1e-9 && abs(g.hub_r(end) - cfg.r2) < 1e-9);

    % 6. Shroud anchors at the inlet shroud radius.
    pass = check(pass, 'shroud anchors at (0, r1s)', ...
                 abs(g.shr_z(1)) < 1e-6 && abs(g.shr_r(1) - in.r1s) < 1e-6);

    % 7. Blade-angle cubic satisfies its own boundary conditions
    %    (guards the eq 3.36 coefficient correction).
    pass = check(pass, 'hub blade cubic endpoints', ...
                 abs(g.beta_h(1) - in.beta1h) < 1e-9 && ...
                 abs(g.beta_h(end) - o.beta2) < 1e-9);

    % 7b. The shroud meridional contour must not fold back on itself.
    %     The 'offset' construction could drive the shroud station
    %     BACKWARDS in z (dz < 0) through the axial-to-radial knee; the
    %     curve then doubles back and BladeGen renders the reversal as a
    %     spike. This reached CAD on 2026-11-11 before being caught, which
    %     is exactly what this assertion exists to prevent recurring.
    pass = check(pass, 'shroud contour monotonic in z (no fold)', ...
                 all(diff(g.shr_z) >= 0));

    % 7c. A folded contour also shows up as a near-zero step length. Guard
    %     the smoothness directly: no station may be shorter than a tenth
    %     of the median step.
    dsShr = hypot(diff(g.shr_z), diff(g.shr_r));
    pass = check(pass, 'no collapsed shroud station (step > median/10)', ...
                 min(dsShr) > median(dsShr)/10);

    % 8. Aungier design constraints.
    pass = check(pass, 'b/Rc <= 0.5 (Aungier sec 6.5)', g.bRc <= 0.5);
    pass = check(pass, '|rake| < 15 deg (Aungier sec 6.5)', ...
                 max(abs([g.rakeLE g.rakeTE]))*deg < 15);

    % 9. Everything converged -- read from the fields the modules write
    %    (ER-03: the inlet flag used to default to true).
    pass = check(pass, 'all loops converged', design.converged.all);
    pass = check(pass, 'inlet flags come from state.converged (ER-03)', ...
                 design.converged.inlet == in.state.converged && ...
                 design.converged.inletPass1 == design.inlet_pass1.state.converged);

    % 9b. Diffuser inlet continuity on the geometric area (ER-08, REQ-033).
    tt = design.tipTransition;
    pass = check(pass, 'diffuser inlet continuity rho*Cm*2*pi*r2*b2geo = mdot (ER-08)', ...
                 abs(tt.Q_out - 1) < 1e-9);
    pass = check(pass, 'impeller-tip mixing loses total pressure (dP0 >= 0)', tt.dP0 >= 0);
    pass = check(pass, 'mixed-out state keeps angular momentum and T0', ...
                 abs(tt.Cu - o.Cu2) < 1e-9 && abs(tt.T02 - o.T02) < 1e-9);

    % 9c. The acceptance gate ran and every item carries its source.
    pass = check(pass, 'acceptance gate evaluated with sources (REQ-034)', ...
                 isfield(design,'accept') && numel(design.accept.items) >= 6 && ...
                 all(~cellfun(@isempty, {design.accept.items.source})));

    % 10. Correlation efficiency is a function of phi alone, so it must
    %     equal mu_p/I exactly.
    pass = check(pass, 'eta_p_corr == mu_p/I', ...
                 abs(c.eta_p_corr - c.mu_p/c.I) < 1e-12);

    % 11. Thickness law: the default 'schiff' must reproduce the thesis's
    %     piecewise-linear law BIT-FOR-BIT, so adding the law machinery
    %     cannot have moved any previously-reported result.
    thRef = g.tB1 + (g.tB2 - g.tB1)*min(g.zeta/g.thickness.LEfrac, 1);
    pass = check(pass, 'schiff law bit-identical to thesis eq', ...
                 strcmpi(g.thickness.law,'schiff') && ...
                 max(abs(g.thick - thRef)) == 0);

    % 12. Span-effective thickness is the exact mean of the two sections
    %     (exact, not approximate, for a linear spanwise distribution).
    pass = check(pass, 'tB_eff == mean(hub, shroud)', ...
                 max(abs(g.thick - 0.5*(g.thick_hub + g.thick_shr))) < 1e-15);

    % 13. Thickness is strictly positive everywhere -- a zero-thickness
    %     station would make the blockage term vanish and the blade surface
    %     degenerate.
    pass = check(pass, 'thickness > 0 at every station', ...
                 min([g.thick_hub; g.thick_shr]) > 0);

    % 14. Tip distortion must use Aungier's 0.022 ln(phi) coefficient, not
    %     the thesis's 0.22. Guarded by its physical consequence: the
    %     implied tip blockage B2 = 1 - 1/lambda must be in a credible
    %     band. The typo puts it at 37.6%.
    B2_tip = 1 - 1/o.lambda;
    pass = check(pass, 'tip blockage B2 within 5-25% (lambda coef 0.022)', ...
                 B2_tip > 0.05 && B2_tip < 0.25);

    % 15. The Wiesner slip correlation has a validity limit (Aungier
    %     eq 4-9). Assert the check ran and that the design either sits
    %     inside the limit or was corrected per eq (4-10).
    pass = check(pass, 'Wiesner radius-ratio limit evaluated', ...
                 isfield(o,'epsLim') && isfinite(o.epsLim));
    pass = check(pass, 'eps within limit, or slip corrected', ...
                 o.epsRatio <= o.epsLim || o.slipCorrected);

    % 16. With a vaneless diffuser the eq (6-1)/(6-2) efficiency penalty
    %     must have been applied, i.e. eta_p must sit BELOW the raw
    %     vaned-diffuser value mu_p_VD/I.
    if strcmpi(cfg.diffuserType,'vaneless')
        muVD = 0.59 + 0.7*c.phi - 7.5*c.phi^2 - 0.00025/c.phi;   % unshrouded
        if strcmpi(cfg.impellerType,'unshrouded') || strcmpi(cfg.impellerType,'open')
            pass = check(pass, 'vaneless efficiency penalty applied', ...
                         c.eta_p_corr < muVD/c.I - 1e-6);
        end
    end

    % 17. Blade surfaces: the gap between the pressure and suction sheets
    %     must equal the intended thickness, and the offset direction must
    %     be normal to BOTH the mean-line tangent and the line element
    %     (Aungier sec. 7.5). These catch any future change to the surface
    %     construction that quietly stops being a true normal offset.
    if isfield(design,'surface') && ~isempty(design.surface)
        sf = design.surface;
        dGap = 0; dOrtho = 0;
        for iL = 1:numel(sf.f)
            P = sf.pres_xyz(:,:,iL);  Q = sf.suct_xyz(:,:,iL);
            dGap = max(dGap, max(abs(vecnorm(P-Q,2,2) - sf.t_layer(:,iL))));
            nn = sf.normal(:,:,iL);
            dOrtho = max(dOrtho, abs(max(vecnorm(nn,2,2)) - 1));
        end
        pass = check(pass, 'surface gap == intended thickness', dGap < 1e-12);
        pass = check(pass, 'surface normals are unit length',   dOrtho < 1e-12);
        pass = check(pass, 'surface thickness > 0',             sf.minThick > 0);
    end

    % 18. Throat and choke (impellerThroat.m on throatGeometry.m).
    if isfield(design,'throat') && ~isempty(design.throat)
        th = design.throat;

        % 18a. The throat must be found strictly inside the search window;
        %      on the cap it has not been located at all.
        pass = check(pass, 'throat found inside ZetaMax window', ~th.capBinding);

        % 18b. Throat width positive and below the local pitch everywhere.
        pitchL = 2*pi*th.r_mid/th.Z;
        pass = check(pass, 'throat width in (0, pitch) on every layer', ...
                     all(th.width > 0) && all(th.width < pitchL));

        % 18c. INDEPENDENT check of the choke relation. The closed form,
        %      C&R eq (11.33), must equal the numerical maximum over W of
        %      rho(W)*W*A on the same streamline (rothalpy + isentropic).
        %      Built here from first principles, not via the module.
        gm  = cfg.gas.gamma;  cpg = cfg.gas.cp;
        r01 = cfg.P0_1/(cfg.gas.R*cfg.T0_1);
        mW  = @(W) r01*(((th.Irot + 0.5*th.u_rms^2 - 0.5*W.^2)/cpg)/cfg.T0_1) ...
                   .^(1/(gm-1)).*W*th.A_th;
        Wcap = sqrt(2*(th.Irot + 0.5*th.u_rms^2));      % static T -> 0
        [~, fneg] = fminbnd(@(W) -mW(W), 0, Wcap, optimset('TolX', 1e-10));
        pass = check(pass, 'choke flow = max_W rho*W*A (C&R 11.33 vs numeric)', ...
                     abs(-fneg - th.mdot_choke_geo)/th.mdot_choke_geo < 1e-6);

        % 18d. INDEPENDENT check of the throat geometry: brute-force minimum
        %      distance between the two blade outlines on the mid layer,
        %      each resampled densely along arc length. throatGeometry uses
        %      exact vertex-to-segment distances instead; the two must agree.
        Lm  = ceil(th.Nlayers/2);
        sfT = bladeSurface(g, 'Nlayers', th.Nlayers, 'ExportDir', '', 'Verbose', false);
        kz  = find(g.zeta(:) <= cfg.opts.throat.ZetaMax + 1e-12);
        o0  = [sfT.pres_xyz(kz,:,Lm); flipud(sfT.suct_xyz(kz,:,Lm)); sfT.pres_xyz(kz(1),:,Lm)];
        dt  = 2*pi/th.Z;
        o1  = ([cos(dt) -sin(dt) 0; sin(dt) cos(dt) 0; 0 0 1]*o0.').';
        bf  = bruteMinDist(resampleArc(o0, 1500), resampleArc(o1, 1500));
        pass = check(pass, 'throat width = brute-force min distance (mid layer, <0.5%)', ...
                     abs(bf - th.width(Lm))/th.width(Lm) < 5e-3);

        % 18e. If the throat is not choked, W_th must satisfy continuity.
        if isfinite(th.Wth)
            pass = check(pass, 'W_th satisfies continuity on the contracted throat', ...
                abs(mW(th.Wth)*th.A_eff/th.A_th - cfg.m_dot)/cfg.m_dot < 1e-6);
        end

        % 18f. DESIGN CRITERION, not a code check: the design flow must pass
        %      the geometric throat. Fails for both validation cases at
        %      present -- the generated blade thickens to ~2x before the
        %      throat. Left failing deliberately, like b/Rc was, until the
        %      geometry is fixed (thickness law / splitters).
        pass = check(pass, 'DESIGN: flow passes geometric throat (margin > 0)', ...
                     th.margin_geo > 0);
    end

    % 19. Loss bookkeeping (2026-11-24). The impeller tip must carry the
    %     IMPELLER head eta_I*I_B (Aungier eq 6-9), on the true polytropic
    %     relation, with T02 from the total work I.
    st  = design.stage;
    tau = o.T02/cfg.T0_1;
    pass = check(pass, 'T02 from total work I (eq 3.3)', ...
                 abs(cfg.gas.cp*(o.T02 - cfg.T0_1) - c.I*design.duty.U2^2) ...
                 < 1e-9*c.I*design.duty.U2^2);
    pass = check(pass, 'impeller-exit P02 carries eta_I*I_B/I + correction (Aungier 6-9)', ...
                 abs(polytropic('eta', o.P02/cfg.P0_1, tau, cfg.gas, 'polytropic') ...
                     - ((0.95 - 0.0005/c.phi)*c.I_B/c.I + design.corr.applied)) < 1e-12);
    % 20. The diffuser is adiabatic and can only LOSE total pressure, so the
    %     stage efficiency must sit below the impeller's.
    if ~isempty(design.diffuser)
        pass = check(pass, 'diffuser loses total pressure (P05 < P02)', ...
                     design.diffuser.P05 < o.P02);
        pass = check(pass, 'eta_p,stage < eta_p,impeller', st.eta_p_stage < st.eta_p_imp);
        pass = check(pass, 'stage PR is the diffuser-exit PR', ...
                     st.PR_stage == design.diffuser.PR_stage);
    end
    % 21. polytropic.m round trip, both relations.
    rt = [polytropic('eta', polytropic('PR', 1.7, 0.85, cfg.gas, 'polytropic'), 1.7, cfg.gas, 'polytropic'), ...
          polytropic('eta', polytropic('PR', 1.7, 0.85, cfg.gas, 'thesis'), 1.7, cfg.gas, 'thesis'), ...
          polytropic('tau', polytropic('PR', 1.7, 0.85, cfg.gas, 'polytropic'), 0.85, cfg.gas, 'polytropic')];
    pass = check(pass, 'polytropic.m round trip (PR<->eta<->tau)', ...
                 max(abs(rt - [0.85 0.85 1.7])) < 1e-12);

    % 22. Size / Reynolds / clearance correction (2026-11-25).
    kc = design.corr;
    pass = check(pass, 'correction fixed point converged', kc.passes < 6);
    pass = check(pass, 'applied correction == Re + clearance + calibration', ...
                 abs(kc.applied - (kc.dEta_Re + kc.dEta_cl + kc.dEta_calib)) < 1e-6);
    pass = check(pass, 'small machine is penalised (dEta_Re < 0 for D2 < Dref)', ...
                 kc.dEta_Re < 0);
    pass = check(pass, 'eta_p,imp = eta_I*I_B/I + applied correction', ...
                 abs(design.stage.eta_p_imp - ((0.95-0.0005/c.phi)*c.I_B/c.I + kc.applied)) < 1e-10);
    % 23. Validity envelope ran and carries its sources.
    pass = check(pass, 'validity envelope evaluated', isfield(design,'envelope') && ...
                 numel(design.envelope.items) >= 10 && all(~cellfun(@isempty, {design.envelope.items.source})));

    % ---------------- (b) reference values ----------------
    results.(name) = refFields(design);
end

% ---------------- correction formulae (case-independent) ----------------
fprintf('\n--- correction and target formulae ---\n');
gasA = gasProperties('air');
% C&R: smooth surface at chord Re = 1e7 is the reference cd = 0.012
cdRef = 0.544/(-log10(12.5/1e7))^2.15;
pass = check(pass, 'C&R eq 10.23: cd(Re=1e7, smooth) = 0.012 (+-1%)', abs(cdRef/0.012 - 1) < 0.01);
% the reference machine itself must get no correction
copt = struct('enabled', true, 'Ra', 1.6e-6, 'clearance', 0.4e-3, 'Dref', 0.3, ...
              'epsRef', 0.4e-3, 'Kcl', -0.3, 'dEta', 0, 'open', true);
scR = sizeCorrection(0.1, 250, 280, 1.1, 0.15, 0.015, 0.3, gasA, copt);
pass = check(pass, 'reference machine gets zero correction', abs(scR.dEta) < 1e-14);
% C&R eq 10.55 peak and Mach penalty
pass = check(pass, 'C&R eq 10.55: eta = 0.86 at phi_t1 = 0.08, Mu2 < 0.8', ...
             abs(stageTargetEta('caseyRobinson', 0.08*4/pi, 0.7, 'open', 'vaneless') - 0.86) < 1e-12);
pass = check(pass, 'C&R eq 10.55: Mach penalty lowers eta above Mu2 = 0.8', ...
             stageTargetEta('caseyRobinson', 0.1, 1.4, 'open', 'vaneless') < ...
             stageTargetEta('caseyRobinson', 0.1, 0.8, 'open', 'vaneless'));
% specified work equal to Aungier's value must reproduce the correlation run
cfgW = meanlineConfig(1, 'model', 'jetcat', 'opts.export.writeCSV', false, ...
           'opts.export.writeBladeGen', false, 'opts.export.writeSurfaces', false, ...
           'opts.throat.enabled', false);
wsW = warning('off','all');  dW0 = meanlineSolve(cfgW);
cfgW1 = meanlineConfig(1, 'model', 'jetcat', 'opts.export.writeCSV', false, ...
           'opts.export.writeBladeGen', false, 'opts.export.writeSurfaces', false, ...
           'opts.throat.enabled', false, 'opts.work.mode', 'specified', ...
           'opts.work.I_B', dW0.coeff.I_B);
dW1 = meanlineSolve(cfgW1);  warning(wsW);
pass = check(pass, 'specified I_B = Aungier I_B reproduces the correlation run', ...
             abs(dW1.stage.PR_stage/dW0.stage.PR_stage - 1) < 1e-10);

% ---------------- vaned diffuser + radial-to-axial exit system (2026-11-25) ----------------
fprintf('\n--- vaned diffuser / bend / deswirl ---\n');
% formula checks against the printed sources
K2at11 = 11*(1 - 11/22)/125;                          % Aungier (9-14), C_theta = 1
pass = check(pass, 'Aungier (9-14): K2 = 0.044 at 2theta_c = 11 deg (Fig 9-2 value)', ...
             abs(K2at11 - 0.044) < 1e-12);
mC = (0.23 + 0.1*28.63/50)*sqrt(0.9);                 % Saravanamuttoo worked example
pass = check(pass, 'Carter (5.29): delta = 0.273*theta at alpha2 28.63, s/c 0.9', ...
             abs(mC - 0.273) < 5e-4);
omH = 0.0377/0.9*cosd(50.92)^2/cosd(41.63)^3;         % Saravanamuttoo (5.38) example
pass = check(pass, 'Howell (5.38): omega = 0.0399 for C_D 0.0377 (worked example)', ...
             abs(omH - 0.0399) < 2e-4);
cfgV = meanlineConfig(1, 'model', 'jetcat', 'diffuserType', 'vaned', ...
           'opts.export.writeCSV', false, 'opts.export.writeBladeGen', false, ...
           'opts.export.writeSurfaces', false);
wsV = warning('off','all');  dV = meanlineSolve(cfgV);  warning(wsV);
eV = dV.exitSys;  vV = eV.vd;  gs = cfgV.gas;  md = cfgV.m_dot;
mflux = @(st, A) st.rho*st.Cm*A;
pass = check(pass, 'mass conserved at vane LE (2*pi*r3*b3)', ...
             abs(mflux(eV.st3, 2*pi*vV.r3*vV.b3)/md - 1) < 1e-6);
pass = check(pass, 'mass conserved at vane exit (mixed out, 2*pi*r4*b4)', ...
             abs(mflux(vV.exit, 2*pi*vV.r4*vV.b4)/md - 1) < 1e-6);
bE = eV.bend.exit;
pass = check(pass, 'mass conserved at bend exit', ...
             abs(mflux(bE, 2*pi*eV.bend.rM(end)*eV.bend.b(end))/md - 1) < 1e-6);
wX = eV.deswirl.exit;
pass = check(pass, 'mass conserved at deswirl exit', ...
             abs(mflux(wX, 2*pi*eV.deswirl.rMean*eV.deswirl.h6)/md - 1) < 1e-6);
p0s = [dV.outer.P02, eV.st3.p0, vV.p04, eV.bend.p0in, eV.bend.p0out, eV.deswirl.p06];
pass = check(pass, 'total pressure never rises (2 -> 3 -> 4 -> bend -> 6)', all(diff(p0s) <= 1e-6));
pass = check(pass, 'adiabatic: T0 constant through the exit system', ...
             abs(vV.exit.T0 - dV.outer.T02) < 1e-9 && abs(wX.T0 - dV.outer.T02) < 1e-9);
pass = check(pass, 'camberline meets beta3 and beta4 (9-22, 9-23)', ...
             abs(vV.camber.beta(1) - vV.beta3) < 1e-9 && abs(vV.camber.beta(end) - vV.beta4) < 1e-9);
pass = check(pass, 'sizing inside Aungier limits (2theta_c <= 11, L <= 1/3)', ...
             vV.sizingFeasible && vV.twoTheta_sizing <= 11 && vV.L_sizing <= 1/3 + 1e-12);
pass = check(pass, 'vane count follows Aungier 6.7 (Z_I +- 1 in 10..20)', ...
             abs(eV.Z_VD - eV.Z_I) == 1 && eV.Z_VD >= 10 && eV.Z_VD <= 20);
pass = check(pass, 'vane throat clears choking-loss onset (Cr*Ath/A* >= CrMin)', ...
             vV.CrRatio >= cfgV.opts.vaned.CrMin - 1e-9);
pass = check(pass, 'deswirl exit swirl = alpha6 target', ...
             abs(atan2(wX.Cu, wX.Cm) - cfgV.opts.deswirl.alpha6_deg*pi/180) < 1e-9);
pass = check(pass, 'deswirl rows at Lieblein DF target', ...
             all(abs([eV.deswirl.rows.DF] - cfgV.opts.deswirl.DF) < 1e-6));
pass = check(pass, 'ER-19: vane-throat choke flag computed from C_r*A_th/A* (not hard-set)', ...
             eV.choked == ~(vV.CrRatio > 1) && isfield(eV, 'marchesComplete'));
pass = check(pass, 'ER-08: vaned gap starts on the geometric area (continuity)', ...
             abs(eV.tipTransition.Q_out - 1) < 1e-9);
pass = check(pass, 'stage PR is the station-6 PR', ...
             abs(dV.stage.PR_stage - eV.deswirl.p06/cfgV.P0_1) < 1e-12);
% casing limit is respected
cfgC = meanlineConfig(1, 'model', 'jetcat', 'diffuserType', 'vaned', ...
           'opts.casing.rmax', 0.1016, 'opts.throat.enabled', false, ...
           'opts.export.writeCSV', false, 'opts.export.writeBladeGen', false, ...
           'opts.export.writeSurfaces', false);
wsC = warning('off','all');  dC = meanlineSolve(cfgC);  warning(wsC);
pass = check(pass, 'casing radius respected (gas path <= opts.casing.rmax)', ...
             dC.exitSys.rOuterMax <= 0.1016*(1 + 1e-9));

% ---------------- corrections off reproduces the 2026-11-24 baseline ----------------
prevFile = fullfile(fx, 'testReference_2026-11-24.mat');
% Documented exception: only these five values were ever compared with this
% frozen file (the ones the size correction moves). The other 19 stay in it.
prevReq = {'P02', 'PR_stage', 'b2geo', 'eta_p_stage', 'margin_geo'};
fprintf('\n--- opts.corr.enabled = false reproduces the 2026-11-24 baseline ---\n');
[Pv, why] = loadReference(prevFile);
for ci = 1:numel(cases)
    name = cases{ci};  okP = false;
    if ~isempty(why)
        fprintf('  %s\n', why);
    else
        cfgP = meanlineConfig(1, 'model', name, 'opts.corr.enabled', false, ...
                   'opts.export.writeCSV', false, 'opts.export.writeBladeGen', false, ...
                   legacyCompat{:});
        wsP = warning('off','all');  dPv = meanlineSolve(cfgP);  warning(wsP);
        got = struct('P02', dPv.outer.P02, 'PR_stage', dPv.diffuser.PR_stage, ...
                     'b2geo', dPv.geom.b2geo, 'eta_p_stage', dPv.stage.eta_p_stage, ...
                     'margin_geo', dPv.throat.margin_geo);
        okP = isLegacy(cfgP) && compareOne(name, got, Pv, prevReq, tol, setdiff(currentFields(), prevReq));
    end
    pass = check(pass, sprintf('[%s] corrections off == 2026-11-24 baseline', name), okP);
end

% ---------------- the former defaults, named ----------------
oldFile = fullfile(fx, 'testReference.mat');
fprintf('\n--- legacy formulation == testReference.mat (the defaults before D1 to D4) ---\n');
[Ol, why] = loadReference(oldFile);
for ci = 1:numel(cases)
    name = cases{ci};  okO = false;
    if ~isempty(why)
        fprintf('  %s\n', why);
    else
        cfgO = meanlineConfig(1, 'model', name, 'opts.export.writeCSV', false, ...
                   'opts.export.writeBladeGen', false, legacySource{:});
        wsO = warning('off','all');  dO = meanlineSolve(cfgO);  warning(wsO);
        okO = isLegacy(cfgO) && compareOne(name, refFields(dO), Ol, currentFields(), tol, {});
    end
    pass = check(pass, sprintf('[%s] legacy formulation == testReference.mat', name), okO);
end

% ---------------- 5 Dec package reproduced with every compat switch legacy ----------------
decFile = fullfile(fx, 'testReference_2026-12-05.mat');
fprintf('\n--- legacy formulation and opts.compat.* = legacy reproduce the 2026-12-05 package ---\n');
[Dz, why] = loadReference(decFile);
for ci = 1:numel(cases)
    name = cases{ci};  okD = false;
    if ~isempty(why)
        fprintf('  %s\n', why);
    else
        cfgD = meanlineConfig(1, 'model', name, 'opts.export.writeCSV', false, ...
                   'opts.export.writeBladeGen', false, legacyCompat{:});
        wsD = warning('off','all');  dDz = meanlineSolve(cfgD);  warning(wsD);
        okD = isLegacy(cfgD) && compareOne(name, refFields(dDz), Dz, currentFields(), 1e-12, {});
    end
    pass = check(pass, sprintf('[%s] all compat legacy == 2026-12-05 package (1e-12)', name), okD);
end

% ---------------- Sprint 1 corrections (2026-12-20) ----------------
fprintf('\n--- Sprint 1 corrections (external review ER-03..ER-19) ---\n');
% ER-17: three-point clamped spline, Aungier (7-15)..(7-20). The corrected
% spline must meet both end slopes and have a continuous slope at the
% interior knot; the legacy divisor leaves a jump there.
c45 = cos(pi/4);  dg = pi/180;
rotF  = @(P)[ (P(1)+P(2))*c45, (P(2)-P(1))*c45 ];
irotF = @(Q)[ (Q(1)-Q(2))*c45, (Q(1)+Q(2))*c45 ];
P1s = [0, 0.047];  P2s = [0.012, 0.052];  P3s = [0.026, 0.0635];
for vv = {'corrected', 'legacy'}
    [~, Ms] = clampedSpline3(P1s, P2s, P3s, 0, 90*dg, rotF, irotF, 11, dg, vv{1});
    Q1 = rotF(P1s); Q2 = rotF(P2s); Q3 = rotF(P3s);
    h1 = Q2(1)-Q1(1);  h2 = Q3(1)-Q2(1);
    sL = (Q2(2)-Q1(2))/h1 + h1*(Ms(1) + 2*Ms(2))/6;     % left slope at X2
    sR = (Q3(2)-Q2(2))/h2 - h2*(2*Ms(2) + Ms(3))/6;     % right slope at X2
    s1 = (Q2(2)-Q1(2))/h1 - h1*(2*Ms(1) + Ms(2))/6;     % slope at X1
    s3 = (Q3(2)-Q2(2))/h2 + h2*(Ms(2) + 2*Ms(3))/6;     % slope at X3
    endOK = abs(s1 - tan(-45*dg)) < 1e-10 && abs(s3 - tan(45*dg)) < 1e-10;
    if strcmp(vv{1}, 'corrected')
        pass = check(pass, 'ER-17: spline end slopes met and slope continuous at the knot', ...
                     endOK && abs(sL - sR) < 1e-10);
    else
        pass = check(pass, 'ER-17: legacy spline shows the slope jump it was corrected for', ...
                     endOK && abs(sL - sR) > 1e-3);
    end
end

% ER-08: Johnston & Dean mixed-out state. Low-Mach limit = Borda-Carnot,
% dp0 = rho*(Cm_jet - Cm_mixed)^2/2, from first principles here.
gB = gasProperties('air');
oB.Cm2 = 10;  oB.Cu2 = 5;  oB.T02 = 300;  oB.P02 = 1e5;
oB.C2 = hypot(10, 5);  oB.T2 = 300 - oB.C2^2/(2*gB.cp);
oB.P2 = 1e5*(oB.T2/300)^(gB.gamma/(gB.gamma - 1));  oB.rho2 = oB.P2/(gB.R*oB.T2);
oB.alpha2 = atan2(5, 10);
bB = 0.01;  rB = 0.05;  mB = oB.rho2*oB.Cm2*2*pi*rB*bB/1.25;   % Q = 1.25
tB = impellerTipTransition(oB, bB, rB, mB, gB, 'mixedOut');
dpBC = 0.5*oB.rho2*(oB.Cm2 - tB.Cm)^2;
pass = check(pass, 'ER-08: mixed-out loss -> Borda-Carnot at low Mach (<1%)', ...
             abs((oB.P02 - tB.P02)/dpBC - 1) < 1e-2 && abs(tB.Q_out - 1) < 1e-12);
pass = check(pass, 'ER-08: mixed-out Cm -> Cm_jet/Q at low Mach (<0.1%)', ...
             abs(tB.Cm/(oB.Cm2/1.25) - 1) < 1e-3);
tA = impellerTipTransition(oB, bB, rB, mB, gB, 'massAngMom');
pass = check(pass, 'ER-08: massAngMom keeps P0, Cu and satisfies continuity', ...
             tA.dP0 == 0 && tA.Cu == oB.Cu2 && abs(tA.Q_out - 1) < 1e-9);

base = {'opts.export.writeCSV', false, 'opts.export.writeBladeGen', false, ...
        'opts.export.writeSurfaces', false};
wsS = warning('off','all');
% ER-03 / REQ-035: a non-converged inlet must be reported as such
dNC = meanlineSolve(meanlineConfig(1, 'model', 'jetcat', 'opts.inlet.Relax', 1e-4, ...
          'opts.throat.enabled', false, base{:}));
pass = check(pass, 'ER-03: non-converged inlet is reported (converged.inlet false)', ...
             ~dNC.converged.inlet && ~dNC.converged.all && ~dNC.accept.ok);
% ER-10 / REQ-034: a vaneless march that chokes is not a diffuser exit
dCh = meanlineSolve(meanlineConfig(1, 'model', 'jetcat', 'opts.diffuser.b3_b2', 0.45, ...
          'opts.throat.enabled', false, base{:}));
pass = check(pass, 'ER-10: choked vaneless march -> incomplete, converged false, not accepted', ...
             dCh.diffuser.choked && ~dCh.diffuser.complete && ~dCh.converged.diffuser && ~dCh.accept.ok);
% REQ-034: a failing design is never written to the accepted export folder
xDir = tempname();
dX = meanlineSolve(meanlineConfig(1, 'model', 'jetcat', 'opts.export.dir', xDir, ...
          'opts.export.writeCSV', true, 'opts.export.writeBladeGen', true, ...
          'opts.export.writeSurfaces', false));
pass = check(pass, 'REQ-034: failing design exported ONLY under REJECTED_<name> with reasons', ...
             ~dX.accept.ok && dX.exportRejected && ...
             exist(fullfile(xDir, 'REJECTED_impeller', 'REJECTED_reasons.txt'), 'file') == 2 && ...
             exist(fullfile(xDir, 'impeller.rtzt'), 'file') ~= 2 && ...
             exist(fullfile(xDir, 'REJECTED_impeller', 'impeller.rtzt'), 'file') == 2);
dX0 = meanlineSolve(meanlineConfig(1, 'model', 'jetcat', 'opts.export.dir', [xDir '_n'], ...
          'opts.accept.onFail', 'none', 'opts.export.writeCSV', true, ...
          'opts.export.writeBladeGen', true, 'opts.export.writeSurfaces', false));
pass = check(pass, 'REQ-034: onFail = none writes nothing', ...
             dX0.exportSuppressed && isempty(dX0.files) && exist([xDir '_n'], 'dir') ~= 7);
try, rmdir(xDir, 's'); catch, end
warning(wsS);
% ---------------- design status, sweep and sensitivityStudy (audit) ----
% A number may enter a derivative only if the solve converged, and a
% ranking only if the design was accepted (designStatus.m).
fprintf('\n[design status]\n');
wsQ = warning('off', 'all');
noFiles = {'opts.export.writeCSV', false, 'opts.export.writeBladeGen', false, ...
           'opts.export.writeSurfaces', false};
dA = [];  evalc('dA = meanlineSolve(meanlineConfig(1, ''model'', ''jetcat'', noFiles{:}));');
sA = designStatus(dA);
pass = check(pass, 'status: choked throat -> converged, evaluated, NOT feasible, no ranking value', ...
             sA.converged && sA.evaluated && ~sA.feasible && ~sA.accepted && isnan(sA.eta_p_rank));
dB = dA;  dB.throat = [];  sB = designStatus(dB);
pass = check(pass, 'status: throat never run -> not fully evaluated, never feasible', ...
             sB.converged && ~sB.evaluated && ~sB.feasible && ~sB.accepted);
dB = dA;  dB.converged.all = false;  dB.accept.ok = true;  sB = designStatus(dB);
pass = check(pass, 'status: unconverged is never feasible or accepted, whatever the gate says', ...
             ~sB.converged && ~sB.feasible && ~sB.accepted && isnan(sB.eta_p_rank));
dB = dA;  dB.throat.margin_geo = 0.05;                       % synthetic: open throat
for q = 1:numel(dB.accept.items), dB.accept.items(q).ok = true; end
dB.accept.ok = true;  sB = designStatus(dB);
pass = check(pass, 'status: all checks passed -> accepted, ranking value = stage efficiency', ...
             sB.accepted && sB.eta_p_rank == dA.stage.eta_p_stage);
q = find(strcmp({dB.accept.items.kind}, 'constraint'), 1);
dB.accept.items(q).ok = false;  dB.accept.ok = false;  sB = designStatus(dB);
pass = check(pass, 'status: a failed design rule -> feasible but not accepted, no ranking value', ...
             sB.feasible && ~sB.accepted && isnan(sB.eta_p_rank));
dB = dA;  dB.throat.margin_geo = -0.1;
dB.accept.items = dB.accept.items(~strcmp({dB.accept.items.kind}, 'physical'));  dB.accept.ok = true;
sB = designStatus(dB);
pass = check(pass, 'status: choke check off in the gate does not hide a choked throat', ...
             ~sB.feasible && ~sB.accepted && ~isempty(sB.violations));
try, error('a:b', 'boom'); catch eB, sB = designStatus([], eB); end
pass = check(pass, 'status: solver error -> numerically failed, message kept', ...
             strcmp(sB.label, 'numerically failed') && strcmp(sB.violations{1}, 'boom'));

evalc(['Sw = sweep(''opts.outer.MaxIter'', [2 60], ''Plot'', false, ''Verbose'', false, ' ...
                 '''Base'', {''model'', ''jetcat'', ''opts.export.writeSurfaces'', false});']);
pass = check(pass, 'sweep: unconverged point flagged, numbers kept, never rankable', ...
             ~Sw.converged(1) && Sw.converged(2) && isfinite(Sw.PR_stage(1)) && all(isnan(Sw.eta_p_rank)));
pass = check(pass, 'sweep: correlation, impeller and stage efficiencies are separate fields', ...
             ~isfield(Sw, 'eta_p') && Sw.eta_p_corr(2) == dA.coeff.eta_p_corr && ...
             Sw.eta_p_imp(2) == dA.stage.eta_p_imp && Sw.eta_p_stage(2) == dA.stage.eta_p_stage && ...
             Sw.eta_s_stage(2) == dA.stage.eta_s_stage);
pass = check(pass, 'sweep: PR residual = delivered/target - 1', ...
             abs(Sw.PR_residual(2) - (dA.stage.PR_stage/3.6 - 1)) < 1e-12);
% Base value 2 (unconverged) is the point the old code took as reference.
evalc(['Rs = sensitivityStudy(''opts.outer.MaxIter'', [2 40 60], ''Plot'', false, ' ...
                 '''CSV'', '''', ''Quiet'', true, ''Base'', {''opts.outer.MaxIter'', 2});']);
pass = check(pass, 'sensitivityStudy: unconverged base point is not used as the reference', ...
             ~Rs.converged(1) && isfinite(Rs.PR_stage(1)) && Rs.ref == 2);
pass = check(pass, 'sensitivityStudy: unconverged neighbour excluded from the derivative and changes', ...
             strcmp(Rs.stencil.type, 'one-sided') && isequal(Rs.stencil.points, [2 3]) && isnan(Rs.dPR_pct(1)));
pass = check(pass, 'sensitivityStudy: no accepted design -> empty ranking', isempty(Rs.rank));
evalc(['Rn = sensitivityStudy(''opts.outer.MaxIter'', [2 3], ''Plot'', false, ''CSV'', '''', ' ...
                 '''Quiet'', true);']);
pass = check(pass, 'sensitivityStudy: nothing converged -> no reference and no derivative', ...
             isempty(Rn.ref) && isnan(Rn.slope.PR_stage));
warning(wsQ);
% ER-18: MATLAB string keys and values must not be ignored (MATLAB only;
% Octave has no string class)
if exist('OCTAVE_VERSION', 'builtin') == 0
    cStr = meanlineConfig(1, 'model', "jetcat", "N", 70000, "diffuserType", "vaned");
    pass = check(pass, 'ER-18: string keys/values reach cfg', ...
                 cStr.N == 70000 && strcmp(cStr.diffuserType, 'vaned') && ischar(cStr.diffuserType));
else
    fprintf('  skip  ER-18 string-key test (MATLAB only; Octave has no string class)\n');
end

% ---------------- legacy reproduction ----------------
% The pre-change numbers must still come out of the legacy switches, to the
% same tolerance as the baseline. If this fails, something other than the
% loss bookkeeping moved.
legFile = fullfile(fx, 'testReference_legacy.mat');
% Documented exception: this file predates P02, eta_p_imp and eta_p_stage
% (21 values), and twelve of its values are compared, as from the start.
legReq = {'phi', 'b2geo', 'ZI', 'beta2', 'lambda', 'Cp', 'PR_stage', 'A_th', ...
          'margin_geo', 'CrRatio', 'K', 'wrap_hub'};
fprintf('\n--- legacy reproduction (opts.loss = stage + thesis) ---\n');
[Lr, why] = loadReference(legFile);
for ci = 1:numel(cases)
    name = cases{ci};  okL = false;
    if ~isempty(why)
        fprintf('  %s\n', why);
    else
        cfgL = meanlineConfig(1, 'model', name, ...
                   'opts.loss.impellerHead', 'stage', ...
                   'opts.loss.headRelation', 'thesis', ...
                   'opts.corr.enabled', false, ...
                   'opts.export.writeCSV', false, 'opts.export.writeBladeGen', false, ...
                   legacyCompat{:});
        wsL = warning('off', 'all');  dL = meanlineSolve(cfgL);  warning(wsL);
        got  = struct('phi', dL.coeff.phi, 'b2geo', dL.geom.b2geo, 'ZI', dL.outer.ZI, ...
                      'beta2', dL.outer.beta2, 'lambda', dL.outer.lambda, ...
                      'Cp', dL.diffuser.Cp, 'PR_stage', dL.diffuser.PR_stage, ...
                      'A_th', dL.throat.A_th, 'margin_geo', dL.throat.margin_geo, ...
                      'CrRatio', dL.throat.CrRatio, 'K', dL.geom.K, ...
                      'wrap_hub', dL.geom.theta_h(end));
        okL = isLegacy(cfgL) && compareOne(name, got, Lr, legReq, tol, setdiff(currentFields(), legReq));
    end
    pass = check(pass, sprintf('[%s] legacy switches reproduce pre-2026-11-24 baseline', name), okL);
end

% ---------------- mode 3: PR target met at the STAGE exit ----------------
if p.Results.Mode3
    fprintf('\n--- mode 3: stage-PR trim (JetCat duty, r2max = 63.5 mm) ---\n');
    wsM = warning('off', 'all');
    cfgM = meanlineConfig(3, 'm_dot', 0.9, 'PR', 3.6, ...
               'opts.designPoint.r2max', 0.0635, ...
               'opts.export.writeCSV', false, 'opts.export.writeBladeGen', false, ...
               'opts.export.writeSurfaces', false);
    dM = meanlineSolve(cfgM);
    warning(wsM);
    trM = cfgM.designPoint.trim;
    pass = check(pass, 'mode 3: effective formulation of the defaults is thesis', strcmp(formulationOf(cfgM), 'thesis'));
    pass = check(pass, 'mode 3 trim converged', trM.applied && trM.converged);
    pass = check(pass, 'mode 3 delivers PR_target at the DIFFUSER exit', ...
                 abs(dM.stage.PR_err) < cfgM.opts.designPoint.matchTol);
    pass = check(pass, 'mode 3 trim holds r2 at r2max', abs(dM.cfg.r2 - 0.0635) < 1e-12);
    fprintf('  N %.0f -> %.0f RPM (%+.2f%%), PR_imp %.4f, PR_stage %.4f\n', ...
            trM.N0, trM.N, trM.dN_pct, dM.stage.PR_imp, dM.stage.PR_stage);
    % Stored Mode 3 values. The legacy forms get their own search and trim.
    wsM = warning('off', 'all');
    cfgO = meanlineConfig(3, 'm_dot', 0.9, 'PR', 3.6, 'opts.designPoint.r2max', 0.0635, ...
               'opts.export.writeCSV', false, 'opts.export.writeBladeGen', false, ...
               'opts.export.writeSurfaces', false, legacySource{:});
    dO = meanlineSolve(cfgO);  warning(wsM);
    m3 = struct('thesis', mode3Reference('values', dM), 'legacy', mode3Reference('values', dO));
    fprintf('  inlet angle of the search: %.6f deg defaults, %.6f deg legacy\n', ...
            cfgM.opts.inlet.alpha1p_bar_deg, cfgO.opts.inlet.alpha1p_bar_deg);
    if doUpdate && exist(m3File, 'file') ~= 2
        writeReference(m3File, m3);  fprintf('  Mode 3 baseline written to %s\n', m3File);
    end
    [~, m3msg] = mode3Reference('compare', m3, m3File);
    m3bad = @(c) any(~cellfun(@isempty, regexp(m3msg, ['^\[' c '\]|^[^\[]'], 'once')));     % a message about this case, or about the file
    if ~isempty(m3msg), fprintf('  %s\n', m3msg{:}); end
    pass = check(pass, 'mode 3: defaults == testReference_mode3.mat', ~m3bad('thesis'));
    pass = check(pass, 'mode 3: legacy formulation == testReference_mode3.mat', isLegacy(cfgO) && ~m3bad('legacy'));
    % ER-04: the selected candidate and the solved design are one
    % calculation -- the optimised inlet angle is carried into cfg, and the
    % impeller chain at the selector's (r2, N) reproduces its outer loop.
    dpM = cfgM.designPoint;
    pass = check(pass, 'ER-04: optimised inlet angle carried into cfg', ...
                 cfgM.opts.inlet.alpha1p_bar_deg == dpM.alpha1p_bar_deg);
    cSel = cfgM;  cSel.mode = 2;  cSel.N = trM.N0;
    wsM = warning('off', 'all');  chSel = impellerChain(cSel);  warning(wsM);
    pass = check(pass, 'ER-04: selector candidate == impellerChain at the same (r2, N)', ...
                 chSel.outer.ZI == dpM.outer.ZI && abs(chSel.outer.beta2 - dpM.outer.beta2) < 1e-12);
    pass = check(pass, 'ER-06: final mode-3 state checked by the acceptance gate (PR item present)', ...
                 any(strcmp({dM.accept.items.name}, 'stage PR matches PR_target')));
    wsM = warning('off', 'all');
    cfgMV = meanlineConfig(3, 'm_dot', 0.9, 'PR', 3.6, 'diffuserType', 'vaned', ...
               'opts.designPoint.r2max', 0.0635, 'opts.throat.enabled', false, ...
               'opts.export.writeCSV', false, 'opts.export.writeBladeGen', false, ...
               'opts.export.writeSurfaces', false);
    dMV = meanlineSolve(cfgMV);  warning(wsM);
    pass = check(pass, 'mode 3 (vaned) delivers PR_target at the COMBUSTOR INLET (station 6)', ...
                 abs(dMV.stage.PR_err) < cfgMV.opts.designPoint.matchTol);
end

% ---------------- compare or write baseline ----------------
req = struct();
for ci = 1:numel(cases), req.(cases{ci}) = currentFields(); end
if doUpdate && exist(refFile, 'file') ~= 2
    [okN, msgN] = compareReference(results, results, req, tol, {});   % complete and finite?
    if ~okN
        fprintf('  %s\n', msgN{:});
        error('runTests: the new results are incomplete or not finite; no baseline was written.');
    end
    writeReference(refFile, results);
    fprintf('\nBaseline written to %s (%d cases).\n', refFile, numel(cases));
else
    fprintf('\n--- reference comparison: the defaults == testReference_thesis.mat ---\n');
    [ref, why] = loadReference(refFile);
    if isempty(why)
        [refOK, msg] = compareReference(results, ref, req, tol, {});
    else
        refOK = false;  msg = {why};
    end
    if refOK
        fprintf('  all reference values unchanged.\n');
    else
        fprintf('  FAIL  reference comparison\n');  fprintf('        %s\n', msg{:});
        pass = false;
    end
end

fprintf('\n=== %s ===\n\nCOMPLETED runTests\n', ternary(pass, 'ALL TESTS PASS', 'FAILURES ABOVE'));
end

% ======================================================================
function ok = compareOne(name, got, ref, fields, tol, exceptions)
% One case of a frozen baseline. The other case of the file is checked by its
% own call, so only this one is handed over.
G.(name) = got;  R.(name) = fields;  W = struct();
if isfield(ref, name), W.(name) = ref.(name); end
[ok, msg] = compareReference(G, W, R, tol, exceptions);
if ~ok, fprintf('  %s\n', msg{:}); end
end

% ======================================================================
function ok = isLegacy(cfg)
% The finished configuration really has all five legacy forms.
n = formulationOf(cfg);  ok = strcmp(n, 'legacy');
if ~ok, fprintf('  effective formulation is %s, not legacy\n', n); end
end

% ======================================================================
function f = currentFields()
% Every value a complete baseline case holds (refFields).
f = {'phi', 'I_B', 'mismatch', 'r1s', 'beta1h', 'beta1s', 'ZI', 'beta2', 'sigma', 'lambda', 'deHaller', 'b2geo', ...
     'K', 'wrap_hub', 'thick_TE', 'thick_LE', 'Cp', 'PR_stage', 'P02', 'eta_p_imp', 'eta_p_stage', 'A_th', ...
     'margin_geo', 'CrRatio'};
end

% ======================================================================
function r = refFields(design)
% The reference quantities stored per validation case.
in = design.inlet;  o = design.outer;  g = design.geom;  c = design.coeff;
r = struct( ...
    'phi',        c.phi, ...
    'I_B',        c.I_B, ...
    'mismatch',   c.mismatch_pct, ...
    'r1s',        in.r1s, ...
    'beta1h',     in.beta1h, ...
    'beta1s',     in.beta1s, ...
    'ZI',         o.ZI, ...
    'beta2',      o.beta2, ...
    'sigma',      o.sigma, ...
    'lambda',     o.lambda, ...
    'deHaller',   o.deHaller, ...
    'b2geo',      g.b2geo, ...
    'K',          g.K, ...
    'wrap_hub',   g.theta_h(end), ...
    'thick_TE',   g.thick(end), ...
    'thick_LE',   g.thick(1));
if ~isempty(design.diffuser)
    r.Cp       = design.diffuser.Cp;
    r.PR_stage = design.diffuser.PR_stage;
end
r.P02         = o.P02;
r.eta_p_imp   = design.stage.eta_p_imp;
r.eta_p_stage = design.stage.eta_p_stage;
if isfield(design,'throat') && ~isempty(design.throat)
    r.A_th       = design.throat.A_th;
    r.margin_geo = design.throat.margin_geo;
    r.CrRatio    = design.throat.CrRatio;
end
end

% ======================================================================
function pass = check(pass, name, ok)
if ok
    fprintf('  pass  %s\n', name);
else
    fprintf('  FAIL  %s\n', name);
    pass = false;
end
end
function s = ternary(c,a,b), if c, s=a; else, s=b; end, end

function Y = resampleArc(X, n)
% Resample polyline X (m x 3) to n points equally spaced in arc length.
s = [0; cumsum(sqrt(sum(diff(X).^2, 2)))];
[s, iu] = unique(s);
Y = interp1(s, X(iu,:), linspace(0, s(end), n)', 'linear');
end

function d = bruteMinDist(A, B)
% Minimum distance between point sets A and B, brute force, in row blocks.
d = Inf;
for i0 = 1:250:size(A,1)
    Ai = A(i0:min(i0+249, end), :);
    D2 = (Ai(:,1) - B(:,1).').^2 + (Ai(:,2) - B(:,2).').^2 + (Ai(:,3) - B(:,3).').^2;
    d  = min(d, sqrt(min(D2(:))));
end
end
