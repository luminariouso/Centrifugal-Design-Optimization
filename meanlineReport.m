function meanlineReport(design, varargin)
% MEANLINEREPORT  Print a design. All console output for the package lives
% here; meanlineSolve() prints nothing.
%
%   meanlineReport(design)                    % full report
%   meanlineReport(design, 'Sections', {'duty','outer'})
%   meanlineReport(design, 'Compact', true)   % one-line summary
%
% Reporting from the FINAL design struct (rather than printing as the
% pipeline runs) is what removes the old pass-1/pass-2 inlet inconsistency:
% there is only ever one inlet state to print, the converged one.
%
% INPUT     design struct from meanlineSolve. OUTPUT: text only; no value
%           is computed here except unit conversion for display.
% LIMITS    Printing a design does not mean it is acceptable. Read the
%           ACCEPTANCE block, or call designStatus(design).

p = inputParser;
p.addParameter('Sections', {'header','duty','coeff','inlet','outer','geom','throat','checks','diffuser','exitsys','corr','stage','envelope','accept','files'});
p.addParameter('Compact', false);
p.parse(varargin{:});
sec = p.Results.Sections;
deg = 180/pi;

cfg = design.cfg;  c = design.coeff;  o = design.outer;

if p.Results.Compact
    fprintf('%-12s phi=%.4f  Z=%2d  beta2=%6.2f deg  deHaller=%.3f  eta_p=%.4f', ...
            cfg.caseName, c.phi, o.ZI_round, o.beta2*deg, o.deHaller, c.eta_p_corr);
    if ~isempty(design.diffuser)
        fprintf('  Cp=%.3f  PR_imp=%.3f  PR_stage=%.3f  eta_p,stage=%.4f', design.diffuser.Cp, ...
                design.stage.PR_imp, design.stage.PR_stage, design.stage.eta_p_stage);
    end
    sts = designStatus(design);
    fprintf('  [%s]\n', sts.label);
    return;
end

if has(sec,'header')
    fprintf('\n========================================================\n');
    fprintf(' %s  --  mode %d, %s diffuser, %s impeller\n', ...
            cfg.caseName, cfg.mode, cfg.diffuserType, cfg.impellerType);
    fprintf('========================================================\n');
    fprintf('Duty    : mdot=%.4f kg/s  PR=%.3f  eta=%.3f\n', cfg.m_dot, cfg.PR, cfg.eta);
    fprintf('Geometry: r2=%.2f mm  r1h=%.2f mm  N=%.0f RPM  (U2=%.1f m/s)\n', ...
            cfg.r2*1000, cfg.r1h*1000, cfg.N, design.duty.U2);
    if cfg.mode == 3 && isfield(cfg,'designPoint')
        dp = cfg.designPoint;
        fprintf('Design point solved: phi*=%.4f  feasible=%s', dp.phi, ternary(dp.feasible, 'true', 'false'));
        if ~isempty(dp.binding)
            fprintf('  binding: %s', strjoin(cellstr(dp.binding), ', '));
        end
        fprintf('\n');
        if isfield(dp,'trim') && dp.trim.applied
            tr = dp.trim;
            fprintf('Stage-PR trim  : N %.0f -> %.0f RPM (%+.2f%%) at fixed r2, %d solves, %s\n', ...
                    tr.N0, tr.N, tr.dN_pct, numel(tr.hist.N), ...
                    ternary(tr.converged, 'converged', ['NOT converged: ' tr.reason]));
        end
    end
end

if has(sec,'duty')
    fprintf('\n--- CYCLE DUTY ---\n');
    fprintf('T0_2 / P0_2    : %.1f K / %.1f kPa\n', design.duty.T0_2, design.duty.P0_2/1000);
    fprintf('dh (cycle)     : %.2f J/kg   (shaft power %.1f kW)\n', ...
            design.duty.dh, design.duty.P_in/1000);
end

if has(sec,'coeff')
    fprintf('\n--- COEFFICIENTS AND CONSISTENCY ---\n');
    fprintf('phi            : %.5f\n', c.phi);
    fprintf('I / I_par / I_B: %.5f / %.5f / %.5f\n', c.I, c.I_par, c.I_B);
    fprintf('mu_p           : %.5f\n', c.mu_p);
    fprintf('dh cycle       : %.2f J/kg\n', design.duty.dh);
    fprintf('dh Aungier     : %.2f J/kg\n', c.dh_aungier);
    fprintf('Mismatch       : %+.2f%%\n', c.mismatch_pct);
    if c.mismatch_pct > 5
        fprintf('  -> cycle requires MORE head than this geometry provides.\n');
    elseif c.mismatch_pct < -5
        fprintf('  -> geometry provides MORE head than the cycle requires (PR target low).\n');
    else
        fprintf('  -> matched within 5%%.\n');
    end
    fprintf('eta_p (mu_p/I) : %.4f   <- Aungier STAGE target, function of phi alone\n', c.eta_p_corr);
    fprintf('eta_p (eq 3.16): %.4f   %s\n', c.eta_p, ...
            ternary(c.eta_p_valid, '', '<- PROVISIONAL: mismatch exceeds 5%'));
    if ~c.eta_p_valid
        fprintf(['  The eq-3.16 estimate divides a model-side head by a cycle-side\n' ...
                 '  work; with the mismatch above they describe different machines.\n' ...
                 '  Close the gap by adjusting r2 and/or N, or use mode 3.\n']);
    end
end

if has(sec,'inlet')
    in = design.inlet;
    fprintf('\n--- IMPELLER INLET (converged at ZI = %d) ---\n', in.ZI);
    fprintf('r1h / r1s / r1m: %.4f / %.4f / %.4f m\n', in.r1h, in.r1s, in.r1m);
    fprintf('beta1h / beta1s: %.2f / %.2f deg\n', in.beta1h*deg, in.beta1s*deg);
    fprintf('i1h / i1s      : %+.2f / %+.2f deg  (ratio %.2f, Aungier 0.25)\n', ...
            in.i1h*deg, in.i1s*deg, in.i1s/in.i1h);
    fprintf('tB1            : %.4f mm\n', in.tB1*1000);
    fprintf('mdot check     : %.5f kg/s (target %.5f) -- discretisation check\n', ...
            in.mdot_calc, cfg.m_dot);
    if isfield(in,'state') && isfield(in.state,'M1s_rel')
        fprintf('Inlet shroud   : W1s=%.1f m/s  M1s_rel=%.3f\n', ...
                in.state.W1s, in.state.M1s_rel);
        if in.state.M1s_rel > 0.9
            fprintf('  WARNING: relative shroud Mach above 0.9 -- transonic inducer.\n');
        end
    end
end

if has(sec,'outer')
    fprintf('\n--- OUTER LOOP (blade count / backsweep) ---\n');
    reportConvergence('outer loop', o.converged, o.history.it(end), 0, cfg.opts.outer.TolZ);
    if isfield(design, 'bladeCount')
        bc = design.bladeCount;
        fprintf('ZI             : free %.3f -> %d blades  (%s)\n', bc.ZI_free, o.ZI_round, bc.rule);
    else
        fprintf('ZI             : %.2f -> %d blades\n', o.ZI, o.ZI_round);
    end
    fprintf('beta2          : %.2f deg (backsweep)\n', o.beta2*deg);
    fprintf('sigma / lambda : %.4f / %.4f  (Klam %.4f)\n', o.sigma, o.lambda, o.Klam);
    if isfield(o, 'ZFixed') && o.ZFixed
        fprintf('Blade loading  : %.4f at %d blades (BLmax = %.2f)%s\n', o.BL, o.ZI_round, ...
                cfg.opts.outer.BLmax, ternary(o.BL <= cfg.opts.outer.BLmax*(1+1e-6), '', '  <-- ABOVE BLmax'));
    else
        fprintf('Blade loading  : %.4f (BLmax = %.2f, at the real-valued ZI)\n', ...
                o.BL, cfg.opts.outer.BLmax);
    end
    fprintf('alpha2         : %.2f deg\n', o.alpha2*deg);
    fprintf('Exit velocities: Cu2=%.1f  Cm2=%.1f  C2=%.1f  W2=%.1f m/s\n', ...
            o.Cu2, o.Cm2, o.C2, o.W2);
    fprintf('Exit state     : T02=%.1f K  P02=%.1f kPa  T2=%.1f K  P2=%.1f kPa  rho2=%.4f\n', ...
            o.T02, o.P02/1000, o.T2, o.P2/1000, o.rho2);
    fprintf('Tip width b2   : %.3f mm  (A2 = %.1f mm^2)\n', o.b2*1000, o.A2*1e6);
    fprintf('de Haller      : %.3f  %s\n', o.deHaller, ...
            ternary(o.deHaller >= 0.6, '', '<- BELOW 0.6: excessive diffusion'));
    fprintf('LB assumption  : %.2f*r2  -- Z scales as 1/LB; biggest blade-count uncertainty\n', ...
            o.LB/cfg.r2);
    if isfield(o,'epsLim')
        fprintf('Wiesner limit  : eps = %.3f vs eps_LIM = %.3f  %s\n', ...
                o.epsRatio, o.epsLim, ...
                ternary(o.slipCorrected, '-> slip CORRECTED per eq (4-10)', '(within limit)'));
    end
    if isfield(o,'eta_imp')
        fprintf('Impeller head  : %s, %s relation\n', ...
                ternary(strcmp(o.impellerHead,'etai'), 'eta_I*I_B (Aungier 6-9)', ...
                        'STAGE mu_p at the tip (legacy)'), o.headRelation);
        fprintf('                 eta_I = %.4f on I_B -> eta_p,imp = %.4f on I\n', ...
                o.etaI, o.eta_imp);
    end
    fprintf('Tip blockage   : B2 = 1 - 1/lambda = %.1f%% (lambda coef 0.022, Aungier eq 6-5)\n', ...
            (1 - 1/o.lambda)*100);
end

if has(sec,'geom')
    g = design.geom;
    fprintf('\n--- GEOMETRY (CAD) ---\n');
    fprintf('Axial length   : %.2f mm (from eye, eq 3.40)\n', g.dzI*1000);
    fprintf('Hub contour    : arc RC=%.2f mm', g.RC*1000);
    if g.L2 > 0
        fprintf(' + %.2f mm straight exit\n', g.L2*1000);
    else
        fprintf(' (exit slope %.1f deg -> mixed flow)\n', g.alphaC2h*deg);
    end
    fprintf('Shroud method  : %s\n', g.shroudMethod);
    fprintf('Passage gap    : %.3f -> %.3f mm (min %.3f)\n', ...
            g.gap(1)*1000, g.gap(end)*1000, min(g.gap)*1000);
    fprintf('b/Rc           : %.3f  %s\n', g.bRc, ...
            ternary(g.bRc <= 0.5, '(Aungier limit 0.5)', '<- EXCEEDS 0.5: mixed-flow indicated'));
    fprintf('b2geo          : %.3f mm (eq 3.60)\n', g.b2geo*1000);
    fprintf('Rake LE / TE   : %.3f / %.3f deg  %s\n', g.rakeLE*deg, g.rakeTE*deg, ...
            ternary(max(abs([g.rakeLE g.rakeTE]))*deg < 15, '(within Aungier 15 deg)', '<- EXCEEDS 15 deg'));
    fprintf('K (rake param) : %.4f   betaBarH = %.2f deg\n', g.K, g.betaBarH*deg);
    fprintf('Wrap LE->TE    : hub %.2f deg, shroud %.2f deg\n', ...
            g.theta_h(end)*deg, g.theta_s(end)*deg);
    fprintf('Thickness law  : %s\n', g.thickness.law);
    fprintf('  tB1 -> tB2   : %.4f -> %.4f mm (LE blend over %.0f%% of meridional)\n', ...
            g.tB1*1000, g.tB2*1000, g.thickness.LEfrac*100);
    if g.thickness.taperRatio < 1
        fprintf('  spanwise     : t_shr/t_hub = %.2f (Casey & Robinson eq 19.1)\n', ...
                g.thickness.taperRatio);
        if ~isnan(g.thickness.FtFu)
            fprintf('  root force   : Ft/Fu = %.3f -> %+.1f%% tip-speed margin at fixed stress\n', ...
                    g.thickness.FtFu, g.thickness.dU2*100);
        end
    else
        fprintf('  spanwise     : uniform hub to shroud\n');
    end
    if isfield(design,'surface') && ~isempty(design.surface)
        sf = design.surface;
        fprintf('  surfaces     : %d layers, pressure/suction offset normal to the\n', numel(sf.f));
        fprintf('                 mean surface (Aungier sec 7.5); max S/B skew %.1f deg\n', sf.maxSkew);
    end
    if strcmpi(g.thickness.law,'naca66')
        fprintf(['  NOTE: Aungier presents eqs 9-30/9-31 for VANED DIFFUSER vanes,\n' ...
                 '  not impeller blades; the TE also closes near-knife-thin. See\n' ...
                 '  bladeThickness.m before citing this law.\n']);
    end
end

if has(sec,'throat') && isfield(design,'throat') && ~isempty(design.throat)
    th = design.throat;
    fprintf('\n--- IMPELLER THROAT AND CHOKE ---\n');
    fprintf('Throat area    : %.1f mm^2 flow-normal (raw strip %.1f), %d passages\n', ...
            1e6*th.A_th, 1e6*th.A_raw, th.Z);
    fprintf('Located at     : zeta %.3f hub / %.3f mid / %.3f shroud%s\n', ...
            th.zeta(1), th.zeta(ceil(end/2)), th.zeta(end), ...
            ternary(th.capBinding, '  <- ON ZetaMax CAP: raise opts.throat.ZetaMax', ''));
    fprintf('Throat width   : %.3f hub / %.3f mid / %.3f shroud mm\n', ...
            1e3*th.width(1), 1e3*th.width(ceil(end/2)), 1e3*th.width(end));
    fprintf('LE estimate    : C&R (11.29) %.1f mm^2 -> 3D/LE = %.3f%s\n', 1e6*th.A_LE, ...
            th.ratio_3D_LE, ternary(th.ratio_3D_LE < 0.95, ...
            '  (blade thickens before the throat; the LE estimate is NOT conservative)', ''));
    fprintf('Choke, geometric: %.4f kg/s vs %.4f design -> margin %+.1f%%  %s\n', ...
            th.mdot_choke_geo, design.cfg.m_dot, 100*th.margin_geo, ...
            ternary(th.margin_geo > 0, '(C&R 11.30-11.34)', '<- CHOKED: design flow cannot pass'));
    fprintf('Choke, Aungier  : x = %.3f, Cr = %.4f, CrRatio = Cr*A_th/A* = %.3f  %s\n', ...
            th.x_contraction, th.Cr, th.CrRatio, ...
            ternary(th.aungierOK, '(>= 1.1, eqs 5-31/5-32)', '<- below 1.1: choking loss active (5-32)'));
    if isfield(design.checks, 'throatRatios')
        t = design.checks.throatRatios;
        fprintf(['Throat ratios   : geometric A_th/A* %.4f | contracted, sizing angles %.4f%s | contracted, generated surface %.4f%s\n' ...
                 '                  1 = sonic in that model, 1.1 = onset of Aungier''s choking loss. Acceptance uses: %s\n'], ...
                t.geometric, t.contractedSizing, ternary(t.validSizing, '', ' (outside the valid range)'), ...
                t.contractedGenerated, ternary(t.validGenerated, '', ' (outside the valid range)'), t.governs);
    end
    if isfinite(th.Wth)
        fprintf('Inducer stall  : W1s/Wth = %.3f  %s (Aungier 5-29, limit 1.75)\n', th.W1s_Wth, ...
                ternary(th.stall, '<- STALL INDICATED', 'ok'));
    else
        fprintf('Inducer stall  : not evaluated -- no subsonic throat solution (choked)\n');
    end
end

if has(sec,'checks') && isfield(design,'checks') && isfield(design.checks,'leadingEdge')
    k = design.checks;  le = k.leadingEdge;  L = k.incidenceLimit;
    fprintf('\n--- SOLVER CHECKS (docs/11, docs/12) ---\n');
    src = cfg.opts.source;  fn = fieldnames(src);  on = {};
    for q = 1:numel(fn), on{end+1} = [fn{q} '=' src.(fn{q})]; end                  %#ok<AGROW>
    fprintf('Formulation    : %s\n', strjoin(on, ', '));
    fprintf('Incidence      : requested / of the generated blade [deg]  hub %+.2f / %+.2f   mean %+.2f / %+.2f   shroud %+.2f / %+.2f\n', ...
            [[le.station.i_req]; [le.station.i_real]]*deg);
    t = incidenceTerms(design.inlet, le.station(2).r);
    fprintf('                 requested mean = endwall term %+.4f + flow-angle term %+.4f; generated = requested %+.4f (surface tangent)\n', ...
            t.endwall*deg, t.flow*deg, le.gap_mean*deg);
    fprintf('Incidence set  : %s\n', design.provenance.incidence.text);
    fprintf('Thickness basis: %s\n', design.provenance.thickness);
    fprintf('LE thickness   : blade at the hub %.3f / %.3f, at the shroud %.3f / %.3f mm (inlet sizing / blade)  %s\n', 1e3*[le.metal.t_hub, le.metal.t_shr], ...
            ternary(le.metal.consistent, 'equal', '<- DIFFERENT'));
    fprintf('Blade length   : %.2f mm used in the blade loading, %.2f mm on the generated blade (Schiff App. C)%s\n', ...
            1e3*o.LB, 1e3*k.camber.LB, ternary(abs(k.camber.LB/o.LB - 1) > 0.01, '  <- DIFFERENT', ''));
    if isfield(design.bladeCount, 'candidates') && ~isempty(design.bladeCount.candidates)
        cd = design.bladeCount.candidates;
        for q = 1:numel(cd)
            fprintf('  Z = %2d       : %s  BL %.4f%s%s\n', cd(q).Z, ternary(cd(q).converged, 'converged', ['FAILED (' cd(q).reason ')']), ...
                    cd(q).BL, ternary(cd(q).BLok, '', '  above BLmax'), ternary(cd(q).selected, '  <- selected', ''));
        end
    end
    fprintf('Aungier (1995) eq (12), sin(beta1 from tangent) >= right side, inlet mean radius (r = %.3f mm), for information:\n', 1e3*le.station(2).r);
    fprintf('  %-30s %10s %10s %10s %6s %10s %10s %6s\n', 'reading', 'right side', 'requested', 'residual', 'met', 'generated', 'residual', 'met');
    for q = 1:numel(L.check)
        ck = L.check(q);
        fprintf('  %-30s %10.4f %10.4f %+10.1e %6s %10.4f %+10.1e %6s%s\n', ck.name, ck.rhs, ck.lhsRequested, ck.residualRequested, ...
                ternary(ck.passRequested, 'yes', 'no'), ck.lhsGenerated, ck.residualGenerated, ternary(ck.passGenerated, 'yes', 'no'), ...
                ternary(ck.attainable, '', '   unattainable: a sine cannot exceed 1'));
    end
    fprintf('  The requested angle is an input%s; the generated one is the tangent of the built surface.\n', ...
            ternary(strcmp(src.incidenceLimit, 'off'), '', ', here raised to the HYPOTHETICAL bound (D7)'));
    for q = 1:numel(design.notices), fprintf('  NOTICE: %s\n', design.notices{q}); end
    lt = design.lossTrace;
    if ~isempty(lt)
        fprintf('Loss trace     : points of eta_p\n');
        for q = 1:numel(lt.name), fprintf('  %-36s %7.3f   p0 after %8.2f kPa\n', lt.name{q}, lt.points(q), lt.P0out(q)/1e3); end
        fprintf('  %-36s %7.3f   closure %.0e\n', 'sum = 1 - eta_p', lt.total, lt.closure);
        d = design.diffuser;
        fprintf('Wall friction  : k = %.4f (provisional), c_f %.5f to %.5f, Re %.3g to %.3g (Schiff 6.34, 6.35)\n', ...
                d.k, min(d.Cf), max(d.Cf), min(d.Re), max(d.Re));
    end
end

if has(sec,'diffuser')
    d = design.diffuser;
    if isempty(d)
        fprintf('\n--- DIFFUSER ---\ndiffuserType = ''%s'': see the EXIT SYSTEM block (exitSystem.m).\n', cfg.diffuserType);
    else
        fprintf('\n--- VANELESS DIFFUSER (ch. 6) ---\n');
        if isfield(design, 'tipTransition')
            tt = design.tipTransition;
            fprintf('Tip transition : %s  Q %.4f -> %.4f  Cm2 %.1f -> %.1f m/s  dP0 %.3f %%\n', ...
                    tt.mode, tt.Q_in, tt.Q_out, o.Cm2, tt.Cm, 100*tt.dP0);
        end
        if isfield(d, 'complete') && ~d.complete
            fprintf('MARCH CHOKED   : stopped at r/r2 = %.3f, short of r5 -- last point is NOT the exit\n', d.RD(end));
        end
        fprintf('Geometry       : r3/r2=%.2f  b3/b2=%.2f  r5/r2=%.2f  b5/b3=%.2f  k=%.4f\n', ...
                d.r3/cfg.r2, d.b3/d.b2, d.r5/cfg.r2, d.b5/d.b3, d.k);
        fprintf('Widths         : b2=%.3f  b3=%.3f  b5=%.3f mm\n', ...
                d.b2*1000, d.b3*1000, d.b5*1000);
        fprintf('Flow angle     : %.2f -> %.2f deg\n', d.alpha(1)*deg, d.alpha5*deg);
        fprintf('Mach           : %.4f -> %.4f', d.M(1), d.M5);
        if d.M(1) > 1
            fprintf('   <- SUPERSONIC inlet: 1D frictional model at its validity edge');
        end
        fprintf('\n');
        fprintf('Static p       : %.1f -> %.1f kPa\n', d.p(1)/1000, d.p5/1000);
        fprintf('Velocity       : %.1f -> %.1f m/s\n', d.C(1), d.C5);
        fprintf('Cp / omega     : %.4f / %.4f\n', d.Cp, d.omega_loss);
        fprintf('Wrap           : %.1f deg\n', d.theta(end)*deg);
        fprintf('Total p loss   : P05/P02 = %.4f\n', d.P05/d.P02);
        if d.choked
            fprintf('WARNING: march stopped early -- meridional Mach reached 1.\n');
        end
    end
end

if has(sec,'exitsys') && isfield(design,'exitSys') && ~isempty(design.exitSys)
    e = design.exitSys;  v = e.vd;
    fprintf('\n--- VANED DIFFUSER (Aungier sec 6.7, ch. 9) -- angles from TANGENT ---\n');
    fprintf('Impeller exit  : alpha2 = %.2f deg, M2 = %.3f; target alpha3 = %.1f deg (6-13)\n', ...
            e.alpha2_t*deg, e.M2, e.alpha3_target*deg);
    fprintf('Vaneless gap   : r3/r2 = %.4f (6-25)%s, b3/b2 = %.3f%s\n', e.r3r2, ...
            ternary(e.r3r2InGuideline, '', ' <- outside 1.06-1.12 (sec 9.4)'), e.b3_b2, ...
            ternary(e.b3Binds, ' (b3 <= b2 binds, 6-14)', ''));
    fprintf('Leading edge   : alpha3 = %.2f deg, M3 = %.3f, beta3 = %.2f deg (i3 = %+.2f deg%s)%s\n', ...
            v.alpha3*deg, e.st3.M, v.beta3*deg, v.i3*deg, ...
            ternary(e.i3Raised, ', raised for choke margin', ''), ...
            ternary(v.beta3InWindow, '', ' <- outside 16-22 deg (sec 9.4)'));
    fprintf('Vanes          : Z_VD = %d (impeller Z = %d, sec 6.7 rule)\n', e.Z_VD, e.Z_I);
    fprintf('Sizing         : %s\n', v.sizingNote);
    fprintf('                 r4/r2 = %.4f (max %.4f: %s), beta4 = %.2f deg\n', ...
            v.r4/design.cfg.r2, e.r4max/design.cfg.r2, e.r4maxSource, v.beta4*deg);
    fprintf('Design params  : 2theta_c = %.2f deg (<= 11), L = %.3f (<= 1/3), AR = %.3f, L_B = %.2f mm\n', ...
            v.twoTheta, v.L, v.AR, 1e3*v.LB);
    fprintf('Blockage corr. : PR = %.3f, D = %.3f, K1 = %.4f, K2 = %.4f -> B4 = %.3f (9-9)%s\n', ...
            v.PR, v.D, v.K1, v.K2, v.B4, ternary(v.D > 3.5, '  <- D beyond Fig 9-2 data', ''));
    fprintf('Performance    : Cp = %.3f, loss omega = %.3f, deviation %.2f deg -> alpha4 = %.2f deg, M4 = %.3f\n', ...
            v.Cp, v.omega, v.deviation*deg, v.alpha4*deg, v.exit.M);
    fprintf('Throat / choke : C_r*A_th/A* = %.3f (target %.2f)%s\n', v.CrRatio, ...
            design.cfg.opts.vaned.CrMin, ternary(v.CrRatio < 1, '  <- CHOKED', ''));
    if ~isempty(e.ext)
        fprintf('Vaneless ext.  : r %.2f -> %.2f mm to the bend (Aungier sec 6.7)\n', 1e3*v.r4, 1e3*e.rBendIn);
    end
    if ~isempty(e.bend)
        b = e.bend;  w = e.deswirl;
        fprintf('\n--- RADIAL-TO-AXIAL BEND (Aungier 5.4, 5-56) ---\n');
        fprintf('Geometry       : inlet r = %.2f mm, Rm = %.2f mm, Rc,hub = %.2f mm, b/Rc = %.2f, b %.2f -> %.2f mm\n', ...
                1e3*e.rBendIn, 1e3*b.Rm, 1e3*b.Rch, b.bRc, 1e3*b.b(1), 1e3*b.b(end));
        fprintf('Flow           : swirl %.1f deg from axial at exit, M %.3f -> %.3f, loss omega = %.3f%s\n', ...
                b.exit.alpha_axial*deg, b.hist.M(1), b.exit.M, b.omega, ...
                ternary(b.areaCheckOK, '', '  <- area growth beyond (5-54)'));
        fprintf('\n--- AXIAL DESWIRL VANES (C&R 13.8; Saravanamuttoo 5.7, 5.29, 5.33-5.38) ---\n');
        for q = 1:numel(w.rows)
            r = w.rows(q);
            fprintf('Row %d          : %.1f -> %.1f deg, DH %.3f, DF %.3f, s/c %.3f, Z %d, chord %.2f mm, camber %.1f, dev %.1f, omega %.3f\n', ...
                    q, r.alphaIn*deg, r.alphaOut*deg, r.DH, r.DF, r.sc, r.Z, 1e3*r.chord, ...
                    r.camber*deg, r.deviation*deg, r.omega);
        end
        fprintf('Combustor inlet: swirl %.1f deg (<= %g), M6 = %.3f (<= %.2f) %s\n', w.alpha6*deg, ...
                design.cfg.opts.deswirl.swirlMax, w.M6, design.cfg.opts.deswirl.M6max, ...
                ternary(w.combustorOK, '(C&R 1.5.1 met)', '<- C&R 1.5.1 NOT met'));
    end
    fprintf('Envelope       : max gas-path radius %.2f mm (D = %.1f mm)%s\n', 1e3*e.rOuterMax, ...
            2e3*e.rOuterMax, ternary(e.fitsCasing, '', '  <- EXCEEDS opts.casing.rmax'));
    fprintf('Pressure ratio : impeller %.4f -> vane exit %.4f -> station %s %.4f\n', ...
            design.stage.PR_imp, e.PR_vd, e.stationOut, e.PR_stage);
end

if has(sec,'corr') && isfield(design,'corr') && ~isempty(design.corr)
    k = design.corr;
    fprintf('\n--- SIZE / REYNOLDS / CLEARANCE CORRECTION (C&R 8.57, 10.23-10.37) ---\n');
    if ~k.enabled
        fprintf('Physical corrections OFF (opts.corr.enabled = false)\n');
    end
    fprintf('Re chord       : %.3g (reference machine, D=%.0f mm: %.3g)  c = %.1f mm\n', ...
            k.Re, 1e3*cfg.opts.corr.Dref, k.Re_ref, 1e3*k.c);
    fprintf('Dissipation cd : %.5f vs %.5f reference  (beta_ref %.4f)\n', ...
            k.cd, k.cd_refMachine, k.betaRef);
    fprintf('Clearance      : eps/b2 = %.4f vs %.4f reference\n', k.epsb2, k.epsb2_ref);
    fprintf('d eta_p        : Re/size %+.4f  clearance %+.4f  calibration %+.4f  -> applied %+.4f\n', ...
            k.dEta_Re, k.dEta_cl, k.dEta_calib, k.applied);
    if isfield(design.coeff,'workMode') && strcmp(design.coeff.workMode,'specified')
        fprintf('Work input     : SPECIFIED I_B = %.4f (Aungier correlation off its reference design)\n', ...
                c.I_B);
    end
end

if has(sec,'stage') && isfield(design,'stage')
    st = design.stage;
    fprintf('\n--- STAGE LOSS BOOKKEEPING (total-to-total) ---\n');
    fprintf('                  PR        eta_p\n');
    fprintf('Impeller exit : %7.4f    %.4f   (eta_I %.4f on blade work, Aungier 6-9)\n', ...
            st.PR_imp, st.eta_p_imp, st.etaI);
    fprintf('Diffuser exit : %7.4f    %.4f   [%s]\n', st.PR_stage, st.eta_p_stage, st.source);
    fprintf('Stage target  : %7.4f    %.4f   (%s %.4f, size-corrected %+.4f)\n', ...
            st.PR_target_corr, st.eta_p_target, st.targetSource, st.eta_p_target_raw, st.dEta_size);
    fprintf('Stage eta_s   : %.4f (isentropic, at the delivered PR)\n', st.eta_s_stage);
    if isfinite(st.dEta_diffuser)
        fprintf('Downstream loss: model %.2f pts (P0 loss %.2f%%) vs %.2f pts implied by the target\n', ...
                100*st.dEta_diffuser, 100*st.dP0_diffuser, 100*st.dEta_implied);
    end
    fprintf('PR required   : %.4f (cycle, stage exit) -> delivered %+.2f%%  %s\n', ...
            st.PR_target, 100*st.PR_err, ...
            ternary(abs(st.PR_err) <= 1e-3, '(matched)', ...
              ternary(cfg.mode == 3, '<- mode 3: see stage-PR trim', ...
                      '<- modes 1/2 fix r2 and N; PR is not enforced')));
end

if has(sec,'envelope') && isfield(design,'envelope')
    ev = design.envelope;
    fprintf('\n--- VALIDITY ENVELOPE (%d warn, %d info) ---\n', ev.nWarn, ev.nInfo);
    for k = 1:numel(ev.items)
        it = ev.items(k);
        mark = '';
        if strcmp(it.status,'warn'), mark = '  <-- WARN'; end
        fprintf('  %-4s %-20s %10.4g   limit %-26s %s%s\n', upper(it.status), it.name, ...
                it.value, it.limit, it.source, mark);
    end
end

if has(sec,'accept') && isfield(design,'accept')
    A = design.accept;
    sts = designStatus(design);
    fprintf('\n--- ACCEPTANCE GATE (final state) : %s ---\n', ternary(~A.ok, 'REJECTED', ternary(sts.exploratory, 'EXPLORATORY, NOT ACCEPTED', 'ACCEPTED')));
    fprintf('  status               %s\n', sts.label);
    fprintf('  converged            %s\n', ternary(sts.converged, 'yes', 'no'));
    fprintf('  geometric margin     %+.2f %%   (with the contraction, C_r A_th/A* = %.3f)\n', 100*sts.margin_geo, sts.capacity);
    fprintf('  mean incidence       requested %+.2f, generated blade %+.2f deg\n', sts.i1_requested_deg, sts.i1_generated_deg);
    for q = 1:numel(sts.hypotheses),  fprintf('  HYPOTHESIS           %s\n', sts.hypotheses{q});  end
    for q = 1:numel(sts.experiments), fprintf('  EXPERIMENT           %s\n', sts.experiments{q}); end
    for q = 1:numel(sts.undeclared),  fprintf('  NOT DECLARED         %s\n', sts.undeclared{q});  end
    fprintf('  incidence setting    %s\n', design.provenance.incidence.text);
    fprintf('  blade thickness      %s\n', design.provenance.thickness);
    fprintf('  eligible for ranking %s (%s)\n', ternary(sts.rankable, 'yes', 'no'), sts.rankNote);
    for k = 1:numel(A.items)
        it = A.items(k);
        fprintf('  %-4s %-56s %12.6g  %-22s %s\n', ternary(it.ok, ternary(strcmp(it.kind, 'hypothesis'), 'met', 'ok'), ...
                ternary(strcmp(it.kind, 'hypothesis'), 'miss', 'FAIL')), it.name, ...
                it.value, it.limit, it.source);
    end
    if isfield(design, 'exportRejected') && design.exportRejected
        fprintf('  -> files written to %s (REJECTED), not to the accepted export folder\n', design.exportDir);
    elseif isfield(design, 'exportExploratory') && design.exportExploratory
        fprintf('  -> files written to %s (EXPLORATORY), not to the accepted export folder\n', design.exportDir);
    elseif isfield(design, 'exportSuppressed') && design.exportSuppressed
        fprintf('  -> no files written (opts.accept.onFail = ''none'')\n');
    end
end

if has(sec,'files') && ~isempty(design.files)
    fprintf('\n--- EXPORTED FILES ---\n');
    for k = 1:numel(design.files)
        fprintf('  %s\n', design.files{k});
    end
end

fprintf('\n');
end

% ======================================================================
function t = has(sec, name), t = any(strcmpi(sec, name)); end
function s = ternary(c, a, b), if c, s = a; else, s = b; end, end
