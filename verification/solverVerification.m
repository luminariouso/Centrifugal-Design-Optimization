function C = solverVerification(section, outFile)
% SOLVERVERIFICATION  Studies behind docs/11 (Sprint 1 solver verification).
%
%   solverVerification('forms')        the five effective fields of every case that
%                                      changes one thing at a time; no design is solved
%   solverVerification('effects')      D1-D4 one at a time and together, mode 1
%   solverVerification('count')        blade-count search; 13 against 14 blades
%   solverVerification('incidence')    requested against realized incidence
%   solverVerification('transition')   D4 x D5, loss trace, Johnston & Dean
%   solverVerification('thickness')    D6: passage and leading-edge thickness apart
%   solverVerification('limit')        D7: Aungier (1995) eq (12)
%   solverVerification('friction')     D10: c_f, Re, sensitivity
%   solverVerification('attribution')  contributions to margin and efficiency
%   solverVerification('mode3')        fresh mode 3; 13/14; fixed angle against search
%   solverVerification('resolution')   the same on finer grids
%   solverVerification(section, 'results/xx.txt')   write to a file
%
% JetCat duty only (0.9 kg/s, r2 = 63.5 mm, 287 K, 94 598 Pa). Every value
% is computed by the package; nothing is fitted. Cases that did not converge
% or break a rule are printed with their status; no ranking is made here.
% BASE OF THE COMPARISONS: studies that change one thing at a time start from
% the named LEGACY forms, whatever the package defaults are. 'D1' in a table
% means legacy + D1, with D2 to D4 off. Every solve reads the forms back
% from the finished configuration (formulationOf.m) and stops if they differ.
% OUTPUT  C: only from 'forms', struct array with name, effective, source.
here = fileparts(mfilename('fullpath'));  addpath(fileparts(here));  addpath(here);
fid = 1;  if nargin > 1 && ~isempty(outFile), fid = fopen(outFile, 'w'); end
ws = warning('off', 'all');
fprintf(fid, 'solverVerification(''%s'')\n', section);
ds = {};  df = {};  C = [];                             % mode 3 designs, kept for the second table
switch section
case 'forms'
    L = effectsCases();  F = {'F1','F6','D2','D3','D4','D6'};
    for m = 0:2^6-1, L{end+1} = [{'legacy'}, F(bitand(m, 2.^(0:5)) > 0)]; end           %#ok<AGROW>
    fprintf(fid, 'cases of ''effects'' (first 11) and ''attribution'' (64); effective fields of the finished configuration\n');
    fprintf(fid, '%-24s %-16s %-10s %-8s %-11s %-11s %s\n', 'case', 'effective', 'stations', 'midArea', 'camberLength', 'exitW2', 'tipDistortion');
    for q = 1:numel(L)
        o = sourceOptions(L{q}{:});  c = [];  evalc('c = meanlineConfig(1, ''model'', ''jetcat'', o{:});');  s = c.opts.source;
        C = [C, struct('name', name(L{q}), 'effective', formulationOf(c), 'source', s)];  %#ok<AGROW>
        fprintf(fid, '%-24s %-16s %-10s %-8s %-11s %-11s %s\n', C(q).name, C(q).effective, s.shroudStations, s.midArea, s.camberLength, s.exitW2, s.tipDistortion);
    end
case 'effects'
    head(fid);
    L = effectsCases();
    len = cell(numel(L), 1);
    for q = 1:numel(L)
        d = solve(1, L{q}{:});  row(fid, name(L{q}), d);
        g = d.geom;  n = numel(g.zeta);  i = round(0.1*(n - 1)) + 1;
        s = [0; cumsum(hypot(diff(g.shr_z(:)), diff(g.shr_r(:))))];
        len{q} = sprintf('%-30s %8.2f %8.2f %8.2f %12.4f %12.1f %12.1f\n', name(L{q}), 1e3*d.outer.LB, 1e3*d.checks.camber.LB, 1e3*d.checks.camber.LB3D, ...
                         s(i)/s(end), 1e6*d.checks.camber.A_ann(round((n+1)/2)), 1e6*0.5*(d.cfg.m_dot/(d.inlet.state.rho1*d.inlet.state.Cm1) + d.outer.A2));
    end
    fprintf(fid, '\nBlade length [mm], shroud station spacing, net annulus at mid passage [mm2]\n%-30s %8s %8s %8s %12s %12s %12s\n', ...
            'case', 'used', 'App. C', '3D line', 's/L at 0.10', 'generated', 'mean of ends');
    fprintf(fid, '%s', len{:});
case 'count'
    S = {'D1','D2','D3','D4'};
    sets = {S, [S {'D6'}], [S {'D6','D7'}]};
    for q = 1:numel(sets)
        d = solve(1, sets{q}{:});
        fprintf(fid, '\n%s, mode 1, 80 000 rpm: selected Z = %d\n', name(sets{q}), d.outer.ZI_round);
        cand(fid, d);
        a = solve(1, sets{q}{:}, {'opts.outer.LBratio', 0.6, 'opts.outer.Z0', 30, 'opts.inlet.ZI_guess', 9});
        b = solve(1, sets{q}{:}, {'opts.outer.LBratio', 1.8, 'opts.outer.Z0', 7, 'opts.inlet.ZI_guess', 25});
        fprintf(fid, '  other starting values (L_B 0.6 r2, Z 30 | L_B 1.8 r2, Z 7): Z %d | %d, L_B changes by %.1e | %.1e m\n', ...
                a.outer.ZI_round, b.outer.ZI_round, a.outer.LB - d.outer.LB, b.outer.LB - d.outer.LB);
        head(fid);
        for z = 13:14, row(fid, sprintf('forced %d', z), solve(1, sets{q}{:}, {'opts.outer.Zforce', z})); end
    end
    fprintf(fid, '\nIteration exhaustion on purpose (outer loop limited to 2 passes)\n');
    d = solve(1, S{:}, {'opts.outer.MaxIter', 2});
    cand(fid, d);  s = designStatus(d);
    fprintf(fid, '  status "%s", ranking value %g\n', s.label, s.eta_p_rank);
    fprintf(fid, '\nBlade-length loop exhausted on purpose (1 pass)\n');
    d = solve(1, S{:}, {'opts.outer.LBmaxPass', 1});  cand(fid, d);  s = designStatus(d);
    fprintf(fid, '  status "%s", ranking value %g\n', s.label, s.eta_p_rank);
    fprintf(fid, '\nBlade-length loop driven into oscillation on purpose (starting relaxation 2.0 instead of 1)\n');
    cand(fid, solve(1, S{:}, {'opts.outer.LBrelax', 2.0, 'opts.outer.Zforce', 14}));
case 'incidence'
    S = {'D1','D2','D3','D4'};  deg = 180/pi;
    sets = {{'legacy'}, S, [S {'D6'}], [S {'D7'}], [S {'D6','D7'}]};
    fprintf(fid, 'angles in deg from meridional; i = beta - alpha''; formula = tangent-weighted mean, see leadingEdgeIncidence.m\n');
    fprintf(fid, '%-22s %-7s %8s %9s %9s %9s %9s %9s %9s\n', 'case', 'station', 'r [mm]', 'alpha1p', 'beta req', 'beta gen', 'formula', 'i req', 'i gen');
    for q = 1:numel(sets)
        d = solve(1, sets{q}{:});  le = d.checks.leadingEdge;
        for k = 1:3
            t = le.station(k);
            fprintf(fid, '%-22s %-7s %8.3f %9.3f %9.3f %9.3f %9.3f %+9.3f %+9.3f\n', name(sets{q}), t.name, 1e3*t.r, ...
                    [t.alpha1p t.beta_req t.beta_real t.formula t.i_req t.i_real]*deg);
        end
        m = le.metal;
        fprintf(fid, '%-22s blade thickness at the hub %.4f/%.4f, at the shroud %.4f/%.4f mm (sizing/blade), equal: %d;  net annulus need %.1f, requested angle %.1f, generated %.1f mm2 (%+.2f %%)\n', ...
                '', 1e3*[m.t_hub m.t_shr], m.consistent, 1e6*[m.A_need m.A_req m.A_real], 100*(m.A_real/m.A_need - 1));
        fprintf(fid, '%-22s ds/dzeta at the leading edge: hub %.2f, shroud %.2f mm;  C_r A_th/A*: requested angle %.3f, generated %.3f\n', ...
                '', 1e3*le.sPrime, d.throat.CrRatio, d.checks.CrRatio_real);
    end
    % where the gap comes from, for the case of the audit
    d = solve(1, S{:}, 'D6', 'D7');  le = d.checks.leadingEdge;  in = d.inlet;
    f = (in.r1m - in.r1h)/(in.r1s - in.r1h);  lin = in.beta1h + f*(in.beta1s - in.beta1h);
    eqw = atan((1-f)*tan(in.beta1h) + f*tan(in.beta1s));
    fprintf(fid, '\nTapered case with the hypothetical limit: gap at the mean radius %.3f deg\n', le.gap_mean*deg);
    fprintf(fid, '  mean of tangents instead of mean of angles, equal weights: %+.3f deg\n', (eqw - lin)*deg);
    fprintf(fid, '  unequal length per station of hub and shroud:              %+.3f deg\n', (le.station(2).formula - eqw)*deg);
    fprintf(fid, '  finite difference on the surface, %d points:              %+.3f deg\n', numel(d.geom.zeta), (le.station(2).beta_real - le.station(2).formula)*deg);
    tgt = le.station(2).i_req*deg;
    g = @(x) realized(S, x) - tgt;
    x = fzero(g, [tgt, tgt + 6], optimset('TolX', 1e-4));
    dd = solve(1, S{:}, 'D6', {'opts.inlet.i1_bar_deg', x});
    fprintf(fid, '  to realize %.2f deg the linear law must be asked for %.2f deg:\n', tgt, x);
    head(fid);  row(fid, 'requested = target', d);  row(fid, 'realized = target', dd);
case 'transition'
    S = {'legacy','D1','D2','D3'};
    for q4 = 0:1
        for q5 = 0:1
            L = S;  if q4, L{end+1} = 'D4'; end, if q5, L{end+1} = 'D5'; end          %#ok<AGROW>
            d = solve(1, L{:});  lt = d.lossTrace;  o = d.outer;
            fprintf(fid, '\nlambda in the %s, transition %s: Z %d, beta2 %.2f deg, b2 %.3f mm, lambda %.4f\n', ...
                    pick(q4, 'work equation (Aungier 1995 eq 17)', 'exit area (legacy)'), d.tipTransition.mode, ...
                    o.ZI_round, o.beta2*180/pi, 1e3*d.geom.b2geo, o.lambda);
            fprintf(fid, '  Cm2 used %.2f, mean over A2 %.2f, core %.2f m/s;  A2 %.1f mm2 = %.4f of 2 pi r2 b2;  Q into the diffuser before the transition %.4f\n', ...
                    o.Cm2, o.Cm2_mean, o.Cm2_core, 1e6*o.A2, o.A2/d.tipTransition.A, d.tipTransition.Q_in);
            fprintf(fid, '  %-36s %10s %12s %10s\n', 'step', 'ds/R', 'eta_p points', 'p0 after');
            fprintf(fid, '  %-36s %10s %12s %10.2f kPa\n', 'inlet total', '', '', d.cfg.P0_1/1e3);
            for k = 1:numel(lt.name), fprintf(fid, '  %-36s %10.5f %12.3f %10.2f kPa\n', lt.name{k}, lt.dsR(k), lt.points(k), lt.P0out(k)/1e3); end
            fprintf(fid, '  %-36s %10.5f %12.3f   PR %.4f, eta_p %.4f, eta_s %.4f, closure %.0e\n', 'sum', sum(lt.dsR), lt.total, d.stage.PR_stage, d.stage.eta_p_stage, d.stage.eta_s_stage, lt.closure);
            j = lt.JD;
            fprintf(fid, '  Johnston & Dean (26), incompressible: AR %.4f as mixed here -> %.3f %% of p02; charged %.3f %% (M %.3f, swirl %.2f)\n', ...
                    j.AR_charged, 100*j.dP0_incomp, 100*j.dP0_charged, j.M2, j.swirl);
            fprintf(fid, '     metal wake only AR %.4f -> %.3f %%;  metal and distortion AR %.4f (wake fraction %.3f) -> %.3f %%\n', ...
                    j.AR_metal, 100*j.dP0_metal, j.AR_total, j.wake_total, 100*j.dP0_total);
        end
    end
    fprintf(fid, '\nLow-Mach limit of the compressible balance against (26): same area ratio, tip state scaled down\n');
    d = solve(1, S{:}, 'D4');  o = d.outer;  A = d.tipTransition.A;
    fprintf(fid, '  %8s %14s %14s %10s\n', 'M2', 'balance dp0', '(26) dp0', 'ratio');
    for sc = [1 0.5 0.2 0.05]
        u = o;  u.Cm2 = sc*o.Cm2;  u.Cu2 = sc*o.Cu2;  u.C2 = sc*o.C2;
        u.T2 = o.T2;  u.P2 = o.P2;  u.rho2 = o.rho2;
        u.T02 = u.T2 + u.C2^2/(2*d.gas.cp);  u.P02 = u.P2*(u.T02/u.T2)^(d.gas.gamma/(d.gas.gamma-1));
        tt = impellerTipTransition(u, d.geom.b2geo, d.cfg.r2, sc*d.cfg.m_dot, d.gas, 'mixedOut');
        AR = sc*d.cfg.m_dot/(u.rho2*u.Cm2)/A;  jd = 0.5*tt.rho*tt.Cm^2*((1-AR)/AR)^2;
        fprintf(fid, '  %8.3f %14.4g %14.4g %10.4f\n', tt.M, u.P02 - tt.P02, jd, (u.P02 - tt.P02)/jd);
    end
case 'thickness'
    S = {'D1','D2','D3','D4'};  r2 = 0.0635;
    fprintf(fid, ['Published: blade thickness in the passage 0.03 r2 at the hub, 0.01 r2 at the shroud (Casey & Robinson 2021, p. 649, stress example).\n' ...
                  'Assumed, not published: leading-edge thickness as a fraction of it (0.5 in case D6), blend over 10 %% of length (elliptical, ''tapered'' law).\n']);
    head(fid);
    row(fid, 'package 0.04/0.04, LE 0.02', solve(1, S{:}));
    tp = {'opts.geom.ThicknessLaw', 'tapered', 'opts.geom.TaperRatio', 1/3, 'opts.geom.tB2', 0.03*r2};
    for f = [1 0.75 0.5 0.25]
        row(fid, sprintf('C&R passage, LE = %.2f x', f), solve(1, S{:}, [tp, {'opts.inlet.tB1', f*0.03*r2}]));
    end
    row(fid, 'uniform 0.02/0.02, LE 0.01', solve(1, S{:}, {'opts.inlet.tB1', 0.01*r2, 'opts.geom.tB2', 0.02*r2}));
    row(fid, 'C&R, LE 0.5x, linear blend*', solve(1, S{:}, [tp, {'opts.inlet.tB1', 0.015*r2, 'opts.geom.LEfrac', 0.20}]));
    fprintf(fid, '* blend length doubled to 20 %%, to show how much the assumed blend matters\n');
    d = solve(1, S{:}, 'D6');  th = d.geom.thickness;  om = d.duty.omega;  in = d.inlet;
    fprintf(fid, '\nRoot stress of the inducer blade from its own centrifugal force only, C&R (19.3), (19.6), radial fibres, no bending:\n');
    Ft_h = @(tr) ((in.r1s^2-in.r1h^2)/2 + (tr-1)/(in.r1s-in.r1h)*((in.r1s^3-in.r1h^3)/3 - in.r1h*(in.r1s^2-in.r1h^2)/2));
    mats = {'aluminium alloy, 2700 kg/m3', 2700, 250; 'titanium alloy, 4430 kg/m3', 4430, 830};   % C&R table 19.1, p. 648
    for k = 1:2
        fprintf(fid, '  %-30s uniform %.0f MPa, tapered 1:3 %.0f MPa (Ft/Fu = %.3f); proof stress at room temperature %d MPa\n', mats{k,1}, mats{k,2}*om^2*[Ft_h(1) Ft_h(1/3)]/1e6, th.FtFu, mats{k,3});
    end
    fprintf(fid, '  impeller exit total temperature %.0f K\n', d.outer.T02);
    fprintf(fid, '  blade thickness at the shroud (not a casing wall): passage %.3f mm, leading edge %.4f mm\n', 1e3*[d.geom.thick_shr(51) d.geom.thick_shr(1)]);
case 'limit'
    S = {'D1','D2','D3','D4'};  deg = 180/pi;
    sets = {{'legacy'}, S, [S {'D6'}], [S {'D6','D7'}]};
    fprintf(fid, 'Aungier (1995) eq (12), p. 4: sin(beta1) >= 1.2 W1/a1*'' (angles from tangent), mean radius\n');
    fprintf(fid, '%-22s %8s %8s %8s %8s | %8s %-13s | %8s %-6s %8s\n', 'case', 'W1', 'a1*''', 'M1''', 'sin b1', 'printed', 'attainable?', 'hypoth.', 'met?', 'i1 need');
    for q = 1:numel(sets)
        L = solve(1, sets{q}{:}); L = L.checks.incidenceLimit;
        fprintf(fid, '%-22s %8.2f %8.2f %8.3f %8.4f | %8.4f %-13s | %8.4f %-6s %+8.2f\n', name(sets{q}), L.W1, L.aStar, L.Mw1, L.sinBeta1, ...
                L.printed.bound, pick(L.printed.attainable, 'yes', 'NO, above 1'), L.meridional.bound, pick(L.meridional.met, 'yes', 'no'), L.meridional.i1_required*deg);
    end
    fprintf(fid, '\nmeridional reading = HYPOTHESIS, off by default\n');
    head(fid);  row(fid, name(sets{3}), solve(1, sets{3}{:}));  row(fid, name(sets{4}), solve(1, sets{4}{:}));
case 'friction'
    S = {'D1','D2','D3','D4'};
    d = solve(1, S{:});  f = d.diffuser;
    fprintf(fid, 'c_f = k (1.8e5/Re)^0.2, Re = rho C b/mu (Schiff 6.34, 6.35, p. 82-83), k = %.3f\n', f.k);
    fprintf(fid, '  %8s %10s %10s %8s %8s %8s\n', 'r/r2', 'Re', 'c_f', 'M', 'alpha', 'b [mm]');
    for x = [1 1.1 1.2 1.4 1.6 1.8]
        [~, i] = min(abs(f.RD - x));
        fprintf(fid, '  %8.3f %10.0f %10.5f %8.3f %8.2f %8.3f\n', f.RD(i), f.Re(i), f.Cf(i), f.M(i), f.alpha(i)*180/pi, 1e3*f.b(i));
    end
    fprintf(fid, '  length mean c_f %.5f, range %.5f to %.5f\n', mean(f.Cf), min(f.Cf), max(f.Cf));
    fprintf(fid, '\n  %8s %10s %8s %8s %8s %10s\n', 'k', 'mean c_f', 'PR', 'eta_p', 'eta_s', 'points');
    ks = [0.0053 0.0056 0.0075 0.009 0.010 0.0105 0.011 0.025];
    for k = ks
        e = solve(1, S{:}, {'opts.diffuser.k', k});
        fprintf(fid, '  %8.4f %10.5f %8.4f %8.4f %8.4f %+10.2f\n', k, mean(e.diffuser.Cf), e.stage.PR_stage, e.stage.eta_p_stage, e.stage.eta_s_stage, 100*(e.stage.eta_p_stage - d.stage.eta_p_stage));
    end
    a = solve(1, S{:}, {'opts.diffuser.k', 0.0099});  b = solve(1, S{:}, {'opts.diffuser.k', 0.0101});
    s = (b.stage.eta_p_stage - a.stage.eta_p_stage)/0.0002;
    fprintf(fid, '  d(eta_p)/dk = %.3f at k = 0.010: %.2f points per 10 %% of k; d(eta_p)/d(mean c_f) = %.3f\n', s, 100*s*0.001, ...
            (b.stage.eta_p_stage - a.stage.eta_p_stage)/(mean(b.diffuser.Cf) - mean(a.diffuser.Cf)));
case 'attribution'
    % Shapley value: the effect of each correction averaged over all orders,
    % from all 64 combinations, each with its own converged blade count.
    F = {'F1','F6','D2','D3','D4','D6'};  n = numel(F);  lab = {'margin', 'eta_p', 'PR'};
    V = nan(2^n, 3);  Z = nan(2^n, 1);  bad = 0;
    for m = 0:2^n-1
        d = solve(1, 'legacy', F{bitand(m, 2.^(0:n-1)) > 0});
        V(m+1,:) = [100*d.throat.margin_geo, 100*d.stage.eta_p_stage, d.stage.PR_stage];  Z(m+1) = d.outer.ZI_round;
        if ~d.converged.all, bad = bad + 1; V(m+1,:) = NaN; end
    end
    fprintf(fid, 'mode 1, 64 designs, not converged: %d (would be NaN and visible below)\n', bad);
    fprintf(fid, '%-6s %14s %14s %14s\n', 'cause', 'margin points', 'eta_p points', 'PR');
    sh = zeros(n, 3);
    for q = 1:n
        for m = 0:2^n-1
            if bitand(m, 2^(q-1)), continue; end
            k = sum(bitand(m, 2.^(0:n-1)) > 0);
            w = factorial(k)*factorial(n-1-k)/factorial(n);
            sh(q,:) = sh(q,:) + w*(V(m+2^(q-1)+1,:) - V(m+1,:));
        end
        fprintf(fid, '%-6s %+14.2f %+14.3f %+14.4f\n', F{q}, sh(q,:));
    end
    fprintf(fid, '%-6s %+14.2f %+14.3f %+14.4f   from %.2f %%, %.2f %%, %.4f (Z %d) to %.2f %%, %.2f %%, %.4f (Z %d)\n', 'sum', sum(sh), V(1,:), Z(1), V(end,:), Z(end));
case 'mode3'
    S = {'D1','D2','D3','D4'};
    fprintf(fid, ['complete search: designPoint scans phi with r2 <= 63.5 mm, minimises the inducer tip Mach number over the inlet\n' ...
                  'angle, then N is trimmed at fixed r2 until the stage total-to-total PR is 3.600.\n' ...
                  'fixed angle: the same duty and trim with the inlet angle kept at 60 deg (speed adjustment only).\n']);
    head(fid);
    sets = {{'legacy'}, S, [S {'D6'}], [S {'D6','D7'}]};
    for q = 1:numel(sets)
        ds{q} = solve(3, sets{q}{:});  df{q} = solve(3, sets{q}{:}, {'opts.designPoint.optimizeInlet', false});   %#ok<AGROW>
        row(fid, [name(sets{q}) ' search'], ds{q});
        row(fid, [name(sets{q}) ' fixed 60'], df{q});
    end
    for q = 2:4
        for z = 13:14, row(fid, sprintf('%s Z=%d', name(sets{q}), z), solve(3, sets{q}{:}, {'opts.outer.Zforce', z})); end
    end
    fprintf(fid, '\nWhat the search decided and what the trim changed\n%-30s %8s %8s %9s %9s %6s %12s  %s\n', 'case', 'phi*', 'r2 [mm]', 'N search', 'N trimmed', 'solves', 'PR/3.6 - 1', 'binding limit');
    for q = 1:numel(sets)
        for h = 1:2
            if h == 1, d = ds{q};  t = ' search'; else, d = df{q};  t = ' fixed 60'; end
            dp = d.cfg.designPoint;  tr = dp.trim;  b = 'none';
            if ~isempty(dp.binding), b = strjoin(cellstr(dp.binding), ', '); end
            fprintf(fid, '%-30s %8.4f %8.3f %9.1f %9.1f %6d %+12.2e  %s\n', [name(sets{q}) t], dp.phi, 1e3*d.cfg.r2, tr.N0, tr.N, numel(tr.hist.N), d.stage.PR_stage/3.6 - 1, b);
        end
    end
case 'resolution'
    S = {'D1','D2','D3','D4'};
    G = {{}, res(160, 201, 80, 41, 800), res(640, 401, 160, 81, 1600)};  g = {'base', 'fine', 'finest'};
    fprintf(fid, 'grids: inlet slices / contour points / quasi-normal steps / span layers / diffuser steps\n  base 40/101/40/21/400, fine 160/201/80/41/800, finest 640/401/160/81/1600\n');
    head(fid);
    for mode = [1 3]
        sets = {S, [S {'D6'}], [S {'D6','D7'}]};
        for q = 1:numel(sets)
            for z = 13:14
                for k = 1:3
                    if mode == 3 && k == 3, continue; end                 % one refinement is enough to show the trend
                    row(fid, sprintf('m%d %s Z%d %s', mode, strrep(name(sets{q}), 'D1+D2+D3+D4', 'D1-4'), z, g{k}), ...
                        solve(mode, sets{q}{:}, [{'opts.outer.Zforce', z}, G{k}]));
                end
            end
        end
    end
otherwise
    error('solverVerification: unknown section %s', section);
end
warning(ws);
if fid > 1, fclose(fid); end
if nargout == 0, clear C; end
end

% ======================================================================
function L = effectsCases()
L = {{'legacy'}, {'legacy','F1'}, {'legacy','F6'}, {'legacy','D1'}, {'legacy','D2'}, {'legacy','D3'}, {'legacy','D4'}, ...
     {'legacy','D1','D2'}, {'legacy','D1','D2','D3'}, {'D1','D2','D3','D4'}, {'D1','D2','D3','D4','D6'}};
end

function d = solve(mode, varargin)
% Named items as in sourceOptions.m; they always include a base. Trailing
% cell argument: extra name/value pairs.
x = {};
if ~isempty(varargin) && iscell(varargin{end}), x = varargin{end};  varargin(end) = []; end
o = sourceOptions(varargin{:});
b = {'opts.export.writeCSV', false, 'opts.export.writeBladeGen', false, 'opts.export.writeSurfaces', false};
if mode == 1, b = [b, {'model', 'jetcat'}]; else, b = [b, {'m_dot', 0.9, 'PR', 3.6, 'opts.designPoint.r2max', 0.0635}]; end
evalc('d = meanlineSolve(meanlineConfig(mode, b{:}, o{:}, x{:}));');
for k = 1:2:9                                           % the five fields come first in o
    p = strsplit(o{k}, '.');
    if ~strcmp(d.cfg.opts.source.(p{3}), o{k+1}), error('solverVerification: %s is %s, asked for %s', o{k}, d.cfg.opts.source.(p{3}), o{k+1}); end
end
end

function i = realized(S, x)
d = solve(1, S{:}, 'D6', {'opts.inlet.i1_bar_deg', x});
i = d.checks.leadingEdge.station(2).i_real*180/pi;
end

function a = res(ns, np, nc, nl, nd)
a = {'opts.inlet.Nslice', ns, 'opts.geom.Npts', np, 'opts.geom.Nchi', nc, 'opts.throat.Nlayers', nl, 'opts.diffuser.Nstep', nd};
end

function s = name(L)
L = L(~strcmp(L, 'legacy'));
if isempty(L), s = 'legacy'; else, s = strjoin(L, '+'); end
end

function head(fid)
fprintf(fid, '%-30s %8s %8s %3s %7s %6s %6s %6s %6s %6s %7s %7s %6s %6s %7s %7s %7s %s\n', 'case', 'N rpm', 'dPR', 'Z', 'BL', ...
        'L_B', 'a1''', 'i req', 'i gen', 'beta2', 'b2', 'margin', 'CrA/A*', '(gen)', 'PR', 'eta_p', 'eta_s', 'warn / status');
end

function row(fid, tag, d)
le = d.checks.leadingEdge.station(2);  s = designStatus(d);  deg = 180/pi;
if d.cfg.mode == 3, e = sprintf('%+.0e', d.stage.PR_err); else, e = '-'; end
f = d.accept.failed;  if isempty(f), f = ''; else, f = [' | fails: ' strjoin(f, '; ')]; end
if ~isempty(s.hypotheses), f = [f ' | HYPOTHESIS D7']; end
fprintf(fid, '%-30s %8.0f %8s %3d %7.4f %6.2f %6.2f %+6.2f %+6.2f %6.2f %7.3f %+7.2f %6.3f %6.3f %7.4f %7.4f %7.4f %dw %s%s\n', ...
        tag, d.cfg.N, e, d.outer.ZI_round, d.outer.BL, 1e3*d.outer.LB, d.cfg.opts.inlet.alpha1p_bar_deg, le.i_req*deg, le.i_real*deg, ...
        d.outer.beta2*deg, 1e3*d.geom.b2geo, 100*d.throat.margin_geo, d.throat.CrRatio, d.checks.CrRatio_real, ...
        d.stage.PR_stage, d.stage.eta_p_stage, d.stage.eta_s_stage, d.envelope.nWarn, s.label, f);
end

function cand(fid, d)
c = d.bladeCount.candidates;
for q = 1:numel(c)
    fprintf(fid, '  Z %2d  converged %d  passes %2d  residual %+.1e m  oscillated %d  L_B %.4f mm  W1 %.2f  W2 %.2f  BL %.4f  %s%s\n', ...
            c(q).Z, c(q).converged, c(q).iters, c(q).residual, c(q).oscillated, 1e3*c(q).LB, c(q).W1, c(q).W2, c(q).BL, ...
            pick(c(q).selected, '<- selected', pick(c(q).BLok, '', 'BL above 0.90')), pick(isempty(c(q).reason), '', ['  FAILED: ' c(q).reason]));
end
end

function s = pick(c, a, b), if c, s = a; else, s = b; end, end
