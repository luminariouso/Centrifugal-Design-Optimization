function inletStudy(section, outFile)
% INLETSTUDY  Studies behind docs/12: requested against generated incidence.
%
%   inletStudy('reproduce')   Aungier (1995) eq (12), both sides, both readings
%   inletStudy('imposed')     D7 off, prescribed incidence: imposed and generated angles
%   inletStudy('continuity')  discretisation error apart from the angle law
%   inletStudy('target')      fixed against updated target, traces, failures
%   inletStudy('blind')       margin and efficiency over the requested incidence
%   inletStudy('mode1')       all cases, 80 000 rpm, selected count, 13 and 14
%   inletStudy('mode3a'), inletStudy('mode3b')   the same, full search to PR 3.600
%   inletStudy('fine1'), inletStudy('fine3')     finer grids, mode 1 and mode 3
%   inletStudy('warnings')    validity warnings of the main cases, by name
%   inletStudy('identity')    requested incidence = endwall + flow-angle term; generated
%   inletStudy('ratios')      geometric and contracted throat ratios, 14 blades
%   inletStudy('refine')      cases C and V at three resolutions, all digits, mode 1
%   inletStudy('refine3')     case C, mode 3, base and fine, each with its own full search
%   inletStudy('refine3fixed')  case C at the speed, inlet angle and count of the base mode 3 design, three resolutions
%   inletStudy('ranking')     which studies may be ranked by efficiency, and why not
%   inletStudy('dump', 'inlet_reference.json')   cases for independent_inlet.py and the figure
%   inletStudy(section, 'results/xx.txt')        write to a file
%
% JetCat duty: 0.9 kg/s, 287 K, 94 598 Pa, r2 = 63.5 mm. D1 to D4 on in every
% case. D5 mixedOut and k = 0.010 throughout. Nothing is fitted.
%
% CASES (letters used in docs/12)
%   A  D7 off, requested mean incidence 0, inlet sized by Schiff (3.54)
%   B  generated mean incidence 0,  inlet sized by Schiff (3.54)     EXPERIMENT
%   C  generated mean incidence 0,  inlet sized with generated angles EXPERIMENT
%   H  D7 on the requested angle (docs/11)                           HYPOTHESIS
%   F  generated incidence = the value H requested, held fixed       HYPOTHESIS
%   U  generated incidence on the bound of the final state, (3.54)   HYPOTHESIS
%   V  the same, inlet sized with the generated angles               HYPOTHESIS
here = fileparts(mfilename('fullpath'));  addpath(fileparts(here));  addpath(here);
fid = 1;  if nargin > 1 && ~isempty(outFile), fid = fopen(outFile, 'w'); end
ws = warning('off', 'all');  deg = pi/180;
if ~strcmp(section, 'dump'), fprintf(fid, 'inletStudy(''%s'')\n', section); end
switch section
case 'reproduce'
    fprintf(fid, ['Aungier (1995) eq (12): sin(beta1 from tangent) = cos(beta1 from meridional) >= right side\n' ...
                  'station: inlet mean radius; flow state of the converged inlet; D1-D4 + D6, 14 blades\n\n']);
    L = {'mode 1, D7 on', 1, {'D6', 'D7'}; 'mode 1, D7 off', 1, {'D6'}; 'mode 3, D7 on', 3, {'D6', 'D7'}; 'mode 3, D7 off', 3, {'D6'}};
    fprintf(fid, '%-16s %-30s %9s | %9s %9s %12s %5s | %9s %9s %12s %5s | %8s\n', 'case', 'reading', 'right', 'i req', 'left', 'residual', 'met', 'i gen', 'left', 'residual', 'met', 'margin');
    for q = 1:size(L, 1)
        d = solve(L{q,2}, L{q,3}, {'opts.outer.Zforce', 14});  le = d.checks.leadingEdge.station(2);
        for ck = d.checks.incidenceLimit.check
            fprintf(fid, '%-16s %-30s %9.5f | %+9.4f %9.5f %+12.3e %5s | %+9.4f %9.5f %+12.5f %5s | %+7.3f%%%s\n', L{q,1}, ck.name, ck.rhs, le.i_req/deg, ck.lhsRequested, ...
                    ck.residualRequested, yn(ck.passRequested), le.i_real/deg, ck.lhsGenerated, ck.residualGenerated, yn(ck.passGenerated), 100*d.throat.margin_geo, ...
                    pick(ck.attainable, '', '  right side above 1: unattainable'));
        end
        if q == 1 || q == 3, room(fid, d); end
    end
case 'imposed'
    fprintf(fid, 'D7 off. Requested mean incidence prescribed; imposed = Schiff (3.54), generated = tangent of the built surface. Angles from meridional [deg].\n');
    fprintf(fid, 'q = (ds/dzeta)shroud/(ds/dzeta)hub at the leading edge. 14 blades.\n\n');
    for g = 1:2
        x = pick(g == 1, {}, {'D6'});
        for i = [0 2 4 6 8]
            d = solve(1, x, {'opts.outer.Zforce', 14, 'opts.inlet.i1_bar_deg', i});  le = d.checks.leadingEdge;  in = d.inlet;
            fprintf(fid, '%s, i = %+g\n', pick(g == 1, 'D1-D4', 'D1-D4 + D6'), i);
            fprintf(fid, '  %-7s %8s %9s | %9s %9s | %9s %9s %9s\n', 'station', 'r [mm]', 'flow', 'imposed', 'generated', 'i imposed', 'i gener.', 'gap');
            for k = 1:3
                t = le.station(k);
                fprintf(fid, '  %-7s %8.3f %9.3f | %9.3f %9.3f | %+9.3f %+9.3f %+9.3f\n', t.name, 1e3*t.r, t.alpha1p/deg, t.beta_req/deg, t.beta_real/deg, t.i_req/deg, t.i_real/deg, (t.i_real - t.i_req)/deg);
            end
            f = (in.r1m - in.r1h)/(in.r1s - in.r1h);  bl = in.beta1h + f*(in.beta1s - in.beta1h);
            eq = atan((1-f)*tan(in.beta1h) + f*tan(in.beta1s));
            fprintf(fid, '  gap at the mean: tangents instead of angles %+.3f, unequal length per station %+.3f, finite difference %+.3f deg;  ds/dzeta hub %.2f, shroud %.2f mm, q %.4f;  i1s/i1h %.4f\n', ...
                    (eq - bl)/deg, (le.station(2).formula - eq)/deg, (le.station(2).beta_real - le.station(2).formula)/deg, 1e3*le.sPrime, le.sPrime(2)/le.sPrime(1), in.i1s/in.i1h);
            cont(fid, d);  fprintf(fid, '\n');
        end
    end
case 'continuity'
    fprintf(fid, ['rho1 Cm1 A/m - 1 at the flow state of the inlet design, in percent, split into\n' ...
                  '  discretisation: the angle law of the sizing integrated with 400 midpoints, against the slice march\n' ...
                  '  angle law:      generated surface angles in place of that law\n\n']);
    fprintf(fid, '%-34s %6s %6s | %10s %10s %10s | %10s %10s %10s | %9s\n', 'case, mode 1, 14 blades', 'slices', 'points', 'discret.', 'angle law', 'total', 'r1m', 'halves law', 'halves gen', 'margin');
    G = {40, 101; 160, 101; 640, 101; 40, 401; 640, 401};
    T = {'A  D7 off, i req 0', {'D6'}, {}; 'H  D7 on the requested angle', {'D6', 'D7'}, {}; 'C  gen. 0, gen. sizing', {'D6'}, exper('prescribed', 0, 'generated')};
    for q = 1:size(T, 1)
        for k = 1:size(G, 1)
            d = solve(1, T{q,2}, [{'opts.outer.Zforce', 14, 'opts.inlet.Nslice', G{k,1}, 'opts.geom.Npts', G{k,2}}, T{q,3}]);
            c = d.checks.leadingEdge.continuity;  m = d.checks.leadingEdge.metal;
            fprintf(fid, '%-34s %6d %6d | %+10.4f %+10.4f %+10.4f | %10.4f %10.4f %10.4f | %+8.3f%%\n', T{q,1}, G{k,1}, G{k,2}, 100*[c.discretisation, c.angleLaw, c.total], ...
                    1e3*[c.r1m, c.r1m_size, c.r1m_real], 100*d.throat.margin_geo);
            if k == 1, fprintf(fid, '%-34s net area needed %.1f, by the sizing law %.1f, generated %.1f mm2\n', '', 1e6*[m.A_need, m.A_need*(1 + c.discretisation), m.A_real]); end
        end
    end
case 'target'
    h = solve(1, {'D6', 'D7'}, {'opts.outer.Zforce', 14});  i0 = h.inlet.i1_bar_deg;
    fprintf(fid, 'Mode 1, D1-D4 + D6, 14 blades. H requests %.4f deg; that number is the FIXED target of F.\n', i0);
    T = {'F  fixed target, (3.54)', [exper('prescribed', i0, 'linear'), basis()]; 'U  updated target, (3.54)', exper('D7bound', NaN, 'linear'); 'V  updated target, gen. sizing', exper('D7bound', NaN, 'generated')};
    fprintf(fid, '%-32s %9s %9s %9s %9s %12s %9s\n', 'case', 'i req', 'i gen', 'target', 'bound', 'gen. resid.', 'margin');
    ck = h.checks.incidenceLimit.check(2);  le = h.checks.leadingEdge.station(2);
    fprintf(fid, '%-32s %+9.4f %+9.4f %9s %9.5f %+12.2e %+8.3f%%\n', 'H  D7 on the requested angle', le.i_req/deg, le.i_real/deg, '-', ck.rhs, ck.residualGenerated, 100*h.throat.margin_geo);
    D = {};
    for q = 1:3
        d = solve(1, {'D6'}, [{'opts.outer.Zforce', 14}, T{q,2}]);  D{q} = d;                                    %#ok<AGROW>
        ck = d.checks.incidenceLimit.check(2);  le = d.checks.leadingEdge.station(2);
        fprintf(fid, '%-32s %+9.4f %+9.4f %+9.4f %9.5f %+12.2e %+8.3f%%\n', T{q,1}, le.i_req/deg, le.i_real/deg, d.inlet.experiment.target_deg, ck.rhs, ck.residualGenerated, 100*d.throat.margin_geo);
    end
    fprintf(fid, '\nConvergence of V (tolerances: 1e-9 m, 1e-10 rad, 1e-9)\n%5s %12s %10s %12s %12s %12s\n', 'pass', 'i req [deg]', 'q', 'res L_B [m]', 'res i [rad]', 'res q');
    t = D{3}.inlet.experiment.trace;
    for k = 1:size(t, 1), fprintf(fid, '%5d %12.6f %10.6f %+12.2e %+12.2e %+12.2e\n', k, t(k,:)); end
    fprintf(fid, '\nFailures, on purpose\n');
    T = {'3 passes only', [exper('D7bound', NaN, 'generated'), {'opts.experiment.maxPass', 3}]; 'generated incidence 26 deg', exper('prescribed', 26, 'linear'); ...
         'inlet flow angle 40 deg', [exper('D7bound', NaN, 'linear'), {'opts.inlet.alpha1p_bar_deg', 40}]};
    for q = 1:3
        d = solve(1, {'D6'}, [{'opts.outer.Zforce', 14}, T{q,2}]);  s = designStatus(d);  e = d.inlet.experiment;
        fprintf(fid, '  %-28s status "%s": %s;  last residuals %+.1e m, %+.1e rad, %+.1e;  ranking value %g\n', T{q,1}, s.label, d.bladeCount.candidates.reason, e.resLB, e.resInc, e.resQ, s.eta_p_rank);
    end
case 'blind'
    fprintf(fid, 'Mode 1, D1-D4 + D6, 14 blades, D7 off: a plain manual incidence. The loss model has no incidence term.\n');
    fprintf(fid, '%8s %8s | %8s %8s %8s | %9s %9s | %8s %8s %8s  %s\n', 'i req', 'i gen', 'i hub', 'i shroud', 'W2/W1', 'margin', 'capacity', 'PR', 'eta_p', 'eta_s', 'status');
    for i = [0 2 4 6 8 10 12 14]
        d = solve(1, {'D6'}, {'opts.outer.Zforce', 14, 'opts.inlet.i1_bar_deg', i});  s = designStatus(d);  le = d.checks.leadingEdge.station;
        fprintf(fid, '%+8.2f %+8.2f | %+8.2f %+8.2f %8.3f | %+8.2f%% %9.3f | %8.4f %8.5f %8.5f  %s\n', i, le(2).i_real/deg, le(1).i_real/deg, le(3).i_real/deg, d.outer.W2/d.inlet.state.W1m, ...
                100*s.margin_geo, s.capacity, d.stage.PR_stage, d.stage.eta_p_stage, d.stage.eta_s_stage, s.label);
    end
case 'mode1'
    head(fid);
    for g = {{}, {'D6'}}, block(fid, 1, g{1}, 'ABCHFUV', [NaN 13 14], {}); end
case 'mode3a'
    head(fid);  block(fid, 3, {}, 'ABC', [NaN 13 14], {});  block(fid, 3, {'D6'}, 'A', [NaN 13 14], {});
case 'mode3b'
    head(fid);  block(fid, 3, {'D6'}, 'CHFUV', [NaN 13 14], {});
case 'fine1'
    fprintf(fid, 'grids (inlet slices / contour points / quasi-normal steps / span layers / diffuser steps): base 40/101/40/21/400, fine 160/201/80/41/800, finest 640/401/160/81/1600\n');
    G = {{}, res(160, 201, 80, 41, 800), res(640, 401, 160, 81, 1600)};  nm = {'base', 'fine', 'finest'};  head(fid);
    for k = 1:3, block(fid, 1, {}, 'ABC', NaN, G{k}, nm{k});  block(fid, 1, {'D6'}, 'ACHUV', NaN, G{k}, nm{k}); end
case 'fine3'
    fprintf(fid, 'fine grid 160/201/80/41/800, to be compared with mode3a and mode3b\n');  head(fid);
    g = res(160, 201, 80, 41, 800);
    block(fid, 3, {}, 'AC', NaN, g, 'fine');  block(fid, 3, {'D6'}, 'AHV', NaN, g, 'fine');
case 'dump'
    fprintf(fid, '{');
    h = solve(1, {'D6', 'D7'}, {'opts.outer.Zforce', 14});
    T = {'A', {'D6'}, {}; 'B', {'D6'}, exper('prescribed', 0, 'linear'); 'C', {'D6'}, exper('prescribed', 0, 'generated'); 'H', {'D6', 'D7'}, {}; ...
         'F', {'D6'}, [exper('prescribed', h.inlet.i1_bar_deg, 'linear'), basis()]; 'U', {'D6'}, exper('D7bound', NaN, 'linear'); 'V', {'D6'}, exper('D7bound', NaN, 'generated'); ...
         'A_D14', {}, {}; 'C_D14', {}, exper('prescribed', 0, 'generated'); ...
         'M3_C_D14', {}, exper('prescribed', 0, 'generated'); 'M3_V', {'D6'}, exper('D7bound', NaN, 'generated')};
    for q = 1:size(T, 1)
        if strncmp(T{q,1}, 'M3', 2)                                      % full mode 3 search, count selected by the solver
            d = solve(3, T{q,2}, T{q,3});
        else
            d = solve(1, T{q,2}, [{'opts.outer.Zforce', 14}, T{q,3}]);
        end
        o = d.outer;  in = d.inlet;  le = d.checks.leadingEdge;  ck = d.checks.incidenceLimit.check(2);  c = le.continuity;
        v = struct('m_dot', d.cfg.m_dot, 'N', d.cfg.N, 'r2', d.cfg.r2, 'r1h', d.cfg.r1h, 'T01', d.cfg.T0_1, 'P01', d.cfg.P0_1, 'alpha1p', d.cfg.opts.inlet.alpha1p_bar_deg, ...
            'tB1', in.tB1, 'tB2', d.geom.tB2, 'taper', in.taperRatio, 'tapered', double(strcmp(d.geom.thickness.law, 'tapered')), 'Z', o.ZI_round, ...
            'i_req', le.station(2).i_req/deg, 'i_gen', le.station(2).i_real/deg, 'slope', le.sPrime(2)/le.sPrime(1), 'r1s', in.r1s, 'r1m', in.r1m, 'beta1h', in.beta1h, 'beta1s', in.beta1s, ...
            'LB', o.LB, 'BL', o.BL, 'beta2', o.beta2, 'bound', ck.rhs, 'residual', ck.residualGenerated, 'cont', c.total, 'r1m_real', c.r1m_real, 'margin', d.throat.margin_geo, ...
            'PR', d.stage.PR_stage, 'eta_p', d.stage.eta_p_stage);
        fprintf(fid, '%s"%s": {', pick(q > 1, ', ', ''), T{q,1});  f = fieldnames(v);
        for k = 1:numel(f), fprintf(fid, '%s"%s": %.15g', pick(k > 1, ', ', ''), f{k}, v.(f{k})); end
        fprintf(fid, '}');
    end
    I = 0:12;  R = zeros(numel(I), 5);                                     % figure: both sides over the requested incidence, D7 off
    for k = 1:numel(I)
        d = solve(1, {'D6'}, {'opts.outer.Zforce', 14, 'opts.inlet.i1_bar_deg', I(k)});  ck = d.checks.incidenceLimit.check(2);
        R(k,:) = [I(k), d.checks.leadingEdge.station(2).i_real/deg, ck.lhsRequested, ck.lhsGenerated, ck.rhs];
    end
    fprintf(fid, ', "sweep": [');
    for k = 1:numel(I), fprintf(fid, '%s[%.10g, %.10g, %.10g, %.10g, %.10g]', pick(k > 1, ', ', ''), R(k,:)); end
    fprintf(fid, ']}\n');
case 'identity'
    fprintf(fid, ['i_req(f) = i_h [1 + f(k-1)]                              endwall term, k = i_s/i_h = 0.25\n' ...
                  '         + (1-f) alpha''_h + f alpha''_s - alpha''(f)       flow-angle term\n' ...
                  'i_gen(f) = i_req(f) + [beta of the generated surface - beta_req(f)]\n' ...
                  'f = (r - r_h)/(r_s - r_h). Angles from meridional, negative against rotation, in DEGREES; i = beta - alpha''. Mode 1, 14 blades.\n' ...
                  '"solver" is the marched blade angle of the inlet sizing minus the flow angle, interpolated between marched radii (only the mean and the ends are nodes).\n\n']);
    T = {'D1-D4, A: 0 requested', {}, {}; 'D1-D4 + D6, A: 0 requested', {'D6'}, {}; 'D1-D4 + D6, H: D7 on the requested angle (HYPOTHESIS)', {'D6', 'D7'}, {}};
    for q = 1:size(T, 1)
        d = solve(1, T{q,2}, [{'opts.outer.Zforce', 14}, T{q,3}]);  in = d.inlet;  g = d.geom;  fm = (in.r1m - in.r1h)/(in.r1s - in.r1h);
        fprintf(fid, '%s;  i_h %+.5f, i_s %+.5f, r_h %.4f, r_mean %.4f, r_s %.4f mm\n', T{q,1}, in.i1h/deg, in.i1s/deg, 1e3*[in.r1h, in.r1m, in.r1s]);
        fprintf(fid, '  %-8s %8s | %11s %11s %11s | %11s | %11s %11s | %11s\n', 'station', 'f', 'endwall', 'flow angle', 'requested', 'solver', 'surf.-law', 'generated', 'flow term dropped: error');
        nm = {'hub', '', 'mean', '', 'shroud'};  fv = [0 0.25 fm 0.85 1];
        for k = 1:5
            r = in.r1h + fv(k)*(in.r1s - in.r1h);  t = incidenceTerms(in, r);
            iS = interp1(in.r_span, in.beta1_span, r, 'linear', 'extrap') - t.alpha1p;  b = tangent(g, fv(k));
            fprintf(fid, '  %-8s %8.5f | %+11.5f %+11.5f %+11.5f | %+11.5f | %+11.5f %+11.5f | %+11.5f\n', nm{k}, fv(k), t.endwall/deg, t.flow/deg, t.i_req/deg, iS/deg, ...
                    (b - t.beta_req)/deg, (b - t.alpha1p)/deg, (t.endwall - t.i_req)/deg);
        end
    end
case 'ratios'
    fprintf(fid, ['Mode 1, 14 blades. One flow-normal throat area A_th (3D) and one sonic area A* (rothalpy at the mean inlet radius, blade speed at the rms throat radius) in all columns.\n' ...
                  'geometric = A_th/A* = 1 + margin (Casey & Robinson 11.30-11.34); contracted = C_r A_th/A* (Aungier 2000 eq 5-31, p. 83), x = A_LE/A_th, C_r = min(sqrt(x), 1-(x-1)^2).\n' ...
                  'sizing: A_LE from the blade-angle law of the inlet sizing. generated: A_LE from the surface tangents. valid: 0 < x < 2, throat not at the end of the search window.\n\n']);
    fprintf(fid, '%-24s | %9s | %8s %8s %-10s %9s | %8s %8s %-10s %9s | %5s | %s\n', 'case', 'geometric', 'x', 'C_r', 'limb', 'sizing', 'x', 'C_r', 'limb', 'generated', 'valid', 'status');
    for g = {{}, {'D6'}}
        for L = 'ABCHUV'
            d = letter(1, g{1}, L, {'opts.outer.Zforce', 14});  t = d.checks.throatRatios;  s = designStatus(d);
            fprintf(fid, '%-24s | %9.5f | %8.5f %8.5f %-10s %9.5f | %8.5f %8.5f %-10s %9.5f | %5s | %s\n', [pick(isempty(g{1}), 'D1-D4   ', 'D1-D4+D6') ' ' L], t.geometric, t.x_sizing, t.Cr_sizing, t.limb_sizing, ...
                    t.contractedSizing, t.x_generated, t.Cr_generated, t.limb_generated, t.contractedGenerated, yn(t.validSizing && t.validGenerated), s.label);
        end
    end
    fprintf(fid, '\nAcceptance uses: %s. 1 = sonic in the respective model. 1.1 = onset of Aungier''s choking loss (eq 5-32), an option.\n', t.governs);
case {'refine', 'refine3'}
    G = {'base', {}; 'fine', res(160, 201, 80, 41, 800); 'finest', res(640, 401, 160, 81, 1600)};
    fprintf(fid, 'grids (inlet slices / contour points / quasi-normal steps / span layers / diffuser steps): base 40/101/40/21/400, fine 160/201/80/41/800, finest 640/401/160/81/1600\n');
    fprintf(fid, 'C = generated mean incidence 0 (EXPERIMENT). V = generated incidence on the D7 bound (HYPOTHESIS). Both sized with generated angles. Continuity = rho1 Cm1 A(generated)/m - 1.\n\n');
    if strcmp(section, 'refine'), T = {1, {}, 'C'; 1, {'D6'}, 'C'; 1, {}, 'V'; 1, {'D6'}, 'V'};  z = {'opts.outer.Zforce', 14};
    else, T = {3, {}, 'C'};  z = {};  G = G(1:2,:); end
    for q = 1:size(T, 1)
        for k = 1:size(G, 1), full(fid, sprintf('m%d %s %s %s', T{q,1}, pick(isempty(T{q,2}), 'D1-D4', 'D1-D4+D6'), T{q,3}, G{k,1}), letter(T{q,1}, T{q,2}, T{q,3}, [z, G{k,2}])); end
    end
    if strcmp(section, 'refine')
        fprintf(fid, 'One grid parameter at a time, D1-D4, V:\n');
        P = {'640 inlet slices', {'opts.inlet.Nslice', 640}; '401 contour points', {'opts.geom.Npts', 401}; '160 quasi-normal steps', {'opts.geom.Nchi', 160}; '81 span layers in the throat', {'opts.throat.Nlayers', 81}};
        for k = 1:size(P, 1)
            d = letter(1, {}, 'V', [z, P{k,2}]);  t = d.checks.throatRatios;
            fprintf(fid, '  %-30s geometric %.6f  contracted, sizing %.6f  contracted, generated %.6f\n', P{k,1}, t.geometric, t.contractedSizing, t.contractedGenerated);
        end
    end
case 'refine3fixed'
    d = letter(3, {}, 'C', {});  G = {'base', {}; 'fine', res(160, 201, 80, 41, 800); 'finest', res(640, 401, 160, 81, 1600)};
    x = {'N', d.cfg.N, 'opts.inlet.alpha1p_bar_deg', d.cfg.opts.inlet.alpha1p_bar_deg, 'opts.outer.Zforce', d.outer.ZI_round};
    fprintf(fid, 'Case C (EXPERIMENT), D1-D4. The base mode 3 search gives N %.4f rpm, inlet angle %.6f deg, Z %d. They are then held fixed (mode 1 solve, same duty and r2), so the PR may drift.\n\n', ...
            d.cfg.N, d.cfg.opts.inlet.alpha1p_bar_deg, d.outer.ZI_round);
    full(fid, 'm3 D1-D4 C, search, base', d);
    for k = 1:3, full(fid, ['m3 D1-D4 C, fixed, ' G{k,1}], letter(1, {}, 'C', [x, G{k,2}])); end
case 'ranking'
    fprintf(fid, 'JetCat mode 1, D1-D4 + D6, 14 blades. accepted = passes the ordinary checks and rests on nothing unpublished or undeclared. That is not "better than".\n');
    d = solve(1, {'D6', 'D7'}, {'opts.outer.Zforce', 14});  i7 = d.inlet.i1_bar_deg;
    fprintf(fid, '\nSingle designs\n  %-44s %7s %7s | %9s %8s %11s %8s | %9s | %s\n', 'input', 'i req', 'i gen', 'accept.ok', 'accepted', 'exploratory', 'rankable', 'eta_p raw', 'incidence setting');
    I = {'0 deg, no label', {}, 0; '+6 deg, no label', {}, 6; '+12 deg, no label', {}, 12; 'D7 angle copied, no label', {}, round(100*i7)/100; ...
         'D7 angle copied, named', {'opts.inlet.i1_basis', 'D7 bound, copied by hand'}, round(100*i7)/100; 'the same number, declared independent', {'opts.inlet.i1_basis', 'independent'}, round(100*i7)/100};
    for k = 1:size(I, 1), single(fid, I{k,1}, solve(1, {'D6'}, [{'opts.outer.Zforce', 14, 'opts.inlet.i1_bar_deg', I{k,3}}, I{k,2}])); end
    single(fid, 'D7 switched on (HYPOTHESIS)', d);
    b = [sourceOptions('thesis', 'D6'), {'opts.outer.Zforce', 14}];
    Q = {'incidence 0, +6, +12 deg', 'opts.inlet.i1_bar_deg', [0 6 12], b; 'the same with the copied D7 angle', 'opts.inlet.i1_bar_deg', [0 round(100*i7)/100 6 12], b; ...
         'friction constant at zero requested incidence', 'k_fric', [0.009 0.010 0.011], b; 'friction constant at +6 deg, fixed', 'k_fric', [0.009 0.010 0.011], [b, {'opts.inlet.i1_bar_deg', 6}]; ...
         'friction constant, D7 on (HYPOTHESIS)', 'k_fric', [0.009 0.010 0.011], [b, sourceOptions('D7')]; 'speed, D7 on (HYPOTHESIS)', 'N', [78000 79000 80000], [b, sourceOptions('D7')]};
    fprintf(fid, '\nStudies (sensitivityStudy)\n');
    for k = 1:size(Q, 1)
        R = [];  evalc('R = sensitivityStudy(Q{k,2}, Q{k,3}, ''Plot'', false, ''CSV'', '''', ''Quiet'', true, ''Base'', Q{k,4});');
        fprintf(fid, '  %s\n     x %s\n     raw eta_p_stage %s\n     accepted [%s], exploratory [%s];  rank [%s], rank_exploratory [%s] (point numbers)\n     %s\n', Q{k,1}, sprintf('%.6g  ', R.x), sprintf('%.5f  ', R.eta_p_stage), ...
                sprintf('%d', R.accepted), sprintf('%d', R.exploratory), sprintf(' %d', R.rank), sprintf(' %d', R.rank_exploratory), R.comparison.reason);
    end
case 'warnings'
    for m = [1 3]
        for g = {{}, {'D6'}}
            d = solve(m, g{1}, {});  it = d.envelope.items;  w = strcmp({it.status}, 'warn');  it = it(w);
            fprintf(fid, 'mode %d, D1-D4%s, D7 off, Z %d: %d warnings\n', m, pick(isempty(g{1}), '', ' + D6'), d.outer.ZI_round, numel(it));
            for k = 1:numel(it), fprintf(fid, '  %-24s %10.4g   limit %-28s %s\n', it(k).name, it(k).value, it(k).limit, it(k).source); end
        end
    end
otherwise
    error('inletStudy: unknown section %s', section);
end
warning(ws);
if fid > 1, fclose(fid); end
end

% ======================================================================
function d = solve(mode, extra, x)
o = sourceOptions('D1', 'D2', 'D3', 'D4', extra{:});
b = {'opts.export.writeCSV', false, 'opts.export.writeBladeGen', false, 'opts.export.writeSurfaces', false};
if mode == 1, b = [b, {'model', 'jetcat'}]; else, b = [b, {'m_dot', 0.9, 'PR', 3.6, 'opts.designPoint.r2max', 0.0635}]; end
d = [];  evalc('d = meanlineSolve(meanlineConfig(mode, b{:}, o{:}, x{:}));');
end

function x = exper(target, value, law)
x = {'opts.experiment.generatedTarget', target, 'opts.experiment.inletAngleLaw', law};
if strcmp(target, 'prescribed'), x = [x, {'opts.experiment.generatedIncidence_deg', value}]; end
end

function d = letter(mode, geo, L, x)
% One case of the list in the header, except F.
switch L
    case 'A'
    case 'B', x = [x, exper('prescribed', 0, 'linear')];
    case 'C', x = [x, exper('prescribed', 0, 'generated')];
    case 'H', geo = [geo, {'D7'}];
    case 'U', x = [x, exper('D7bound', NaN, 'linear')];
    case 'V', x = [x, exper('D7bound', NaN, 'generated')];
end
d = solve(mode, geo, x);
end

function full(fid, tag, d)
% All digits of one design. Nothing here is rounded to a target.
s = designStatus(d);  t = d.checks.throatRatios;  c = d.checks.leadingEdge.continuity;  ck = d.checks.incidenceLimit.check(2);
fprintf(fid, '%s:  Z %d, %.4f rpm, status "%s"\n', tag, d.outer.ZI_round, d.cfg.N, s.label);
fprintf(fid, '   requested %+.8f, generated %+.8f deg;  D7 bound (HYPOTHESIS) %.8f, generated blade minus bound %+.3e\n', s.i1_requested_deg, s.i1_generated_deg, ck.rhs, ck.residualGenerated);
fprintf(fid, '   geometric %.8f | contracted, sizing %.8f (x %.8f, C_r %.8f, %s) | contracted, generated %.8f (x %.8f, C_r %.8f, %s) | valid %s\n', t.geometric, ...
        t.contractedSizing, t.x_sizing, t.Cr_sizing, t.limb_sizing, t.contractedGenerated, t.x_generated, t.Cr_generated, t.limb_generated, yn(t.validSizing && t.validGenerated));
fprintf(fid, '   continuity %+.6f %% = discretisation %+.6f %% + angle law %+.6f %%;  mean radius %.6f, halves the generated area at %.6f mm\n', 100*[c.total, c.discretisation, c.angleLaw], 1e3*[c.r1m, c.r1m_real]);
fprintf(fid, '   BL %.8f, PR %.8f, eta_p %.8f (raw, not for ranking)\n', d.outer.BL, d.stage.PR_stage, d.stage.eta_p_stage);
end

function single(fid, tag, d)
s = designStatus(d);
fprintf(fid, '  %-44s %+7.2f %+7.2f | %9s %8s %11s %8s | %9.5f | %s\n', tag, s.i1_requested_deg, s.i1_generated_deg, yn(d.accept.ok), yn(s.accepted), yn(s.exploratory), yn(s.rankable), d.stage.eta_p_stage, s.incidenceSetting.text);
end

function b = tangent(g, f)
% Blade angle of the generated surface at span fraction f of the leading edge, three-point one-sided difference.
D = @(X) (-3*X(1,:) + 4*X(2,:) - X(3,:));  X = (1-f)*g.camber3D_hub(1,:) + f*g.camber3D_shr(1,:);
d = (1-f)*D(g.camber3D_hub) + f*D(g.camber3D_shr);  r = hypot(X(1), X(2));  er = X(1:2)/r;  et = [-er(2) er(1)];
b = atan((d(1:2)*et.')/hypot(d(1:2)*er.', d(3)));
end

function b = basis(), b = {'opts.inlet.i1_basis', 'D7 bound of case H, held fixed'}; end

function a = res(ns, np, nc, nl, nd)
a = {'opts.inlet.Nslice', ns, 'opts.geom.Npts', np, 'opts.geom.Nchi', nc, 'opts.throat.Nlayers', nl, 'opts.diffuser.Nstep', nd};
end

function block(fid, mode, geo, letters, counts, grid, tag)
% Every case at the selected count, then the fixed-count diagnostics that
% differ from it. F takes its fixed target from H at the same count.
if nargin < 7, tag = ''; end
for L = letters
    zsel = NaN;
    for z = counts
        if ~isnan(z) && z == zsel, continue; end                          % already printed as the selected count
        x = grid;  if ~isnan(z), x = [x, {'opts.outer.Zforce', z}]; end                                          %#ok<AGROW>
        g = geo;
        switch L
            case 'A'
            case 'B', x = [x, exper('prescribed', 0, 'linear')];                                                 %#ok<AGROW>
            case 'C', x = [x, exper('prescribed', 0, 'generated')];                                              %#ok<AGROW>
            case 'H', g = [g, {'D7'}];                                                                           %#ok<AGROW>
            case 'F', h = solve(mode, [g, {'D7'}], x);  x = [x, exper('prescribed', h.inlet.i1_bar_deg, 'linear'), basis()];   %#ok<AGROW>
            case 'U', x = [x, exper('D7bound', NaN, 'linear')];                                                  %#ok<AGROW>
            case 'V', x = [x, exper('D7bound', NaN, 'generated')];                                               %#ok<AGROW>
        end
        d = solve(mode, g, x);
        if isnan(z), zsel = d.outer.ZI_round; end
        row(fid, sprintf('m%d %s %s %s%s', mode, pick(isempty(geo), 'D1-4   ', 'D1-4+D6'), L, pick(isnan(z), 'selected', 'forced'), pick(isempty(tag), '', [' ' tag])), d);
    end
end
end

function head(fid)
fprintf(fid, '%-28s %3s %7s %8s %9s %6s | %7s %7s | %8s %9s | %8s %8s | %8s %8s | %7s %7s %7s | %s\n', 'case', 'Z', 'BL', 'N rpm', 'PR/3.6-1', 'a1''', ...
        'i req', 'i gen', 'bound', 'gen resid', 'cont [%]', 'dr1m[um]', 'margin', 'CrAth/A*', 'PR', 'eta_p', 'eta_s', 'warnings, status, failed checks');
end

function row(fid, tag, d)
s = designStatus(d);  c = d.checks.leadingEdge.continuity;  ck = d.checks.incidenceLimit.check(2);
v = '';  if ~isempty(s.violations), v = [': ' strjoin(s.violations, '; ')]; end
fprintf(fid, '%-28s %3d %7.4f %8.0f %+9.1e %6.2f | %+7.3f %+7.3f | %8.5f %+9.5f | %+8.4f %+8.2f | %+7.2f%% %8.3f | %7.4f %7.4f %7.4f | %dw, %s%s\n', tag, d.outer.ZI_round, d.outer.BL, d.cfg.N, ...
        d.stage.PR_stage/3.6 - 1, d.cfg.opts.inlet.alpha1p_bar_deg, s.i1_requested_deg, s.i1_generated_deg, ck.rhs, ck.residualGenerated, 100*c.total, 1e6*(c.r1m_real - c.r1m), ...
        100*s.margin_geo, s.capacity, d.stage.PR_stage, d.stage.eta_p_stage, d.stage.eta_s_stage, d.envelope.nWarn, s.label, v);
end

function cont(fid, d)
c = d.checks.leadingEdge.continuity;
fprintf(fid, '  net inlet area with the generated angles: rho1 Cm1 A/m - 1 = %+.4f %% = discretisation %+.4f %% + angle law %+.4f %%;  mean radius %.4f, halves the generated area at %.4f mm\n', ...
        100*[c.total, c.discretisation, c.angleLaw], 1e3*[c.r1m, c.r1m_real]);
end

function room(fid, d)
% Why the throat can be open while the hypothetical criterion fails. All at
% the mean radius, one stream tube, isentropic: the area normal to the blade
% over the area that is just sonic, per unit of net annulus.
st = d.inlet.state;  g = d.gas.gamma;  L = d.checks.incidenceLimit;  T0r = st.T1 + st.W1m^2/(2*d.gas.cp);
rs = (2/(g+1)*T0r/st.T1)^(1/(g-1));                                       % rho*/rho1
a  = @(lhs) rs*lhs*L.aStar/st.Cm1;
th = d.throat;  ck = L.check(2);
fprintf(fid, ['   leading edge at the mean radius, area normal to the blade / sonic area: requested angle %.4f, generated angle %.4f; the criterion asks for 1.2 rho*/rho1 = %.4f\n' ...
              '   throat of the generated blade: A_th/A* = %.4f (margin %+.2f %%), with the contraction C_r A_th/A* = %.4f\n'], ...
        a(ck.lhsRequested), a(ck.lhsGenerated), 1.2*rs, 1 + th.margin_geo, 100*th.margin_geo, th.CrRatio);
end

function t = yn(x), if x, t = 'yes'; else, t = 'no'; end, end
function s = pick(c, a, b), if c, s = a; else, s = b; end, end
