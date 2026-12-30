function feasibilityMap(outFile, geo, N, aList, iList)
% FEASIBILITYMAP  Which inlet flow angle and requested incidence let the JetCat duty pass? A map, not an optimisation.
%
%   feasibilityMap('map.json', {}, 73576.15382, 46:2:64, 0:2:14)        the blade thickness of the package
%   feasibilityMap('map_D6.json', {'D6'}, 73576.15382, 46:2:64, 0:2:14) the thinner blade, for comparison only
%
% Mode 1 at the speed of the mode 3 design (D1 to D4), so every point has nearly the target pressure ratio without a speed
% trim; the pressure ratio of each point is stored. r2 = 63.5 mm, r1h = 12 mm, blade count from the loading limit 0.9 of the
% package. D7 is off and no threshold is changed. The two axes are inputs the package already has.
%
% THREE THROAT CAPACITIES per point, each over the sonic area A* the duty needs, all with the same 3D throat area A_th:
%   ratioGeo   A_th/A*                     geometric, no contraction
%   ratioSiz   Cr A_th/A*, Aungier (5-31)  leading-edge area with the angle law of the inlet sizing, design.throat.CrRatio
%   ratioGen   the same                    leading-edge area of the GENERATED surface, design.checks.CrRatio_real
% and for each the subsonic throat velocity Wth (mass and rothalpy, Aungier (2000) p. 82) and W1s/Wth. NaN: that area chokes.
%
% CORRECTED 29 December 2026: the first version read d.checks.throatReal.CrRatio, a field that does not exist, and wrote NaN
% for the generated ratio of all 160 points. A missing field or a missing ratio is now an error, not a NaN.
here = fileparts(mfilename('fullpath'));  addpath(fileparts(here));  addpath(fullfile(fileparts(here), 'verification'));
ws = warning('off', 'all');  deg = pi/180;  P = struct([]);
for a = aList
    for i = iList
        o = sourceOptions('D1', 'D2', 'D3', 'D4', geo{:});  d = [];
        evalc(['d = meanlineSolve(meanlineConfig(1, ''model'', ''jetcat'', ''N'', N, o{:}, ''opts.inlet.alpha1p_bar_deg'', a, ' ...
               '''opts.inlet.i1_bar_deg'', i, ''opts.export.writeCSV'', false, ''opts.export.writeBladeGen'', false, ''opts.export.writeSurfaces'', false));']);
        s = d.checks.leadingEdge.station;  t = d.throat;  st = d.inlet.state;  c = sqrt(d.gas.gamma*d.gas.R*st.T1);  R = d.checks.throatRatios;
        q = struct('alpha1p', a, 'i_req', i, 'converged', double(d.converged.all), 'Z', d.outer.ZI_round, 'BL', d.outer.BL, 'PR', d.stage.PR_stage, ...
            'eta_p', d.stage.eta_p_stage, 'i_hub', s(1).i_real/deg, 'i_mean', s(2).i_real/deg, 'i_shroud', s(3).i_real/deg, 'beta_shroud', s(3).beta_real/deg, ...
            'Ms', st.W1s/c, 'Mm', st.W1m/c, 'W1s', st.W1s, 'W1m', st.W1m, 'r1s', d.inlet.r1s, 'dip', d.inlet.r1s - min(d.geom.shr_r), 'b2', d.geom.b2geo, 'beta2', d.outer.beta2/deg, ...
            'A_th', t.A_th, 'Astar', t.Astar, 'r_rms', t.r_rms, 'margin', t.margin_geo, 'capBinding', double(t.capBinding), ...
            'A_LE_siz', t.A_LE, 'A_LE_gen', d.checks.leadingEdge.metal.ALE_real, 'x_siz', t.x_contraction, 'x_gen', R.x_generated, 'Cr_siz', t.Cr, 'Cr_gen', R.Cr_generated, ...
            'ratioGeo', t.A_th/t.Astar, 'ratioSiz', t.CrRatio, 'ratioGen', d.checks.CrRatio_real, 'limbGen', R.limb_generated);
        g = d.gas;  T01 = d.cfg.T0_1;  rho0 = d.cfg.P0_1/(g.R*T01);  Irot = t.Irot;                                     % throat velocity for each area
        m = @(W, A) rho0*(((Irot + 0.5*t.u_rms^2 - 0.5*W^2)/g.cp)/T01)^(1/(g.gamma - 1))*W*A;
        A = [t.A_th, t.Cr*t.A_th, R.Cr_generated*t.A_th];  W = NaN(1, 3);
        for k = 1:3
            if m(t.a_star, A(k)) > d.cfg.m_dot, W(k) = fzero(@(w) m(w, A(k)) - d.cfg.m_dot, [1e-3*t.a_star, t.a_star]); end
        end
        assert(isnan(t.Wth) == isnan(W(2)) && (isnan(W(2)) || abs(W(2)/t.Wth - 1) < 1e-9), 'throat velocity differs from impellerThroat');
        assert(isfinite(q.ratioGen) && q.ratioGen > 0, 'no generated contraction ratio at %g deg, %g deg', a, i);
        q.Wth_geo = W(1);  q.Wth_siz = W(2);  q.Wth_gen = W(3);  q.a_star = t.a_star;
        q.stall_geo = st.W1s/W(1);  q.stall_siz = st.W1s/W(2);  q.stall_gen = st.W1s/W(3);
        f = fieldnames(q);  n = numel(P) + 1;
        for k = 1:numel(f), P(n).(f{k}) = q.(f{k}); end
        fprintf('%5.1f %5.1f conv %d Z %2d BL %.3f PR %.4f | ratio geometric %.5f sizing %.5f generated %.5f (x %.4f %.4f) | W1s/Wth %.3f %.3f %.3f | i %+.2f %+.2f %+.2f Ms %.3f\n', a, i, q.converged, q.Z, q.BL, q.PR, ...
                q.ratioGeo, q.ratioSiz, q.ratioGen, q.x_siz, q.x_gen, q.stall_geo, q.stall_siz, q.stall_gen, q.i_hub, q.i_mean, q.i_shroud, q.Ms);
        fflush(stdout);
    end
end
warning(ws);  f = fopen(outFile, 'w');  fprintf(f, '%s', jsonencode(P));  fclose(f);
end
