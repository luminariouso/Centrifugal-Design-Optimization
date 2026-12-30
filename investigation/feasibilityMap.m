function feasibilityMap(outFile, geo, N, aList, iList, Z, more)
% FEASIBILITYMAP  Which inlet flow angle and requested incidence let the JetCat duty pass? A map, not an optimisation.
%
%   feasibilityMap('map.json', {}, 73576.15382, 46:2:64, 0:2:14)        the blade thickness of the package
%   feasibilityMap('map_D6.json', {'D6'}, 73576.15382, 46:2:64, 0:2:14) the thinner blade, for comparison only
%   feasibilityMap('map_Z14.json', {}, 73576.15382, 46:2:64, 0:2:14, 14) exactly 14 blades at every point (opts.outer.Zforce)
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
% FIXED COUNT. Without Z the package takes the smallest count with BL <= 0.9, so the count changes inside the map and every
% quantity jumps there. With Z the count is held; BL may then exceed 0.9 and is stored, not enforced. A point whose design does
% not converge or stops with an error is kept in the file with converged = 0 and the message.
%
% CORRECTED 29 December 2026: the first version read d.checks.throatReal.CrRatio, a field that does not exist, and wrote NaN
% for the generated ratio of all 160 points. A missing field or a missing ratio is now an error, not a NaN.
here = fileparts(mfilename('fullpath'));  addpath(fileparts(here));  addpath(fullfile(fileparts(here), 'verification'));
ws = warning('off', 'all');  deg = pi/180;  P = struct([]);
if nargin < 6, Z = NaN; end
if nargin < 7, more = {}; end                % further name/value pairs for meanlineConfig, e.g. {'opts.geom.flanks', 'ruled'}
for a = aList
    for i = iList
        o = [sourceOptions('D1', 'D2', 'D3', 'D4', geo{:}), {'opts.outer.Zforce', Z}, more];  d = [];
        try
        evalc(['d = meanlineSolve(meanlineConfig(1, ''model'', ''jetcat'', ''N'', N, o{:}, ''opts.inlet.alpha1p_bar_deg'', a, ' ...
               '''opts.inlet.i1_bar_deg'', i, ''opts.export.writeCSV'', false, ''opts.export.writeBladeGen'', false, ''opts.export.writeSurfaces'', false));']);
        catch e
            n = numel(P) + 1;  P(n).alpha1p = a;  P(n).i_req = i;  P(n).converged = 0;  P(n).Z = Z;  P(n).message = e.message;
            fprintf('%5.1f %5.1f STOPPED: %s\n', a, i, e.message);  fflush(stdout);  continue
        end
        s = d.checks.leadingEdge.station;  t = d.throat;  st = d.inlet.state;  c = sqrt(d.gas.gamma*d.gas.R*st.T1);  R = d.checks.throatRatios;
        q = struct('alpha1p', a, 'i_req', i, 'converged', double(d.converged.all), 'Z', d.outer.ZI_round, 'BL', d.outer.BL, 'PR', d.stage.PR_stage, ...
            'eta_p', d.stage.eta_p_stage, 'i_hub', s(1).i_real/deg, 'i_mean', s(2).i_real/deg, 'i_shroud', s(3).i_real/deg, 'beta_shroud', s(3).beta_real/deg, ...
            'Ms', st.W1s/c, 'Mm', st.W1m/c, 'W1s', st.W1s, 'W1m', st.W1m, 'r1s', d.inlet.r1s, 'dip', d.inlet.r1s - min(d.geom.shr_r), 'b2', d.geom.b2geo, 'beta2', d.outer.beta2/deg, ...
            'A_th', t.A_th, 'Astar', t.Astar, 'r_rms', t.r_rms, 'margin', t.margin_geo, 'capBinding', double(t.capBinding), ...
            'A_LE_siz', t.A_LE, 'A_LE_gen', d.checks.leadingEdge.metal.ALE_real, 'x_siz', t.x_contraction, 'x_gen', R.x_generated, 'Cr_siz', t.Cr, 'Cr_gen', R.Cr_generated, ...
            'ratioGeo', t.A_th/t.Astar, 'ratioSiz', t.CrRatio, 'ratioGen', d.checks.CrRatio_real, 'limbGen', R.limb_generated);
        ou = d.outer;  dW = 2*pi*2*d.cfg.r2*d.coeff.U2*d.coeff.I_B/(ou.ZI_round*ou.LB);                                % Aungier (2000) eq (4-42)
        q.W1 = ou.W1;  q.W2 = ou.W2;  q.LB = ou.LB;  q.IB = d.coeff.I_B;  q.U2 = d.coeff.U2;  q.dW = dW;  q.Deq = (ou.W1 + ou.W2 + dW)/2/ou.W2;    % (4-41)
        q.deHaller = ou.deHaller;  q.BLok = double(d.bladeCount.BLok);  q.rakeTE = d.geom.rakeTE/deg;  q.rakeOK = double(d.geom.rakeFound);  q.message = '';
        q.beta_hub = s(1).beta_real/deg;  q.beta_mean = s(2).beta_real/deg;  q.r1m = d.inlet.r1m;  q.r1h = d.inlet.r1h;  q.Cm1 = st.Cm1;  q.Cu1 = st.Cu1;  q.rho1 = st.rho1;  q.T1 = st.T1;
        q.A1_need = d.checks.leadingEdge.metal.A_need;  q.A1_gen = d.checks.leadingEdge.metal.A_real;                      % net annulus: sizing, generated
        q.t_hub = d.geom.thick_hub(1);  q.t_shr = d.geom.thick_shr(1);  q.sPrime = d.checks.leadingEdge.sPrime;  q.beta1h = d.inlet.beta1h;  q.beta1s = d.inlet.beta1s;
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
