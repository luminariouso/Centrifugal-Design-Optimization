function feasibilityMap(outFile, geo, N, aList, iList)
% FEASIBILITYMAP  Which inlet flow angle and requested incidence let the JetCat duty pass? A map, not an optimisation.
%
%   feasibilityMap('map.json', {}, 73576.15382, 48:2:62, 0:2:12)       the blade thickness of the package
%   feasibilityMap('map_D6.json', {'D6'}, 73576.15382, 48:2:62, 0:2:12) the thinner blade, for comparison only
%
% Mode 1 at the speed of the mode 3 design (D1 to D4), so every point has nearly the target pressure ratio without a speed
% trim; the pressure ratio of each point is stored. r2 = 63.5 mm, r1h = 12 mm, blade count from the loading limit 0.9 of the
% package. D7 is off and no threshold is changed. The two axes are inputs the package already has.
here = fileparts(mfilename('fullpath'));  addpath(fileparts(here));  addpath(fullfile(fileparts(here), 'verification'));
ws = warning('off', 'all');  deg = pi/180;  P = struct([]);
for a = aList
    for i = iList
        q = struct('alpha1p', a, 'i_req', i, 'ok', 0);
        try
            o = sourceOptions('D1', 'D2', 'D3', 'D4', geo{:});  d = [];
            evalc(['d = meanlineSolve(meanlineConfig(1, ''model'', ''jetcat'', ''N'', N, o{:}, ''opts.inlet.alpha1p_bar_deg'', a, ' ...
                   '''opts.inlet.i1_bar_deg'', i, ''opts.export.writeCSV'', false, ''opts.export.writeBladeGen'', false, ''opts.export.writeSurfaces'', false));']);
            s = d.checks.leadingEdge.station;  t = d.throat;  st = d.inlet.state;  c = sqrt(d.gas.gamma*d.gas.R*st.T1);
            q.ok = 1;  q.converged = double(d.converged.all);  q.Z = d.outer.ZI_round;  q.BL = d.outer.BL;  q.PR = d.stage.PR_stage;  q.eta_p = d.stage.eta_p_stage;
            q.i_hub = s(1).i_real/deg;  q.i_mean = s(2).i_real/deg;  q.i_shroud = s(3).i_real/deg;  q.beta_shroud = s(3).beta_real/deg;
            q.Ms = st.W1s/c;  q.Mm = st.W1m/c;  q.r1s = d.inlet.r1s;  q.margin = t.margin_geo;  q.CrRatio = t.CrRatio;  q.x = t.x_contraction;
            q.cap = double(t.capBinding);  q.stall = t.W1s_Wth;  q.dip = d.inlet.r1s - min(d.geom.shr_r);  q.b2 = d.geom.b2geo;  q.beta2 = d.outer.beta2/deg;
            q.deHaller = d.outer.deHaller;  q.CrReal = NaN;
            if isfield(d.checks, 'throatReal'), q.CrReal = d.checks.throatReal.CrRatio; end
        catch err
            q.message = err.message;
        end
        f = fieldnames(q);  n = numel(P) + 1;
        for k = 1:numel(f), P(n).(f{k}) = q.(f{k}); end
        fprintf('%5.2f %5.2f ok %d %s\n', a, i, q.ok, ternary(q.ok, sprintf('Z %2d BL %.3f PR %.4f margin %+.4f Cr %.4f i %+.2f %+.2f %+.2f Ms %.3f', ...
                getnum(q, 'Z'), getnum(q, 'BL'), getnum(q, 'PR'), getnum(q, 'margin'), getnum(q, 'CrRatio'), getnum(q, 'i_hub'), getnum(q, 'i_mean'), getnum(q, 'i_shroud'), getnum(q, 'Ms')), 'no design'));
        fflush(stdout);
    end
end
warning(ws);  f = fopen(outFile, 'w');  fprintf(f, '%s', jsonencode(P));  fclose(f);
end
function v = getnum(q, n), v = NaN; if isfield(q, n), v = q.(n); end, end
function s = ternary(c, a, b), if c, s = a; else, s = b; end, end
