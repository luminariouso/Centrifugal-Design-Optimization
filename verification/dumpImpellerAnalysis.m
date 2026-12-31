function dumpImpellerAnalysis(csvFile, designs, names)
% DUMPIMPELLERANALYSIS  Inputs and results of impellerAnalysis.m as a plain
% table for the independent check verification/impeller_analysis_check.py.
%
%   dumpImpellerAnalysis('ia.csv')                       the points of docs/21
%   dumpImpellerAnalysis('ia.csv', {d1, d2}, {'a', 'b'}) designs already solved
%
% Lines: case, name, value. Inputs are geometry, duty and gas only; results
% carry the prefix entropy. or actual., without the choking loss n_entropy.,
% n_actual. kappa_* is d(alpha_C)/dm of hub contour, shroud contour and mean
% streamline at the leading edge: the input of (5-26), which the analysis
% omits. SI units, radians. About 3 minutes for the six designs.
if nargin < 2
    addpath(fileparts(mfilename('fullpath')));
    P = [54.2304065909 0; 62 6; 62 8; 64 8; 62 10; 64 14];  s = sourceOptions('thesis');  ws = warning('off', 'all');
    for q = 1:size(P, 1)
        b = {'model', 'jetcat', 'N', 73576.15382, 'opts.inlet.alpha1p_bar_deg', P(q,1), 'opts.inlet.i1_bar_deg', P(q,2), ...
             'opts.export.writeCSV', false, 'opts.export.writeBladeGen', false, 'opts.export.writeSurfaces', false};
        evalc('designs{q} = meanlineSolve(meanlineConfig(1, b{:}, s{:}));');  names{q} = sprintf('%g/%g', round(10*P(q,1))/10, P(q,2)); %#ok<AGROW>
    end
    warning(ws);
end
f = fopen(csvFile, 'w');  fprintf(f, 'case,name,value\n');
for q = 1:numel(designs)
    d = designs{q};  c = d.cfg;  g = d.geom;  le = d.checks.leadingEdge;  ms = d.checks.camber;  a = impellerAnalysis(d);  n = impellerAnalysis(d, 'Choking', false);
    put = @(nm, v) fprintf(f, '%s,%s,%.17g\n', names{q}, nm, double(v));
    put('m', c.m_dot);  put('T01', c.T0_1);  put('P01', c.P0_1);  put('r2', c.r2);  put('om', d.duty.omega);  put('gam', d.gas.gamma);  put('R', d.gas.R);  put('cp', d.gas.cp);
    put('Z', d.outer.ZI_round);  put('beta2', d.outer.beta2);  put('b2', g.b2geo);  put('tB2', g.tB2);  put('I_par', d.coeff.I_par);  put('clearance', c.opts.corr.clearance);  put('Ra', c.opts.corr.Ra);
    k = {'h', 'm', 's'};  for i = 1:3, put(['r1' k{i}], le.station(i).r);  put(['beta1' k{i}], le.station(i).beta_real); end
    put('t1h', g.thick_hub(1));  put('t1s', g.thick_shr(1));  put('A1', le.metal.A_real);  put('ALE', le.metal.ALE_real);  put('Ath', d.throat.A_th);  put('rth', d.throat.r_rms);
    put('beta_th', a.throat.beta_suction);  put('LB', ms.LB);  put('L', a.blade.L);
    put('kappa_hub', slope(g.hub_z, g.hub_r));  put('kappa_shroud', slope(g.shr_z, g.shr_r));  put('kappa_mean', slope(ms.z, ms.r));
    put('package.PR', a.package.PR);  put('package.eta', a.package.eta_p);  put('package.I', a.package.I);  put('package.lambda', a.package.lambda);
    put('Cm1', a.inlet.Cm1);  put('ratio', a.throat.ratio);  put('Wth', a.throat.Wth);
    for w = {'entropy', 'actual'}
        for v = {'', 'n_'; a, n}
            r = v{2}.(w{1});  x = [v{1} w{1} '.'];
            put([x 'root'], r.root);  put([x 'peak'], r.peak.massRatio);  put([x 'peakCm2'], r.peak.Cm2);
            for e = {'Cm2', 'Cu2', 'W2', 'T2', 'P2', 'rho2', 'lambda', 'I', 'PR', 'T02', 'eta_p', 'dsR', 'sumOfCoefficients'}, put([x e{1}], r.(e{1})); end
        end
    end
end
fclose(f);
end

function k = slope(z, r)
% d(alpha_C)/dm at the first point: parabola through the angles of the first eight pieces of the contour.
z = z(:);  r = r(:);  s = hypot(diff(z), diff(r));  m = cumsum(s) - s/2;  a = atan2(diff(r), diff(z));  i = 1:8;
q = polyfit(m(i)/m(8), a(i), 2);  k = q(2)/m(8);
end
