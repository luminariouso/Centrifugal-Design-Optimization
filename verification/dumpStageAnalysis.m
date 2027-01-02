function dumpStageAnalysis(csvFile, designs, names)
% DUMPSTAGEANALYSIS  Inputs and results of stageAnalysis.m, exitGeometry.m and
% exitAnalysis.m as a plain table for verification/stage_analysis_check.py,
% investigation/exit_system.py and investigation/figures_exit.py.
%
%   dumpStageAnalysis('stage.csv')                       the wheels of docs/22 and 23
%   dumpStageAnalysis('stage.csv', {d1, d2}, {'a', 'b'}) designs already solved
%
% Lines: case, name, value.
%   in.*   what the Python check starts from: duty, gas, wheel, impeller exit
%          state, exit geometry
%   geo.*  wheel contours for a figure
%   out.*  results with the gas of the package, con.* the same with
%          cp = gamma R/(gamma - 1) downstream of the impeller
% Cases: flow angle / incidence at the inlet. "vaned" marks the wheel that the
% package sizes with diffuserType = 'vaned' (diagnostic, no geometry of this
% project). SI units, radians. A few minutes for the five designs in Octave.
if nargin < 2, [designs, names] = stageCases(); end
f = fopen(csvFile, 'w');  fprintf(f, 'case,name,value\n');
for q = 1:numel(designs)
    d = designs{q};  c = d.cfg;  a = impellerAnalysis(d);  gas = d.gas;  put = @(n, v) fprintf(f, '%s,%s,%.17g\n', names{q}, n, double(v));
    put('in.m', c.m_dot);  put('in.T01', c.T0_1);  put('in.P01', c.P0_1);  put('in.r2', c.r2);  put('in.b2', d.geom.b2geo);  put('in.alphaC2h', d.geom.alphaC2h);  put('in.om', d.duty.omega);
    put('in.gam', gas.gamma);  put('in.R', gas.R);  put('in.cp', gas.cp);  put('in.A2', a.blade.A2);  put('in.I_par', d.coeff.I_par);  put('in.ZI', d.outer.ZI_round);  put('in.zHub', d.geom.hub_z(end));
    put('in.phi', d.coeff.phi);  put('in.package.alpha2', d.outer.alpha2);  put('in.package.C2', d.outer.C2);  put('in.package.T2', d.outer.T2);  put('in.package.PR', d.stage.PR_stage);
    df = c.opts.diffuser;  for n = {'r3_r2', 'b3_b2', 'r5_r2', 'b5_b3', 'k'}, put(['in.vaneless.' n{1}], df.(n{1})); end
    if a.entropy.root, size_ = 'entropy'; else, size_ = 'actual'; end
    g = exitGeometry(d, 'Impeller', a, 'State', size_);  put('in.g.sizedForPrimary', strcmp(size_, 'entropy'));
    put('in.g.r3', g.gap.r3);  put('in.g.b3', g.gap.b3);  put('in.g.rBlend', g.gap.rBlend);  put('in.g.Rch', g.bend.Rch);  put('in.g.rIn', g.bend.rIn);  put('in.g.bOut', g.bend.bOut);
    for n = {'r4', 'b4', 'Z', 'beta3', 'beta4', 'K3', 'K4', 'tLE', 'tMax', 'roughness'}, put(['in.g.' n{1}], g.vane.(n{1})); end
    put('in.g.rows', numel(g.rows));
    for i = 1:numel(g.rows), for n = {'rMean', 'hIn', 'hOut', 'Z', 'chord', 'bladeIn', 'bladeOut', 'bladeMid'}, put(sprintf('in.row%d.%s', i, n{1}), g.rows(i).(n{1})); end, end
    for n = {'throat', 'LB', 'betaMid', 't4', 'solidity', 'effectiveness'}, put(['out.g.' n{1}], g.vane.(n{1})); end
    put('out.g.diameter', g.diameter);  put('out.size.incidence', g.sizing.incidence);  put('out.size.L', g.sizing.L);  put('out.size.ratio', g.sizing.throatRatio);  put('out.size.PR', g.sizing.PR_dropped);
    for n = {'hub_z', 'hub_r', 'shr_z', 'shr_r'}                                          % wheel contours for the figure, 41 points
        v = d.geom.(n{1});  v = interp1(linspace(0, 1, numel(v)), v, linspace(0, 1, 41));  for i = 1:41, put(sprintf('geo.%s.%d', n{1}, i), v(i)); end
    end
    s = stageAnalysis(d, 'Impeller', a, 'Exit', g);  sc = stageAnalysis(d, 'Impeller', a, 'Exit', g, 'ConsistentGas', true);
    for w = {'entropy', 'actual'}
        r = s.(w{1});  x = w{1};  put(['in.' x '.root'], strcmp(r.status, 'complete'));
        if ~strcmp(r.status, 'complete'), continue, end
        e = a.(x);  for n = {'Cm2', 'Cu2', 'T2', 'P2', 'T02', 'P02'}, put(['in.' x '.' n{1}], e.(n{1})); end
        results(put, ['out.' x '.'], r);  results(put, ['con.' x '.'], sc.(x));
    end
end
fclose(f);
end

function results(put, t, r)
% One reading: interface, station 5, exit chain. Prefix out.: the package's gas; con.: cp = gamma R/(gamma - 1) downstream.
for n = {'Cm', 'M', 'alpha', 'p', 'T'}, put([t 'annulus.' n{1}], r.interface.(n{1})); end
v = r.vaneless;  put([t 'PR5'], v.PR);  put([t 'cp5'], v.cp);  put([t 'omega5'], v.omega);  put([t 'alpha5'], v.station.alpha(3));  put([t 'M5'], v.station.M(3));
e = r.exit;  put([t 'complete'], strcmp(e.status, 'complete'));
if ~strcmp(e.status, 'complete'), return, end
for n = {'PR', 'PRts', 'M6', 'swirl6', 'cpTotal', 'omegaTotal'}, put([t n{1}], e.(n{1})); end
for i = 1:numel(e.station), for n = {'T', 'p', 'p0', 'C', 'Cm', 'Cu', 'M'}, put(sprintf('%sS%d.%s', t, i, n{1}), e.station(i).(n{1})); end, end
for i = 1:numel(e.component), put(sprintf('%sK%d.omega', t, i), e.component(i).omega);  put(sprintf('%sK%d.cp', t, i), e.component(i).cp); end
v = e.vanes;  put([t 'v.ratio'], v.throat.ratio);  put([t 'v.stall'], v.stall.sum);  put([t 'v.alphaS'], v.stall.alpha);  put([t 'v.incidence'], v.incidence);
put([t 'v.L'], v.L);  put([t 'v.B4'], v.B4);  put([t 'v.twoTheta'], v.twoTheta);  put([t 'v.omega'], v.omega);  put([t 'v.cp'], v.cp);  put([t 'v.deviation'], v.deviation.total);
for i = 1:numel(v.loss.name), put([t 'v.w.' v.loss.name{i}], v.loss.coefficient(i)); end
for i = 1:numel(e.rows), put(sprintf('%sr%d.X', t, i), e.rows(i).X);  put(sprintf('%sr%d.Re', t, i), e.rows(i).Re);  put(sprintf('%sr%d.omega', t, i), e.rows(i).omega); end
end
