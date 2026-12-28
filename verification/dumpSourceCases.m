function dumpSourceCases(outFile)
% DUMPSOURCECASES  Package results with the source formulations (docs/11),
% as JSON for independent_sources.py. SI units, angles in rad.
%   dumpSourceCases('source_reference.json')
here = fileparts(mfilename('fullpath'));  addpath(fileparts(here));  addpath(here);
ws = warning('off', 'all');  d = [];
b = {'model', 'jetcat', 'opts.export.writeCSV', false, 'opts.export.writeBladeGen', false, 'opts.export.writeSurfaces', false};
S = {'D1', 'D2', 'D3', 'D4'};
C = {'m1_D14_Z13', [sourceOptions(S{:}), {'opts.outer.Zforce', 13}]
     'm1_D14_Z14', [sourceOptions(S{:}), {'opts.outer.Zforce', 14}]
     'm1_D14_D6_Z13', [sourceOptions(S{:}, 'D6'), {'opts.outer.Zforce', 13}]
     'm1_D14_D6_Z14', [sourceOptions(S{:}, 'D6'), {'opts.outer.Zforce', 14}]
     'm1_D14_D6_D7_Z14', [sourceOptions(S{:}, 'D6', 'D7'), {'opts.outer.Zforce', 14}]
     'm1_D14_D5_Z14', [sourceOptions(S{:}, 'D5'), {'opts.outer.Zforce', 14}]};
fid = fopen(outFile, 'w');  fprintf(fid, '{');
for c = 1:size(C, 1)
    evalc('d = meanlineSolve(meanlineConfig(1, b{:}, C{c,2}{:}));');
    put(fid, C{c,1}, d, c > 1);
end
b3 = {'m_dot', 0.9, 'PR', 3.6, 'opts.designPoint.r2max', 0.0635, b{3:end}};              % fresh mode 3 solutions
M = {'m3_D14', sourceOptions(S{:}); 'm3_D14_D6_D7', sourceOptions(S{:}, 'D6', 'D7')};
for c = 1:size(M, 1)
    evalc('d = meanlineSolve(meanlineConfig(3, b3{:}, M{c,2}{:}));');
    put(fid, M{c,1}, d, true);
end
R = [];  evalc('R = schiffExample();');
put(fid, 'schiff', R.design, true);
fprintf(fid, '}');  fclose(fid);
warning(ws);
end

function put(fid, name, d, comma)
o = d.outer;  in = d.inlet;  g = d.geom;  k = d.checks;  le = k.leadingEdge;
v = struct('m_dot', d.cfg.m_dot, 'N', d.cfg.N, 'r2', d.cfg.r2, 'r1h', d.cfg.r1h, 'T01', d.cfg.T0_1, 'P01', d.cfg.P0_1, ...
    'alpha1p', d.cfg.opts.inlet.alpha1p_bar_deg, 'i1', in.i1_bar_deg, 'tB1', in.tB1, 'tB2', g.tB2, 'taper', in.taperRatio, ...
    'tapered', double(strcmp(g.thickness.law, 'tapered')), 'Z', o.ZI_round, 'r1s', in.r1s, 'r1m', in.r1m, ...
    'beta1h', in.beta1h, 'beta1s', in.beta1s, 'LB', o.LB, 'BL', o.BL, 'W1', o.W1, 'W2', o.W2, 'beta2', o.beta2, ...
    'lambda', o.lambda, 'sigma', o.sigma, 'P02', o.P02, 'b2geo', g.b2geo, 'K', g.K, 'dEta', d.corr.applied, ...
    'i_real', le.station(2).i_real, 'LB3D', k.camber.LB3D, 'A_real', le.metal.A_real, 'ALE_real', le.metal.ALE_real, ...
    'A_th', d.throat.A_th, 'margin', d.throat.margin_geo, 'PR', d.stage.PR_stage, 'eta_p', d.stage.eta_p_stage, ...
    'bound_printed', k.incidenceLimit.printed.bound, 'bound_mer', k.incidenceLimit.meridional.bound, 'held', double(strcmp(d.tipTransition.mode, 'massangmom')));
f = fieldnames(v);
if comma, fprintf(fid, ','); end
fprintf(fid, '"%s":{', name);
for i = 1:numel(f)
    if i > 1, fprintf(fid, ','); end
    fprintf(fid, '"%s":%.12g', f{i}, v.(f{i}));
end
fprintf(fid, '}');
end
