function variableAudit(outFile, form)
% VARIABLEAUDIT  Which design variables does the model's efficiency see?
% (docs/07). Each candidate variable is moved to a low and a high value at
% FIXED duty: mode 3 with r2max = 63.5 mm, mass flow 0.9 kg/s and stage
% PR 3.6, so the speed is re-trimmed and efficiencies are compared at equal
% PR and mass flow. Reported: change of stage efficiency, throat margin and
% blade count from the base design. A variable that moves the throat but
% not the efficiency is one an optimiser could abuse.
%
%   variableAudit()            print
%   variableAudit('out.txt')   write to a file
%   variableAudit('out.txt', 'thesis')    with D1 to D4
%
% FORMULATION  'legacy' unless another is named (sourceOptions.m): docs/07 and
%   results/08 were made with it. With 'thesis' L_B comes from the blade and
%   the row 'camber length' only changes a starting value.
%
% No design is accepted here (the throat is choked throughout), so these
% are sensitivities of the MODEL, not design recommendations.

here = fileparts(mfilename('fullpath'));  addpath(fileparts(here));  addpath(here);
if nargin < 2, form = 'legacy'; end
fid = 1;  if nargin > 0 && ~isempty(outFile), fid = fopen(outFile, 'w'); end
fprintf(fid, 'formulation: %s\n', form);
base = [sourceOptions(form), {'m_dot', 0.9, 'PR', 3.6, 'opts.designPoint.r2max', 0.0635, ...
        'opts.export.writeCSV', false, 'opts.export.writeBladeGen', false, 'opts.export.writeSurfaces', false}];
mm = 1e-3;
V = {'radius limit r2max [mm]',       'opts.designPoint.r2max',   60*mm, 67*mm,  {}
     'inlet hub radius r1h [mm]',     'r1h',                      10*mm, 14*mm,  {}
     'inlet flow angle [deg]',        'opts.inlet.alpha1p_bar_deg', 57, 63,      {'opts.designPoint.optimizeInlet', false}
     'mean incidence i1 [deg]',       'opts.inlet.i1_bar_deg',     -2, 6,        {}
     'blade loading limit BLmax',     'opts.outer.BLmax',         0.7, 1.1,      {}
     'camber length L_B/r2',          'opts.outer.LBratio',       0.8, 1.3,      {}
     'LE thickness tB1 [mm]',         'opts.inlet.tB1',        0.4*mm, 1.6*mm,   {'opts.geom.tB2', 2.54*mm}
     'passage thickness tB2 [mm]',    'opts.geom.tB2',         0.8*mm, 3.2*mm,   {}
     'tip clearance [mm]',            'opts.corr.clearance',   0.1*mm, 0.4*mm,   {}
     'roughness Ra [um]',             'opts.corr.Ra',           0.8e-6, 3.2e-6,  {}
     'diffuser radius ratio r5/r2',   'opts.diffuser.r5_r2',      1.5, 2.0,      {}
     'diffuser pinch b3/b2',          'opts.diffuser.b3_b2',      0.8, 1.0,      {}
     'friction constant k',           'opts.diffuser.k',        0.0056, 0.025,   {}};
ws = warning('off', 'all');
d0 = one({});  a0 = one({'opts.designPoint.optimizeInlet', false});  warning(ws);
fprintf(fid, 'base: N %.0f rpm, PR %.4f, eta_p stage %.4f, eta_s stage %.4f, Z %d, throat margin %+.2f %%, inlet flow angle %.2f deg\n', ...
        d0.cfg.N, d0.stage.PR_stage, d0.stage.eta_p_stage, d0.stage.eta_s_stage, d0.outer.ZI, 100*d0.throat.margin_geo, d0.cfg.opts.inlet.alpha1p_bar_deg);
fprintf(fid, '%-30s %16s %22s %22s %24s %10s\n', 'variable', 'low / high', 'd eta_p,imp [pt]', 'd eta_p,stage [pt]', 'd throat margin [pt]', 'Z');
for q = 1:size(V, 1)
    b = d0;  if ~isempty(V{q,5}) && strcmp(V{q,2}, 'opts.inlet.alpha1p_bar_deg'), b = a0; end
    ws = warning('off', 'all');
    L = one([V{q,5}, {V{q,2}, V{q,3}}]);  H = one([V{q,5}, {V{q,2}, V{q,4}}]);  warning(ws);
    f = @(d) 100*[d.stage.eta_p_imp - b.stage.eta_p_imp, d.stage.eta_p_stage - b.stage.eta_p_stage, ...
                  d.throat.margin_geo - b.throat.margin_geo];
    l = f(L);  h = f(H);
    fprintf(fid, '%-30s %7.4g / %-7.4g %+10.3f / %+.3f   %+10.3f / %+.3f   %+10.2f / %+.2f   %4d / %d  %s\n', V{q,1}, ...
            V{q,3}*unit(V{q,1}), V{q,4}*unit(V{q,1}), l(1), h(1), l(2), h(2), l(3), h(3), L.outer.ZI, H.outer.ZI, ...
            flag(L, H));
end
if fid > 1, fclose(fid); end

    function d = one(extra)
        d = [];                               % assigned inside evalc, which hides the solver's notes
        evalc('d = meanlineSolve(meanlineConfig(3, base{:}, extra{:}));');
    end
end

function u = unit(name)
u = 1;
if ~isempty(strfind(name, '[mm]')), u = 1e3; elseif ~isempty(strfind(name, '[um]')), u = 1e6; end %#ok<STREMP>
end

function s = flag(L, H)
s = '';
if ~L.converged.all || ~H.converged.all, s = 'NOT CONVERGED'; end
end
