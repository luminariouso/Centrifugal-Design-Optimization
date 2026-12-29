function [a, msg] = mode3Reference(task, x, file)
% MODE3REFERENCE  The stored Mode 3 values, separate from the Mode 1 files.
%
%   v = mode3Reference('values', design)          the stored quantities of one design
%   [ok, msg] = mode3Reference('compare', V, file) V.thesis and V.legacy against file
%
% WHY. Mode 3 searches the design point and trims the speed; a Mode 1
% baseline does not see that. testReference_mode3.mat holds the JetCat duty
% (0.9 kg/s, stage PR 3.6, r2 at most 63.5 mm) for the two named
% formulations: 'thesis' (the defaults) and 'legacy'.
%
% QUANTITIES AND TOLERANCES (relative, fixed before any MATLAB run)
%   1e-6   N, Z, b2geo, PR_stage, eta_p_stage, eta_s_stage: as in Mode 1
%   2e-5   BL, i_hub, i_mean, i_shroud, A_th, margin_geo, CrRatio, CrReal
%          These follow the inlet angle, which fminbnd finds only to its
%          TolX of 1e-4 deg. A change of 1e-4 deg moves them by up to
%          1.0e-5 (verification/results/76); two searches can end 2e-4 deg
%          apart. MATLAB and Octave have different fminbnd code.
% Angles in rad. margin_geo and CrRatio as in design.throat, CrReal for the
% generated blade (design.checks). Regression only: calculated values,
% not measurements.
tight = {'N', 'Z', 'b2geo', 'PR_stage', 'eta_p_stage', 'eta_s_stage'};
wide  = {'BL', 'i_hub', 'i_mean', 'i_shroud', 'A_th', 'margin_geo', 'CrRatio', 'CrReal'};
msg = {};
switch task
    case 'values'
        d = x;  i = [d.checks.leadingEdge.station.i_real];
        a = struct('N', d.cfg.N, 'Z', d.outer.ZI_round, 'b2geo', d.geom.b2geo, 'PR_stage', d.stage.PR_stage, ...
                   'eta_p_stage', d.stage.eta_p_stage, 'eta_s_stage', d.stage.eta_s_stage, 'BL', d.outer.BL, ...
                   'i_hub', i(1), 'i_mean', i(2), 'i_shroud', i(3), 'A_th', d.throat.A_th, ...
                   'margin_geo', d.throat.margin_geo, 'CrRatio', d.throat.CrRatio, 'CrReal', d.checks.CrRatio_real);
    case 'compare'
        [ref, why] = loadReference(file);
        if ~isempty(why), a = false;  msg = {why};  return; end
        [o1, m1] = compareReference(x, ref, struct('thesis', {tight}, 'legacy', {tight}), 1e-6, wide);
        [o2, m2] = compareReference(x, ref, struct('thesis', {wide},  'legacy', {wide}),  2e-5, tight);
        a = o1 && o2;  msg = [m1, m2];
    otherwise, error('mode3Reference: unknown task %s', task);
end
end
