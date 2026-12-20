function S = sweep(paramPath, values, varargin)
% SWEEP  One-parameter sensitivity sweep for the thesis sensitivity study.
%
%   S = sweep('N', linspace(60e3,95e3,15))
%   S = sweep('opts.outer.LBratio', 0.7:0.05:1.3)
%   S = sweep('opts.diffuser.k', [0.0056 0.01 0.015 0.02 0.025])
%   S = sweep('r2', (50:2:64)*1e-3, 'Base', {'model','nasa'})
%
% paramPath is any name meanlineConfig accepts, including dotted paths into
% cfg.opts -- which is why those knobs were lifted out of the modules.
%
% Inputs
%   paramPath  name or dotted path of the swept input
%   values     vector of values to try
% Options
%   'Mode'     run mode (default 1)
%   'Base'     cell array of extra meanlineConfig overrides held fixed
%   'Plot'     true to draw the standard 6-panel response (default true)
%   'Verbose'  echo each point as it runs (default true)
%
% Returns a struct with the swept values and the response of every
% headline output; points that error or fail to converge are recorded as
% NaN with the reason in S.status, rather than aborting the sweep.
%
% Reporting suggestion for the write-up: normalise each response by its
% value at the nominal point and quote d(output)/d(input) as a percentage
% ratio -- that is the form that makes LBratio's leverage on blade count
% directly comparable to, say, BLmax's.

p = inputParser;
p.addParameter('Mode', 1);
p.addParameter('Base', {});
p.addParameter('Plot', true);
p.addParameter('Verbose', true);
p.parse(varargin{:});
mode = p.Results.Mode;  base = p.Results.Base;

n = numel(values);
S.param  = paramPath;
S.values = values(:);
blank = nan(n,1);
S.phi=blank; S.mismatch=blank; S.eta_p=blank; S.ZI=blank; S.beta2=blank;
S.sigma=blank; S.lambda=blank; S.deHaller=blank; S.b2geo=blank; S.bRc=blank;
S.rakeTE=blank; S.Cp=blank; S.PR_stage=blank; S.M1s_rel=blank;
S.converged = false(n,1);
S.status = cell(n,1);

for k = 1:n
    args = [base, {paramPath, values(k), ...
                   'opts.export.writeCSV', false, ...
                   'opts.export.writeBladeGen', false}];
    try
        cfg = meanlineConfig(mode, args{:});
        d   = meanlineSolve(cfg);

        S.phi(k)       = d.coeff.phi;
        S.mismatch(k)  = d.coeff.mismatch_pct;
        S.eta_p(k)     = d.coeff.eta_p_corr;
        S.ZI(k)        = d.outer.ZI;
        S.beta2(k)     = d.outer.beta2*180/pi;
        S.sigma(k)     = d.outer.sigma;
        S.lambda(k)    = d.outer.lambda;
        S.deHaller(k)  = d.outer.deHaller;
        S.b2geo(k)     = d.geom.b2geo*1000;
        S.bRc(k)       = d.geom.bRc;
        S.rakeTE(k)    = d.geom.rakeTE*180/pi;
        if isfield(d.inlet,'state') && isfield(d.inlet.state,'M1s_rel')
            S.M1s_rel(k) = d.inlet.state.M1s_rel;
        end
        % stage PR from the stage bookkeeping, valid for vaneless and vaned
        % (station 6) exit systems alike; see sensitivityStudy.m for the
        % efficiency/PR-focused study
        S.PR_stage(k) = d.stage.PR_stage;
        if ~isempty(d.diffuser) && isfield(d.diffuser, 'Cp')
            S.Cp(k)       = d.diffuser.Cp;
        end
        S.converged(k) = d.converged.all;
        S.status{k}    = ternary(d.converged.all, 'ok', 'not converged');
    catch ME
        S.status{k} = ME.message;
    end

    if p.Results.Verbose
        fprintf('%-28s = %-12.6g  %s\n', paramPath, values(k), S.status{k});
    end
end

nbad = sum(~S.converged);
if nbad > 0
    fprintf('\n%d of %d sweep points did not produce a converged design.\n', nbad, n);
end

if p.Results.Plot
    plotSweep(S);
end
end

% ======================================================================
function plotSweep(S)
panels = { 'eta_p',    '\eta_p (\mu_p/I)' ; ...
           'ZI',       'blade count Z'    ; ...
           'beta2',    '\beta_2 [deg]'    ; ...
           'deHaller', 'de Haller W_2/W_1'; ...
           'mismatch', 'enthalpy mismatch [%]' ; ...
           'Cp',       'diffuser C_p' };
figure('Name', sprintf('Sensitivity: %s', S.param), 'Color', 'w');
for k = 1:size(panels,1)
    subplot(2,3,k);
    y = S.(panels{k,1});
    plot(S.values, y, 'o-', 'LineWidth', 1.3); grid on;
    xlabel(S.param, 'Interpreter', 'none');
    ylabel(panels{k,2});
    if strcmp(panels{k,1},'deHaller')
        hold on; yline(0.6, 'r--', 'limit');
    elseif strcmp(panels{k,1},'mismatch')
        hold on; yline(0, 'k--');
    end
end
sgtitle(sprintf('Sensitivity to %s', S.param), 'Interpreter', 'none');
end

function s = ternary(c,a,b), if c, s=a; else, s=b; end, end
