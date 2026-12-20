function design = runMeanline()
% RUNMEANLINE  Interactive entry point. Replaces the old Meanline_V4.m
% script.
%
% Deliberately thin: it collects answers, builds a cfg, solves, reports.
% All three of those steps are available separately, which is how the
% sweep and test harnesses reach the pipeline without any prompts:
%
%   cfg    = meanlineConfig(1, 'model','jetcat');
%   design = meanlineSolve(cfg);
%   meanlineReport(design);
%
% Returns the design struct so the session can keep working with it.

fprintf('\nCentrifugal compressor preliminary design\n');
fprintf('  1 - Built-in validation case\n');
fprintf('  2 - User input (r2 and N given)\n');
fprintf('  3 - PR-target design point (r2 and N solved)\n');
mode = input('Select run mode [1]: ');
if isempty(mode), mode = 1; end

switch mode
    case 1
        fprintf('  1 - JetCat P500\n  2 - NASA 8:1\n');
        mdl = input('Select case [1]: ');
        if isempty(mdl), mdl = 1; end
        models = {'jetcat','nasa'};
        args = {'model', models{mdl}};

    case {2,3}
        args = {};
        args = [args, {'m_dot',      askNum('Mass flow rate (kg/s)',        0.9)}];
        args = [args, {'PR',         askNum('Target total pressure ratio',  3.6)}];
        args = [args, {'eta',        askNum('Isentropic efficiency (0-1)',  0.87)}];
        args = [args, {'r1h',        askNum('Inlet hub radius (m)',         0.012)}];
        args = [args, {'alpha1_deg', askNum('Pre-whirl angle (deg)',        0)}];
        if mode == 2
            args = [args, {'r2', askNum('Impeller tip radius (m)', 0.127/2)}];
            args = [args, {'N',  askNum('Rotational speed (RPM)',  80000)}];
        else
            % Mode 3 solves r2 and N; the limits are what bound the search.
            args = [args, {'opts.designPoint.r2max', ...
                           askNum('Max tip radius (m, Inf for none)', 0.127/2)}];
            args = [args, {'opts.designPoint.Nmax', ...
                           askNum('Max speed (RPM, Inf for none)',    Inf)}];
            args = [args, {'opts.designPoint.M1s_max', ...
                           askNum('Max inlet shroud rel. Mach (Inf for none)', Inf)}];
            args = [args, {'opts.designPoint.deHaller_min', ...
                           askNum('Min de Haller (0 for none)',       0.6)}];
        end

    otherwise
        error('runMeanline: mode must be 1, 2 or 3.');
end

useAlt = input('Use altitude inlet function? (y/n) [n]: ', 's');
if ~isempty(useAlt) && strcmpi(useAlt(1), 'y')
    args = [args, {'inletModel', 'altitude'}];
    args = [args, {'alt', askNum('Altitude (m)', 1000)}];
end

cfg    = meanlineConfig(mode, args{:});
design = meanlineSolve(cfg);
meanlineReport(design);
end

% ======================================================================
function v = askNum(prompt, default)
v = input(sprintf('%s [%g]: ', prompt, default));
if isempty(v), v = default; end
if ~isscalar(v) || ~isnumeric(v)
    error('runMeanline: "%s" needs a numeric scalar.', prompt);
end
end
