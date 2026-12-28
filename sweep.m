function S = sweep(paramPath, values, varargin)
% SWEEP  One-parameter sweep of the geometry, performance and status.
%
%   S = sweep('N', linspace(60e3,95e3,15))
%   S = sweep('opts.outer.LBratio', 0.7:0.05:1.3)
%   S = sweep('opts.diffuser.k', [0.0056 0.01 0.015 0.02 0.025])
%   S = sweep('r2', (50:2:64)*1e-3, 'Base', {'model','nasa'})
%
% PURPOSE
%   Solve the same case at several values of one input and tabulate the
%   result with its status. For efficiency and PR elasticities use
%   sensitivityStudy.
%
% INPUTS
%   paramPath  name or dotted cfg path of the swept input (meanlineConfig)
%   values     vector of values, in SI
% OPTIONS
%   'Mode'     run mode (default 1)
%   'Base'     cell array of extra meanlineConfig overrides held fixed
%   'Plot'     draw the six-panel response (default true)
%   'Verbose'  print each point as it runs (default true)
%
% OUTPUT (struct S; one row per point)
%   Efficiencies. Four different quantities, never one called "eta_p":
%     eta_p_corr    Aungier's stage TARGET correlation at this phi
%                   (2000, eqs 6-1/6-2), for a large machine and before the
%                   size correction. A function of phi alone: it cannot
%                   see the geometry, so it is not a result of the design.
%     eta_p_imp     impeller polytropic, station 1 to the impeller tip
%     eta_p_stage   stage polytropic, station 1 to the diffuser exit
%     eta_s_stage   stage isentropic, total-to-total, same stations
%   Pressure ratio (total-to-total)
%     PR_target     the cycle requirement, cfg.PR (an input)
%     PR_stage      delivered at the diffuser exit
%     PR_residual   PR_stage/PR_target - 1. In modes 1 and 2 the speed and
%                   radius are given, so this is an output and need not be
%                   zero. Compare efficiencies only at equal PR.
%   Status (designStatus.m)
%     converged, evaluated, feasible, accepted   logical columns
%     status        text label;  violations   cell of failed checks
%     rankable      accepted, AND the efficiencies of this sweep may be
%                   compared (S.comparison)
%     eta_p_rank, eta_s_rank   stage efficiencies, NaN unless rankable.
%                   Use these, and only these, to rank or optimise.
%     exploratory   passes the ordinary checks but rests on a hypothesis, an
%                   experiment, or an incidence of undeclared origin
%     eta_p_exploratory, eta_s_exploratory   the same for exploratory points,
%                   NaN if the comparison is not allowed. A separate list:
%                   never merge it with eta_p_rank.
%     comparison    struct from efficiencyComparison.m: allowed, reason. If
%                   the incidence setting varies over the sweep, NO point has
%                   a ranking value in either list, because the model has no
%                   incidence loss. The raw efficiencies stay in eta_p_stage
%                   and eta_s_stage. A sweep at one fixed incidence, zero or
%                   not, is not affected.
%     restsOn       cell: hypotheses, experiments, open questions of origin
%     provenance    cell: incidence setting of each point, in words
%     thickness     cell: basis of the blade thickness (never a production
%                   choice)
%   Incidence, throat and warnings
%     i1_requested, i1_generated, i1h_*, i1s_* [deg]   mean, hub and shroud
%                   incidence, requested and of the generated blade
%     throat_ratio  A_th/A* (geometric);  capacity  C_r A_th/A* with the
%                   sizing law;  capacity_generated  the same with the angles
%                   of the generated surface;  capacity_valid  (1/0) range of
%                   Aungier's correlation respected (throatRatios)
%     BL            blade loading at the integer count;  Z  that count
%     nWarn, warnNames   validity warnings, number and names (cell)
%   Geometry and flow
%     phi, mismatch [%], ZI, beta2 [deg], sigma, lambda, deHaller,
%     b2geo [mm], bRc, rakeTE [deg], Cp, M1s_rel, throat_margin
%
%   Every solved point keeps its numbers for diagnosis, whatever its
%   status. A point that threw an error has NaN and the error text.
%
% CHANGED 2026-12-27 (audit): the field S.eta_p held the correlation value
% and was easily read as a computed efficiency. It is now S.eta_p_corr, and
% there is no S.eta_p, so old code fails visibly instead of misreading it.
%
% See also sensitivityStudy, designStatus, meanlineSolve.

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
num = {'eta_p_corr', 'eta_p_imp', 'eta_p_stage', 'eta_s_stage', ...
       'PR_target', 'PR_stage', 'PR_residual', 'eta_p_rank', 'eta_s_rank', ...
       'phi', 'mismatch', 'ZI', 'beta2', 'sigma', 'lambda', 'deHaller', ...
       'b2geo', 'bRc', 'rakeTE', 'Cp', 'M1s_rel', 'throat_margin', ...
       'capacity', 'eta_p_exploratory', 'eta_s_exploratory', 'i1_requested', 'i1_generated', ...
       'i1h_requested', 'i1h_generated', 'i1s_requested', 'i1s_generated', 'throat_ratio', ...
       'capacity_generated', 'capacity_valid', 'BL', 'Z', 'nWarn'};
for q = 1:numel(num), S.(num{q}) = nan(n,1); end
flags = {'converged', 'evaluated', 'feasible', 'accepted', 'exploratory', 'rankable'};
for q = 1:numel(flags), S.(flags{q}) = false(n,1); end
S.status = cell(n,1);  S.violations = cell(n,1);  S.restsOn = cell(n,1);
S.provenance = repmat({''}, n, 1);  S.thickness = repmat({''}, n, 1);  S.warnNames = cell(n,1);
settings = cell(n,1);

for k = 1:n
    args = [base, {paramPath, values(k), ...
                   'opts.export.writeCSV', false, ...
                   'opts.export.writeBladeGen', false}];
    try
        cfg = meanlineConfig(mode, args{:});
        d   = meanlineSolve(cfg);
        st  = d.stage;

        S.eta_p_corr(k)  = d.coeff.eta_p_corr;     % correlation, not a result
        S.eta_p_imp(k)   = st.eta_p_imp;
        S.eta_p_stage(k) = st.eta_p_stage;
        S.eta_s_stage(k) = st.eta_s_stage;
        S.PR_target(k)   = st.PR_target;
        S.PR_stage(k)    = st.PR_stage;
        S.PR_residual(k) = st.PR_stage/st.PR_target - 1;

        S.phi(k)       = d.coeff.phi;
        S.mismatch(k)  = d.coeff.mismatch_pct;
        S.ZI(k)        = d.outer.ZI;
        S.beta2(k)     = d.outer.beta2*180/pi;
        S.sigma(k)     = d.outer.sigma;
        S.lambda(k)    = d.outer.lambda;
        S.deHaller(k)  = d.outer.deHaller;
        S.b2geo(k)     = d.geom.b2geo*1000;
        S.bRc(k)       = d.geom.bRc;
        S.rakeTE(k)    = d.geom.rakeTE*180/pi;
        S.M1s_rel(k)   = d.inlet.state.M1s_rel;
        if ~isempty(d.throat), S.throat_margin(k) = d.throat.margin_geo; end
        if ~isempty(d.diffuser) && isfield(d.diffuser, 'Cp')
            S.Cp(k) = d.diffuser.Cp;
        end
        S.BL(k) = d.bladeCount.BL;  S.Z(k) = d.outer.ZI_round;  S.nWarn(k) = d.envelope.nWarn;
        S.warnNames{k} = {d.envelope.items(strcmp({d.envelope.items.status}, 'warn')).name};
        le = d.checks.leadingEdge.station;
        S.i1h_requested(k) = le(1).i_req*180/pi;  S.i1h_generated(k) = le(1).i_real*180/pi;
        S.i1s_requested(k) = le(3).i_req*180/pi;  S.i1s_generated(k) = le(3).i_real*180/pi;
        if ~isempty(d.throat)
            t = d.checks.throatRatios;  S.throat_ratio(k) = t.geometric;
            S.capacity_generated(k) = t.contractedGenerated;  S.capacity_valid(k) = t.validSizing && t.validGenerated;
        end
        stat = designStatus(d);
    catch ME
        stat = designStatus([], ME);
    end
    for q = 1:numel(flags), S.(flags{q})(k) = stat.(flags{q}); end
    S.status{k}     = stat.label;
    S.violations{k} = stat.violations;
    S.restsOn{k}      = [stat.hypotheses, stat.experiments, stat.undeclared];
    S.thickness{k}    = stat.thickness;  settings{k} = stat.incidenceSetting;
    if ~isempty(settings{k}), S.provenance{k} = settings{k}.text; end
    S.capacity(k)     = stat.capacity;
    S.i1_requested(k) = stat.i1_requested_deg;
    S.i1_generated(k) = stat.i1_generated_deg;

    if p.Results.Verbose
        fprintf('%-28s = %-12.6g  %s\n', paramPath, values(k), S.status{k});
    end
end

% Ranking values: only if the whole sweep has one incidence setting.
S.comparison = efficiencyComparison(settings, paramPath);
S.rankable   = S.accepted & S.comparison.allowed;
if S.comparison.allowed
    S.eta_p_rank(S.rankable) = S.eta_p_stage(S.rankable);  S.eta_p_exploratory(S.exploratory) = S.eta_p_stage(S.exploratory);
    S.eta_s_rank(S.rankable) = S.eta_s_stage(S.rankable);  S.eta_s_exploratory(S.exploratory) = S.eta_s_stage(S.exploratory);
end

if p.Results.Verbose
    fprintf('\n%d points: %d converged, %d physically feasible, %d accepted, %d exploratory (separate list).\n', ...
            n, sum(S.converged), sum(S.feasible), sum(S.accepted), sum(S.exploratory));
    fprintf('Efficiency: %s.\n', S.comparison.reason);
end
if p.Results.Plot
    plotSweep(S);
end
end

% ======================================================================
function plotSweep(S)
% Filled circles: accepted (passes the checks; not 'better'). Red diamonds:
% exploratory (hypothesis, experiment or undeclared origin). Open: converged but neither. Unconverged
% and failed points are not drawn; they stay in the struct S.
panels = { 'eta_p_stage', '\eta_p stage (computed)' ; ...
           'eta_p_corr',  '\eta_p target correlation, f(\phi)' ; ...
           'ZI',          'blade count Z'    ; ...
           'deHaller',    'W_2/W_1' ; ...
           'throat_margin', 'geometric throat margin' ; ...
           'PR_residual', 'PR residual, delivered/target - 1' };
figure('Name', sprintf('Sweep: %s', S.param), 'Color', 'w');
for k = 1:size(panels,1)
    subplot(2,3,k);
    y = S.(panels{k,1});
    y(~S.converged) = NaN;
    ya = y;  ya(~S.accepted) = NaN;
    plot(S.values, y, 'bo-', 'LineWidth', 1.3);  hold on;
    plot(S.values, ya, 'bo', 'MarkerFaceColor', 'b');  grid on;
    ye = y;  ye(~S.exploratory) = NaN;  plot(S.values, ye, 'rd', 'MarkerSize', 8);
    if any(strcmp(panels{k,1}, {'throat_margin', 'PR_residual'}))
        plot([min(S.values) max(S.values)], [0 0], 'k--');
    end
    xlabel(S.param, 'Interpreter', 'none');
    ylabel(panels{k,2});
    if k == 1 && ~S.comparison.allowed, title('not comparable: incidence varies, no incidence loss'); end
end
end
