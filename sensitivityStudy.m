function R = sensitivityStudy(varName, a, b, c, varargin)
% SENSITIVITYSTUDY  One-variable sensitivity study of stage efficiency and
% pressure ratio. Independent of runMeanline: it builds each case with
% meanlineConfig and solves it with meanlineSolve.
%
% INTERACTIVE
%   R = sensitivityStudy
%       asks for base model, mode, diffuser type, the variable (from a
%       numbered list or any cfg path), start, stop and interval.
%
% SCRIPTED
%   R = sensitivityStudy(var, start, stop, step, Name, Value, ...)
%   R = sensitivityStudy(var, values, Name, Value, ...)     % explicit list
%   sensitivityStudy('list')                                 % show variables
%
%   Examples
%     R = sensitivityStudy('N', 70000, 90000, 2500);           % RPM
%     R = sensitivityStudy('r2', 55, 65, 1);                    % mm
%     R = sensitivityStudy('clearance', 0.1, 0.4, 0.05);        % mm
%     R = sensitivityStudy('i3', -0.5, 4, 0.5, 'Diffuser', 'vaned');
%     R = sensitivityStudy('opts.outer.BLmax', 0.7, 1.0, 0.05); % any cfg path, SI
%
%   Values for a CATALOGUE variable are in the units shown by
%   sensitivityStudy('list') (e.g. r2 in mm, P0_1 in kPa). A cfg path that
%   is not in the catalogue is taken in SI, exactly as meanlineConfig
%   expects it. 'SI', true forces SI for catalogue variables too.
%
% OPTIONS
%   'Model'     'jetcat' (default) | 'nasa' | 'none' (pure defaults)
%   'Mode'      1 (default) | 2 | 3   (see meanlineConfig)
%   'Diffuser'  'vaneless' (default) | 'vaned'
%   'Base'      cell array of further meanlineConfig overrides held fixed
%   'Throat'    true (default) | false   impeller throat check. With false
%               the runs are faster, but choke is unknown, so no point can
%               be classed as feasible or accepted. (The default was false
%               before the 2026-12-27 audit.)
%   'Plot'      true (default) | false
%   'CSV'       file name, '' for none; default sensitivity_<var>.csv
%               written to the 'sensitivity_results' folder
%   'Quiet'     false (default)
%   'SI'        false (default)
%
% OUTPUT (struct R; one entry per point, NaN where the solve threw an error)
%   status            text label from designStatus.m
%   converged, evaluated, feasible, accepted   logical, see designStatus.m
%   violations        cell: names of the failed checks at each point
%   x, x_SI           swept values (display units / SI)
%   PR_imp            impeller total-to-total PR, P02/P01
%   PR_stage          stage PR at the diffuser exit (vaneless) or at the
%                     combustor inlet, station 6 (vaned)
%   eta_p_imp         impeller polytropic efficiency (eta_I*I_B/I + corr.)
%   eta_p_stage       stage polytropic efficiency (analysis chain)
%   eta_s_stage       stage isentropic efficiency, total-to-total
%   eta_p_target      stage target correlation, size-corrected
%   PR_target         cycle PR (input); PR_err = delivered/target - 1
%   N, U2, Mu2, phi, power_kW, ZI, throat_margin
%   nWarn             number of validity-envelope warnings
%   ref               index of the reference point: the CONVERGED point
%                     nearest the base value of the variable, or nearest
%                     the middle of the range. [] if nothing converged.
%   dPR_pct, dEta_pts change of PR_stage [%] and of eta_p_stage
%                     [points] from the reference; NaN if not converged
%   slope             dy/dx at the reference point (x in display units)
%   elasticity        (x/y)(dy/dx) there; NaN at x = 0, where a relative
%                     change of x has no meaning
%   stencil           how the derivative was taken (see NUMERICS)
%   comparison        struct from efficiencyComparison.m: allowed, reason.
%                     Not allowed if the incidence setting varies over the
%                     study: the model has no incidence loss, so efficiency
%                     cannot show an optimum incidence. One fixed incidence,
%                     zero or not, is comparable.
%   rankable          accepted, and comparison.allowed
%   exploratory       see designStatus.m
%   rank              indices of the rankable points, highest eta_p_stage
%                     first. Empty when there is none.
%   rank_exploratory  exploratory points, ALSO sorted by eta_p_stage: a
%                     separate list. Empty if comparison.allowed is false;
%                     the points are then found through R.exploratory.
%   restsOn           cell: hypotheses, experiments, open questions of origin
%   provenance        cell: incidence setting of each point, in words
%   thickness         cell: basis of the blade thickness (never a production
%                     choice; D6 is a sensitivity assumption)
%   i1_requested, i1_generated, i1h_*, i1s_*   mean, hub and shroud incidence
%                     [deg], requested and of the generated blade
%   BL                blade loading at the integer count
%   throat_ratio      A_th/A* (geometric)
%   capacity_sizing, capacity_generated   C_r A_th/A* with the blade angles
%                     of the inlet sizing and of the generated surface;
%                     capacity_valid 1/0 (throatRatios in meanlineSolve)
%   warnNames         cell: names of the validity warnings
%
% WHICH POINTS COUNT. All solved points keep their numbers in R and in the
% CSV for diagnosis. Only converged points enter the reference, the
% changes, the derivatives and the plotted curves. Only rankable points
% enter the ranking. The derivative of efficiency with respect to an
% incidence input is printed, but it contains no incidence loss. Before 2026-12-27 any finite PR was used, so a solve
% stopped at its iteration limit could set the reference.
%
% NUMERICS. The derivative uses the immediate neighbours of the reference
% point: central difference (second order for even spacing) if both are
% converged, one-sided (first order) if only one is, none otherwise. It
% never reaches across an unconverged point. The blade count is an
% integer, so the response has steps: if ZI differs between the points
% used, stencil.bladeJump is true and the slope is a jump divided by the
% step, not a derivative. Shrink the step, or fix the blade count.
%
% WHAT A SWEEP CAN AND CANNOT SHOW (read before interpreting)
%  * The efficiency correlations depend on the flow coefficient phi (and
%    Mu2 for the Casey & Robinson target). Geometry knobs that do not move
%    phi (blade loading limit, axial length, thickness law, ...) change
%    the geometry and the throat but leave the impeller efficiency
%    unchanged; only the diffuser losses respond. The tool says so when a
%    sweep leaves efficiency flat.
%  * Mode 1/2 fix r2 and N: the PR input is then only the cycle TARGET,
%    so sweeping 'PR' moves PR_err, not the delivered PR. In mode 3, N
%    (and r2, through the design point) are SOLVED, so sweeping them is
%    overwritten -- sweep 'r2max' or the duty instead. The tool warns.

% MATLAB string scalars are converted to char once, so the list-form test
% ischar(b) and the option parsing below behave the same for "Diffuser" as
% for 'Diffuser' (same fix as meanlineConfig, external review ER-18).
if nargin >= 1 && isa(varName, 'string'), varName = char(varName); end
if nargin >= 3 && isa(b, 'string'), b = char(b); end
if nargin >= 4 && isa(c, 'string'), c = char(c); end
for kk = 1:numel(varargin)
    if isa(varargin{kk}, 'string'), varargin{kk} = char(varargin{kk}); end
end

if nargin >= 1 && ischar(varName) && strcmpi(varName, 'list')
    listCatalogue();  return;
end
cat = catalogue();

% ---------------- interactive front end ----------------
if nargin == 0
    [varName, values, opts] = askUser(cat);
    varargin = opts;
else
    if nargin >= 2 && (nargin < 3 || ischar(b))
        values = a(:)';                         % explicit list form
        if nargin >= 3, varargin = [{b, c}, varargin]; end
    else
        if nargin < 4, error('sensitivityStudy: give start, stop and step (or a value list).'); end
        if c == 0 || sign(c) ~= sign(b - a + (b == a))
            error('sensitivityStudy: step must be non-zero and point from start to stop.');
        end
        values = a:c:b;
        if abs(values(end) - b) > 1e-9*max(1, abs(b)), values(end+1) = b; end
    end
end

p = inputParser;
p.addParameter('Model', 'jetcat');
p.addParameter('Mode', 1);
p.addParameter('Diffuser', 'vaneless');
p.addParameter('Base', {});
p.addParameter('Throat', true);
p.addParameter('Plot', true);
p.addParameter('CSV', NaN);
p.addParameter('Quiet', false);
p.addParameter('SI', false);
p.parse(varargin{:});
o = p.Results;

% ---------------- resolve the variable ----------------
[ent, known] = lookupVar(cat, varName);
if o.SI || ~known
    scale = 1;  unit = 'SI';
else
    scale = ent.scale;  unit = ent.unit;
end
path = ent.path;
xSI  = values*scale;

base = {};
if ~strcmpi(o.Model, 'none'), base = {'model', o.Model}; end
base = [base, {'diffuserType', o.Diffuser, 'opts.throat.enabled', o.Throat, ...
               'opts.export.writeCSV', false, 'opts.export.writeBladeGen', false, ...
               'opts.export.writeSurfaces', false}, o.Base];
if known && ~isempty(ent.extra), base = [base, ent.extra]; end

% base value of the swept variable (for the reference point)
xBase = NaN;
try
    evalc('cfg0 = meanlineConfig(o.Mode, base{:});');
    parts = strsplit(path, '.');
    v0 = getfield(cfg0, parts{:});                 %#ok<GFLD>
    if isnumeric(v0) && isscalar(v0), xBase = v0/scale; end
catch
end

% ---------------- guards ----------------
warnTxt = {};
if o.Mode == 3 && any(strcmp(path, {'N','r2'}))
    warnTxt{end+1} = sprintf(['mode 3 SOLVES %s (design point + stage-PR trim), so the ' ...
        'swept value is overwritten. Sweep ''r2max'' or the duty, or use mode 1/2.'], path);
end
if o.Mode ~= 3 && strcmp(path, 'PR')
    warnTxt{end+1} = ['modes 1/2 fix r2 and N: PR is only the cycle target, so the ' ...
        'delivered PR will not move (PR_err will). Use mode 3 to see PR drive the design.'];
end
if known && ~isempty(ent.needs) && ~strcmpi(o.Diffuser, ent.needs)
    warnTxt{end+1} = sprintf('%s only acts with ''Diffuser'',''%s''.', varName, ent.needs);
end
if ~o.Quiet
    for k = 1:numel(warnTxt), fprintf('WARNING: %s\n', warnTxt{k}); end
end

% ---------------- run ----------------
n = numel(values);
nanv = nan(1, n);
R = struct('variable', varName, 'path', path, 'unit', unit, 'x', values, 'x_SI', xSI, ...
           'mode', o.Mode, 'model', o.Model, 'diffuser', o.Diffuser, ...
           'PR_imp', nanv, 'PR_stage', nanv, 'PR_target', nanv, 'PR_err', nanv, ...
           'eta_p_imp', nanv, 'eta_p_stage', nanv, 'eta_s_stage', nanv, 'eta_p_target', nanv, ...
           'N', nanv, 'U2', nanv, 'Mu2', nanv, 'phi', nanv, 'power_kW', nanv, ...
           'nWarn', nanv, 'ZI', nanv, 'throat_margin', nanv, ...
           'i1_requested', nanv, 'i1_generated', nanv, 'i1h_requested', nanv, 'i1h_generated', nanv, ...
           'i1s_requested', nanv, 'i1s_generated', nanv, 'BL', nanv, 'throat_ratio', nanv, ...
           'capacity_sizing', nanv, 'capacity_generated', nanv, 'capacity_valid', nanv);
flags = {'converged', 'evaluated', 'feasible', 'accepted', 'exploratory', 'rankable'};
for q = 1:numel(flags), R.(flags{q}) = false(1, n); end
R.status = cell(1, n);  R.violations = cell(1, n);  R.restsOn = cell(1, n);
R.provenance = repmat({''}, 1, n);  R.thickness = repmat({''}, 1, n);  R.warnNames = repmat({{}}, 1, n);
settings = cell(1, n);
R.warnings = warnTxt;   R.solverNotes = cell(1, n);  startOnly = false;
if ~o.Quiet
    fprintf('\nSensitivity of efficiency and PR to %s [%s]: %d points, mode %d, %s, %s diffuser\n', ...
            varName, unit, n, o.Mode, o.Model, o.Diffuser);
    fprintf('%10s | %8s %8s | %8s %8s %8s %8s | %s\n', 'x', 'PR_imp', 'PR_stg', ...
            'etap_imp', 'etap_stg', 'etas_stg', 'target', 'status');
end
for k = 1:n
    try
        ws = warning('off', 'all');
        % evalc keeps the solver's NOTE printouts out of the table; they
        % are kept per point in R.solverNotes.
        txt = evalc('cfg = meanlineConfig(o.Mode, base{:}, path, xSI(k)); d = meanlineSolve(cfg);');
        warning(ws);
        R.solverNotes{k} = uniqueNotes(txt);
        startOnly = strcmp(path, 'opts.outer.LBratio') && strcmpi(d.cfg.opts.source.camberLength, 'geometry');
        s = d.stage;
        R.PR_imp(k) = s.PR_imp;        R.PR_stage(k) = s.PR_stage;
        R.PR_target(k) = s.PR_target;  R.PR_err(k) = s.PR_err;
        R.eta_p_imp(k) = s.eta_p_imp;  R.eta_p_stage(k) = s.eta_p_stage;
        R.eta_s_stage(k) = s.eta_s_stage;  R.eta_p_target(k) = s.eta_p_target;
        R.N(k) = d.cfg.N;  R.U2(k) = d.duty.U2;  R.Mu2(k) = s.Mu2;  R.phi(k) = d.coeff.phi;
        R.power_kW(k) = cfg.m_dot*d.coeff.I*d.duty.U2^2/1e3;
        R.nWarn(k) = d.envelope.nWarn;
        R.ZI(k) = d.outer.ZI;
        R.BL(k) = d.bladeCount.BL;
        R.warnNames{k} = {d.envelope.items(strcmp({d.envelope.items.status}, 'warn')).name};
        le = d.checks.leadingEdge.station;
        R.i1h_requested(k) = le(1).i_req*180/pi;  R.i1h_generated(k) = le(1).i_real*180/pi;
        R.i1s_requested(k) = le(3).i_req*180/pi;  R.i1s_generated(k) = le(3).i_real*180/pi;
        if ~isempty(d.throat)
            t = d.checks.throatRatios;  R.throat_margin(k) = d.throat.margin_geo;  R.throat_ratio(k) = t.geometric;
            R.capacity_sizing(k) = t.contractedSizing;  R.capacity_generated(k) = t.contractedGenerated;
            R.capacity_valid(k) = t.validSizing && t.validGenerated;
        end
        stat = designStatus(d);
    catch err
        warning(ws);
        stat = designStatus([], err);
    end
    for q = 1:numel(flags), R.(flags{q})(k) = stat.(flags{q}); end
    R.status{k} = stat.label;  R.violations{k} = stat.violations;
    R.restsOn{k} = [stat.hypotheses, stat.experiments, stat.undeclared];
    R.thickness{k} = stat.thickness;  settings{k} = stat.incidenceSetting;
    if ~isempty(settings{k}), R.provenance{k} = settings{k}.text; end
    R.i1_requested(k) = stat.i1_requested_deg;  R.i1_generated(k) = stat.i1_generated_deg;
    if ~o.Quiet
        fprintf('%10.4g | %8.4f %8.4f | %8.4f %8.4f %8.4f %8.4f | %s\n', values(k), ...
                R.PR_imp(k), R.PR_stage(k), R.eta_p_imp(k), R.eta_p_stage(k), ...
                R.eta_s_stage(k), R.eta_p_target(k), R.status{k});
    end
end

% ---------------- reference point, changes, elasticities ----------------
% Converged points only: a finite PR alone does not show that the solve
% finished (designStatus.m).
ok = R.converged;
if isfinite(xBase) && xBase >= min(values) && xBase <= max(values)
    xWant = xBase;
    R.refNote = 'converged point nearest the base value';
else
    xWant = values(ceil(n/2));
    R.refNote = 'converged point nearest the middle; base value outside the range';
end
R.xBase = xBase;
yNames = {'PR_stage', 'eta_p_stage', 'PR_imp', 'eta_p_imp'};
okIdx  = find(ok);
if isempty(okIdx)
    R.ref = [];
    R.refNote = 'no converged point: no reference, changes or derivatives';
    R.dPR_pct = nanv;  R.dEta_pts = nanv;
    R.stencil = struct('type', 'none', 'points', [], 'bladeJump', false);
    for q = 1:numel(yNames), R.slope.(yNames{q}) = NaN;  R.elasticity.(yNames{q}) = NaN; end
else
    [~, j] = min(abs(values(okIdx) - xWant));
    R.ref  = okIdx(j);
    R.dPR_pct  = 100*(R.PR_stage/R.PR_stage(R.ref) - 1);
    R.dEta_pts = 100*(R.eta_p_stage - R.eta_p_stage(R.ref));
    R.dPR_pct(~ok) = NaN;  R.dEta_pts(~ok) = NaN;
    R.stencil = stencilAt(R.ref, ok, R.ZI);
    for q = 1:numel(yNames)
        [R.slope.(yNames{q}), R.elasticity.(yNames{q})] = ...
            derivative(values, R.(yNames{q}), R.ref, R.stencil);
    end
end
% Ranking: accepted designs only, and only if the whole study has one
% incidence setting. Exploratory designs get their own list, same rule.
R.comparison = efficiencyComparison(settings, path);
R.rankable   = R.accepted & R.comparison.allowed;
accIdx = find(R.rankable);
[~, j] = sort(R.eta_p_stage(accIdx), 'descend');
R.rank = accIdx(j);
expIdx = find(R.exploratory);
[~, j] = sort(R.eta_p_stage(expIdx), 'descend');
R.rank_exploratory = expIdx(j);
if ~R.comparison.allowed, R.rank_exploratory = []; end

R.notes = {};
if any(R.stencil.bladeJump)
    R.notes{end+1} = ['the blade count changes between the points used for the ' ...
        'derivative: the slope is a step, not a derivative.'];
end
if ~isempty(expIdx)
    R.notes{end+1} = sprintf(['%d point(s) are exploratory (hypothesis, experiment or undeclared origin of the ' ...
        'incidence) and are NOT part of the ranking.'], numel(expIdx));
end
if ~R.comparison.allowed
    R.notes{end+1} = [R.comparison.reason '. No best design is given, in either list. The raw values are kept.'];
elseif isempty(R.rank)
    R.notes{end+1} = 'no accepted design in this sweep, so nothing is ranked. See R.violations.';
elseif max(abs(R.PR_stage(accIdx)/R.PR_stage(accIdx(1)) - 1)) > 1e-3
    R.notes{end+1} = ['the accepted designs deliver different pressure ratios: their ' ...
        'efficiencies are not at equal duty. Use mode 3 to compare at a fixed PR.'];
end
flatEta = sum(ok) > 1 && max(R.eta_p_imp(ok)) - min(R.eta_p_imp(ok)) < 1e-6;
if startOnly
    R.notes{end+1} = ['the blade length comes from the generated blade (D2, the default): LBratio is only the ' ...
        'starting value of that loop, so nothing should respond. It acts with the legacy formulation.'];
elseif flatEta && isempty(warnTxt)
    R.notes{end+1} = ['impeller efficiency is flat: this variable does not move phi or Mu2, ' ...
        'and the correlations do not see geometry. Only diffuser/exit losses respond.'];
end
if strcmpi(o.Diffuser, 'vaned') && sum(ok) > 2
    R.notes{end+1} = ['vaned exit system: the sizing scan re-selects divergence angle and ' ...
        'area ratio (opts.vaned.twoThetaGrid, ARgrid) at every point, so the stage response ' ...
        'can be stepwise. Give single grid values in ''Base'' to freeze the vane geometry.'];
end
allNotes = unique([R.solverNotes{:}]);
if ~o.Quiet
    if ~isempty(allNotes)
        fprintf('\nSolver notes raised in the sweep (per point in R.solverNotes):\n');
        fprintf('  %s\n', allNotes{:});
    end
    fprintf('\n%d points: %d converged, %d physically feasible, %d accepted, %d exploratory.\n', ...
            n, sum(R.converged), sum(R.feasible), sum(R.accepted), sum(R.exploratory));
    if isempty(R.ref)
        fprintf('%s.\n', R.refNote);
    else
        fprintf('Reference point x = %.4g (%s), %s difference.\n', values(R.ref), R.refNote, R.stencil.type);
        fprintf('Local elasticity (x/y)(dy/dx) at the reference point:\n');
        fprintf('  PR_stage %+.4f   eta_p_stage %+.4f   PR_imp %+.4f   eta_p_imp %+.4f\n', ...
                R.elasticity.PR_stage, R.elasticity.eta_p_stage, R.elasticity.PR_imp, ...
                R.elasticity.eta_p_imp);
        fprintf('Over the converged points: PR_stage %+.2f%% to %+.2f%%, eta_p_stage %+.2f to %+.2f points\n', ...
                min(R.dPR_pct), max(R.dPR_pct), min(R.dEta_pts), max(R.dEta_pts));
    end
    if R.comparison.allowed
        fprintf('Efficiency: %s.\n', R.comparison.reason);
        if ~isempty(R.rank), fprintf('Ranking by eta_p_stage          : x = %s\n', sprintf('%.5g  ', R.x(R.rank))); end
        if ~isempty(R.rank_exploratory), fprintf('Exploratory, separate list      : x = %s\n', sprintf('%.5g  ', R.x(R.rank_exploratory))); end
    end
    for k = 1:numel(R.notes), fprintf('NOTE: %s\n', R.notes{k}); end
end

% ---------------- CSV ----------------
csv = o.CSV;
if isnumeric(csv) && isnan(csv)
    csv = fullfile('sensitivity_results', ['sensitivity_' regexprep(varName, '[^\w]', '_') '.csv']);
end
if ~isempty(csv)
    folder = fileparts(csv);
    if ~isempty(folder) && ~exist(folder, 'dir'), mkdir(folder); end
    writeCSV(csv, R);
    R.csv = csv;
    if ~o.Quiet, fprintf('Results written to %s\n', csv); end
end

% ---------------- plot ----------------
if o.Plot
    plotStudy(R);
end
end

% ======================================================================
function c = uniqueNotes(txt)
% first line of each NOTE/WARNING block, numbers stripped so that repeats
% across inner iterations collapse to one entry
L = strsplit(txt, sprintf('\n'));
L = strtrim(L(~cellfun(@isempty, regexp(L, '^\s*(NOTE|WARNING)', 'once'))));
L = regexprep(L, '=\s*[-+0-9.eE]+', '= #');
c = unique(L);
end

% ======================================================================
function st = stencilAt(i, ok, ZI)
% Points used for the derivative at i: the immediate neighbours that
% converged. bladeJump: the integer blade count differs between them.
n = numel(ok);
pts = [];
if i > 1 && ok(i-1), pts = i - 1; end
hasLow = ~isempty(pts);
if i < n && ok(i+1), pts = [pts, i + 1]; end
switch numel(pts)
    case 2,  st.type = 'central';
    case 1,  st.type = 'one-sided';
             if hasLow, pts = [pts, i]; else, pts = [i, pts]; end
    otherwise, st.type = 'none';
end
st.points = pts;
st.bladeJump = numel(unique(round(ZI([pts, i])))) > 1;
end

% ======================================================================
function [dydx, E] = derivative(x, y, i, st)
% Finite difference dy/dx over st.points and the elasticity (x/y)(dy/dx).
dydx = NaN;  E = NaN;
if isempty(st.points), return; end
a = st.points(1);  b = st.points(end);
dydx = (y(b) - y(a))/(x(b) - x(a));
if x(i) ~= 0 && y(i) ~= 0, E = dydx*x(i)/y(i); end
end

% ======================================================================
function writeCSV(fn, R)
fid = fopen(fn, 'w');
if fid < 0, warning('sensitivityStudy: cannot write %s', fn); return; end
fprintf(fid, '# sensitivity of efficiency and PR to %s (%s), mode %d, model %s, %s diffuser. Efficiency: %s\n', ...
        R.variable, R.path, R.mode, R.model, R.diffuser, R.comparison.reason);
q = @(c) strrep(strjoin(c, '; '), '"', '''');
fprintf(fid, ['x_%s,x_SI,PR_imp,PR_stage,PR_target,PR_err,eta_p_imp,eta_p_stage,eta_s_stage,' ...
              'eta_p_target,dPR_pct,dEta_pts,N_rpm,U2,Mu2,phi,power_kW,nWarn,ZI,throat_margin,' ...
              'converged,evaluated,feasible,accepted,status,failed_checks,' ...
              'rankable,exploratory,rests_on,i1_requested_deg,i1_generated_deg,' ...
              'i1h_requested_deg,i1h_generated_deg,i1s_requested_deg,i1s_generated_deg,BL,' ...
              'throat_ratio_geometric,throat_ratio_contracted_sizing,throat_ratio_contracted_generated,contraction_valid,' ...
              'incidence_setting,thickness_basis,warnings,efficiency_comparable,comparison\n'], ...
        regexprep(R.unit, '[^\w]', ''));
for k = 1:numel(R.x)
    fprintf(fid, '%.8g,%.8g,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.4f,%.4f,%.2f,%.3f,%.4f,%.5f,%.3f,%g,%g,%.5f,%d,%d,%d,%d,"%s","%s",%d,%d,"%s",%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.5f,%.5f,%.5f,%.5f,%g,"%s","%s","%s",%d,"%s"\n', ...
        R.x(k), R.x_SI(k), R.PR_imp(k), R.PR_stage(k), R.PR_target(k), R.PR_err(k), ...
        R.eta_p_imp(k), R.eta_p_stage(k), R.eta_s_stage(k), R.eta_p_target(k), ...
        R.dPR_pct(k), R.dEta_pts(k), R.N(k), R.U2(k), R.Mu2(k), R.phi(k), R.power_kW(k), ...
        R.nWarn(k), R.ZI(k), R.throat_margin(k), R.converged(k), R.evaluated(k), ...
        R.feasible(k), R.accepted(k), R.status{k}, strrep(strjoin(R.violations{k}, '; '), '"', ''''), ...
        R.rankable(k), R.exploratory(k), strrep(strjoin(R.restsOn{k}, '; '), '"', ''''), R.i1_requested(k), R.i1_generated(k), ...
        R.i1h_requested(k), R.i1h_generated(k), R.i1s_requested(k), R.i1s_generated(k), R.BL(k), ...
        R.throat_ratio(k), R.capacity_sizing(k), R.capacity_generated(k), R.capacity_valid(k), ...
        q({R.provenance{k}}), q({R.thickness{k}}), q(R.warnNames{k}), R.comparison.allowed, q({R.comparison.reason}));
end
fclose(fid);
end

% ======================================================================
function plotStudy(R)
% Converged points only. Unconverged and failed points stay in R and the CSV.
hide = ~R.converged;
for f = {'PR_imp', 'PR_stage', 'eta_p_imp', 'eta_p_stage', 'eta_s_stage'}
    R.(f{1})(hide) = NaN;
end
if isempty(R.ref), return; end
xl = sprintf('%s [%s]', R.variable, R.unit);
figure('Name', ['Sensitivity: ' R.variable], 'Color', 'w', 'Position', [80 80 1350 520]);
subplot(1,3,1);
plot(R.x, R.PR_imp, 's--', R.x, R.PR_stage, 'o-', 'LineWidth', 1.4);  hold on;
if any(isfinite(R.PR_target)) && numel(unique(R.PR_target(isfinite(R.PR_target)))) == 1
    plot(R.x, R.PR_target, 'k:', 'LineWidth', 1);
    legend('impeller P02/P01', 'stage', 'cycle target', 'Location', 'southoutside');
else
    legend('impeller P02/P01', 'stage', 'Location', 'southoutside');
end
markRef(R);  grid on;  xlabel(xl, 'Interpreter', 'none');  ylabel('total pressure ratio');
title('Pressure ratio');
subplot(1,3,2);
plot(R.x, R.eta_p_imp, 's--', R.x, R.eta_p_stage, 'o-', R.x, R.eta_s_stage, '^-', ...
     R.x, R.eta_p_target, 'k:', 'LineWidth', 1.4);
markRef(R);  grid on;  xlabel(xl, 'Interpreter', 'none');  ylabel('efficiency');
legend('\eta_p impeller', '\eta_p stage', '\eta_s stage (t-t)', '\eta_p target', 'Location', 'southoutside');
if R.comparison.allowed, title('Efficiency'); else, title('Efficiency: NOT comparable, incidence varies'); end
subplot(1,3,3);
plot(R.x, R.dPR_pct, 'o-', R.x, R.dEta_pts, 's-', 'LineWidth', 1.4);
markRef(R);  grid on;  xlabel(xl, 'Interpreter', 'none');
ylabel('change from reference');
legend('\Delta PR_{stage} [%]', '\Delta\eta_{p,stage} [points]', 'Location', 'southoutside');
title(sprintf('Change from x = %.4g', R.x(R.ref)));
end

function markRef(R)
yl = ylim;  hold on;
plot([R.x(R.ref) R.x(R.ref)], yl, 'Color', [0.6 0.6 0.6], 'LineStyle', '-', 'HandleVisibility', 'off');
ylim(yl);
end

% ======================================================================
function cat = catalogue()
% key, cfg path, unit, scale (unit -> SI), applies to diffuser, extra overrides, description
C = {
 'N',          'N',                        'RPM',  1,     '',         {}, 'rotational speed (modes 1/2)';
 'r2',         'r2',                       'mm',   1e-3,  '',         {}, 'impeller tip radius (modes 1/2)';
 'm_dot',      'm_dot',                    'kg/s', 1,     '',         {}, 'mass flow';
 'PR',         'PR',                       '-',    1,     '',         {}, 'cycle PR target (drives mode 3)';
 'T0_1',       'T0_1',                     'K',    1,     '',         {}, 'inlet total temperature';
 'P0_1',       'P0_1',                     'kPa',  1e3,   '',         {}, 'inlet total pressure';
 'r1h',        'r1h',                      'mm',   1e-3,  '',         {}, 'inlet hub radius';
 'alpha1',     'alpha1_deg',               'deg',  1,     '',         {}, 'inlet pre-whirl angle';
 'r2max',      'opts.designPoint.r2max',   'mm',   1e-3,  '',         {}, 'rotor radius limit (mode 3)';
 'Nmax',       'opts.designPoint.Nmax',    'RPM',  1,     '',         {}, 'speed limit (mode 3)';
 'alpha1p',    'opts.inlet.alpha1p_bar_deg','deg', 1,     '',         {}, 'mean inlet relative flow angle';
 'i1',         'opts.inlet.i1_bar_deg',    'deg',  1,     '',         {}, 'mean inducer incidence';
 'BLmax',      'opts.outer.BLmax',         '-',    1,     '',         {}, 'blade loading limit (sets Z)';
 'LBratio',    'opts.outer.LBratio',       '-',    1,     '',         {}, 'blade length / r2 (legacy form; else start value)';
 'clearance',  'opts.corr.clearance',      'mm',   1e-3,  '',         {}, 'tip clearance';
 'Ra',         'opts.corr.Ra',             'um',   1e-6,  '',         {}, 'surface roughness';
 'dEta',       'opts.corr.dEta',           '-',    1,     '',         {}, 'calibration offset on eta_p,imp';
 'I_B',        'opts.work.I_B',            '-',    1,     '',         {'opts.work.mode','specified'}, 'specified blade work coefficient';
 'k_fric',     'opts.diffuser.k',          '-',    1,     '',         {}, 'diffuser wall-friction constant (Japikse)';
 'r5_r2',      'opts.diffuser.r5_r2',      '-',    1,     'vaneless', {}, 'vaneless diffuser exit radius ratio';
 'b3_b2',      'opts.diffuser.b3_b2',      '-',    1,     'vaneless', {}, 'vaneless diffuser pinch';
 'i3',         'opts.vaned.i3_deg',        'deg',  1,     'vaned',    {'opts.vaned.i3max_deg', -90}, 'vane incidence (choke adjustment off)';
 'r3_r2',      'opts.vaned.r3_r2',         '-',    1,     'vaned',    {}, 'vane leading-edge radius ratio';
 'Z_VD',       'opts.vaned.Z',             '-',    1,     'vaned',    {}, 'number of diffuser vanes';
 'rmax',       'opts.casing.rmax',         'mm',   1e-3,  'vaned',    {}, 'casing (gas-path) radius limit';
 'alpha6',     'opts.deswirl.alpha6_deg',  'deg',  1,     'vaned',    {}, 'combustor-inlet swirl';
 'DF',         'opts.deswirl.DF',          '-',    1,     'vaned',    {}, 'deswirl Lieblein DF target';
 'aspect',     'opts.deswirl.aspect',      '-',    1,     'vaned',    {}, 'deswirl aspect ratio h/c';
};
cat = cell2struct(C, {'key','path','unit','scale','needs','extra','desc'}, 2);
end

function [e, known] = lookupVar(cat, name)
keys = {cat.key};  paths = {cat.path};
i = find(strcmpi(keys, name), 1);
if isempty(i), i = find(strcmp(paths, name), 1); end
if isempty(i)
    e = struct('key', name, 'path', name, 'unit', 'SI', 'scale', 1, 'needs', '', ...
               'extra', {{}}, 'desc', 'cfg path (SI)');
    known = false;
else
    e = cat(i);  known = true;
end
end

function listCatalogue()
cat = catalogue();
fprintf('\n%-4s %-10s %-6s %-30s %s\n', '#', 'name', 'unit', 'cfg path', 'description');
for i = 1:numel(cat)
    nd = '';
    if ~isempty(cat(i).needs), nd = sprintf(' [%s only]', cat(i).needs); end
    fprintf('%-4d %-10s %-6s %-30s %s%s\n', i, cat(i).key, cat(i).unit, cat(i).path, cat(i).desc, nd);
end
fprintf('Any other cfg path (e.g. opts.geom.TaperRatio) can be swept in SI units.\n\n');
end

% ======================================================================
function [varName, values, opts] = askUser(cat)
fprintf('\n=== Sensitivity study: efficiency and pressure ratio ===\n');
m = askNum('Base case: 1 = JetCat, 2 = NASA 8:1', 1);
models = {'jetcat', 'nasa'};  model = models{min(max(round(m),1),2)};
mode = askNum('Mode: 1 = validation, 2 = fixed r2/N, 3 = design from PR target', 1);
dsel = askNum('Diffuser: 1 = vaneless, 2 = vaned + axial exit', 1);
dif = 'vaneless';  if dsel == 2, dif = 'vaned'; end
base = {'model', model, 'diffuserType', dif, 'opts.throat.enabled', false, ...
        'opts.export.writeCSV', false, 'opts.export.writeBladeGen', false, ...
        'opts.export.writeSurfaces', false};
cfg0 = [];
try, ws = warning('off','all'); evalc('cfg0 = meanlineConfig(mode, base{:});'); warning(ws); catch, end
fprintf('\n%-4s %-10s %-6s %-12s %s\n', '#', 'name', 'unit', 'base value', 'description');
for i = 1:numel(cat)
    bv = NaN;
    try, parts = strsplit(cat(i).path, '.'); bv = getfield(cfg0, parts{:})/cat(i).scale; catch, end %#ok<GFLD>
    nd = '';  if ~isempty(cat(i).needs), nd = sprintf(' [%s only]', cat(i).needs); end
    fprintf('%-4d %-10s %-6s %-12.5g %s%s\n', i, cat(i).key, cat(i).unit, bv, cat(i).desc, nd);
end
fprintf('0    (type any cfg path, SI units)\n');
k = askNum('Variable number', 1);
if k == 0
    varName = input('cfg path: ', 's');
    bv = NaN;
    try, parts = strsplit(varName, '.'); bv = getfield(cfg0, parts{:}); catch, end %#ok<GFLD>
    unit = 'SI';
else
    varName = cat(k).key;  unit = cat(k).unit;
    bv = NaN;
    try, parts = strsplit(cat(k).path, '.'); bv = getfield(cfg0, parts{:})/cat(k).scale; catch, end %#ok<GFLD>
end
if isfinite(bv) && bv ~= 0
    d0 = [0.8*bv, 1.2*bv, 0.05*bv];
else
    d0 = [NaN NaN NaN];
end
x1 = askNum(sprintf('Start [%s]', unit), d0(1));
x2 = askNum(sprintf('Stop  [%s]', unit), d0(2));
dx = askNum(sprintf('Interval [%s]', unit), d0(3));
values = x1:dx:x2;
if abs(values(end) - x2) > 1e-9*max(1, abs(x2)), values(end+1) = x2; end
fprintf('%d points will be run.\n', numel(values));
opts = {'Model', model, 'Mode', mode, 'Diffuser', dif};
end

function v = askNum(prompt, def)
if isfinite(def)
    s = input(sprintf('%s [%g]: ', prompt, def), 's');
else
    s = input(sprintf('%s: ', prompt), 's');
end
if isempty(strtrim(s)), v = def; else, v = str2double(s); end
if ~isfinite(v), error('sensitivityStudy: "%s" is not a number.', s); end
end
