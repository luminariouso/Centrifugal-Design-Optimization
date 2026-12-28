function s = designStatus(design, varargin)
% DESIGNSTATUS  Say what a solved design may be used for.
%
%   s = designStatus(design)        design from meanlineSolve
%   s = designStatus([], err)       the solve threw err (MException)
%
% PURPOSE
%   A finite pressure ratio does not make a design valid. A solve can stop
%   at its iteration limit, or converge on an impeller whose throat cannot
%   pass the flow, and still return plausible numbers. Every study that
%   compares designs (sweep, sensitivityStudy, a future optimiser) asks
%   this one function, so all of them use the same rules.
%
% THE LEVELS. Each needs the one before it.
%   converged   every loop and march finished inside its tolerance and the
%               stage PR and efficiencies are finite. Needed before a
%               number may enter a derivative or a comparison.
%   evaluated   the checks that decide physical feasibility were run: the
%               impeller throat was computed. It is false when
%               opts.throat.enabled = false.
%   feasible    the flow can exist: the design flow passes the geometric
%               throat (margin_geo > 0, Casey & Robinson 2021, eqs
%               11.30-11.34) and no 'physical' item of design.accept
%               fails. This does not depend on opts.accept.choke.
%   accepted    every item of design.accept passes, including the design
%               rules and the limits set by the user, and the design rests
%               on no hypothesis, no experiment and no open question about
%               the origin of its incidence (see below).
%
% FOUR WORDS THAT ARE NOT THE SAME
%   design.accept.ok   the ordinary numerical and geometric checks pass. It
%                      ignores hypotheses, so a D7 design can have it.
%   accepted           accept.ok, and nothing unpublished or undeclared
%   rankable           accepted, AND its efficiency may be compared. A single
%                      design has it only at the reference incidence setting
%                      (zero requested mean incidence, incidenceSetting.m),
%                      because the model has no incidence loss. A study that
%                      holds another incidence FIXED at all its points may
%                      rank its accepted points (efficiencyComparison.m).
%   rank_exploratory   list of sweep / sensitivityStudy for exploratory
%                      designs. It IS sorted by stage efficiency, but only if
%                      the incidence setting is the same at every point.
%   'Passes the checks' says nothing about 'better than another design'.
%
% SIX SEPARATE QUESTIONS (separated 2026-12-28; docs/12)
%   1 convergence          converged
%   2 geometric margin     throatOK, margin_geo; capacity = C_r A_th/A*
%   3 incidence checks     incidence (requested and generated angle against
%                          each reading of Aungier 1995 eq 12). Reported for
%                          every design. NOT a physical feasibility rule: a
%                          failure here changes neither feasible nor accepted
%   4 what it rests on     hypotheses (unpublished readings of a source),
%                          experiments (this project's own derivations),
%                          undeclared (a manual incidence that sits on the
%                          hypothetical bound and has no declared origin)
%   5 comparable           incidenceSetting: what was prescribed, and where
%                          the number came from
%   6 eligible to rank     rankable = accepted, 4 empty, 5 = reference
%
% OUTPUT (struct s)
%   converged, evaluated, feasible, accepted   logical, see above
%   exploratory logical: every ordinary check passes, but the design rests
%               on a hypothesis or an experiment, or its origin is open.
%   rankable    logical, see above. The only flag a ranking may use.
%   rankNote    why it is or is not rankable, one line
%   incidenceSetting   struct from incidenceSetting.m ([] for old designs)
%   thickness   text: basis of the blade thickness. Never a production choice
%   label       one of
%                 'accepted'
%                 'exploratory, rests on a HYPOTHESIS'
%                 'exploratory, rests on an EXPERIMENT'
%                 'exploratory, origin of the incidence NOT DECLARED'
%                 'feasible, rejected by constraints'
%                 'converged, physically infeasible'
%                 'converged, not fully evaluated'
%                 'not converged'
%                 'numerically failed'
%   labelBefore the label the rules of c85c6a1 gave, so that results/14, 21
%               and 22 stay identifiable: 'accepted' where the requested
%               angle met the hypothetical bound
%   violations  cell array: names of the failed checks, or the error text
%   hypotheses, experiments, undeclared   cell arrays, as in design
%   incidence   struct array, one per reading (incidenceLimit.m, L.check);
%               i1_requested_deg, i1_generated_deg at the mean radius
%   margin_geo, throatOK, capacity
%   eta_p_rank, eta_s_rank   stage efficiencies FOR RANKING ONLY. NaN unless
%               rankable, so max() over a set of designs can never select an
%               invalid, unchecked or hypothesis-dependent one, nor one that
%               wins by an incidence the model does not charge for. The raw
%               values are always in design.stage.
%
% ASSUMPTIONS AND LIMITS
%   'feasible' covers only what the package models: choke, continuity and
%   the diffuser marches. It says nothing about stress, vibration or stall.
%   Classification only: no equation is solved and no value is changed.
%
% See also meanlineSolve (acceptanceGate), sweep, sensitivityStudy.

s = struct('converged', false, 'evaluated', false, 'feasible', false, ...
           'accepted', false, 'label', 'numerically failed', ...
           'violations', {{}}, 'eta_p_rank', NaN, 'eta_s_rank', NaN, ...
           'hypotheses', {{}}, 'experiments', {{}}, 'exploratory', false, 'rankable', false, ...
           'labelBefore', 'numerically failed', 'undeclared', {{}}, 'rankNote', 'not an accepted design', ...
           'incidenceSetting', [], 'thickness', '', ...
           'margin_geo', NaN, 'throatOK', false, 'capacity', NaN, 'incidence', struct([]), ...
           'i1_requested_deg', NaN, 'i1_generated_deg', NaN);

if ~isempty(varargin)
    s.violations = {varargin{1}.message};
    return
end

st    = design.stage;
items = design.accept.items;
if isfield(design, 'hypotheses'),  s.hypotheses  = design.hypotheses;  end
if isfield(design, 'experiments'), s.experiments = design.experiments; end
if isfield(design, 'undeclared'),  s.undeclared  = design.undeclared;  end
if isfield(design, 'provenance')
    s.incidenceSetting = design.provenance.incidence;  s.thickness = design.provenance.thickness;
end
if ~isempty(design.throat)
    s.margin_geo = design.throat.margin_geo;  s.throatOK = design.throat.margin_geo > 0;
    s.capacity   = design.throat.CrRatio;
end
if isfield(design, 'checks') && isfield(design.checks, 'incidenceLimit')
    s.incidence = design.checks.incidenceLimit.check;
    s.i1_requested_deg = design.checks.leadingEdge.station(2).i_req*180/pi;
    s.i1_generated_deg = design.checks.leadingEdge.station(2).i_real*180/pi;
end
s.violations = {items(~[items.ok] & ~strcmp({items.kind}, 'hypothesis')).name};   % the hypothesis has its own fields

if ~design.converged.all
    s.label = 'not converged';  s.labelBefore = s.label;
    return
end
if ~all(isfinite([st.PR_stage, st.eta_p_stage, st.eta_s_stage]))
    s.violations = {'stage PR or efficiency is not finite'};  s.labelBefore = s.label;
    return
end
s.converged = true;

s.evaluated = ~isempty(design.throat);
if ~s.evaluated
    s.label = 'converged, not fully evaluated';  s.labelBefore = s.label;
    return
end

physical   = strcmp({items.kind}, 'physical');
s.feasible = design.throat.margin_geo > 0 && all([items(physical).ok]);
if ~s.feasible
    choke = 'impeller geometric throat passes the design flow';
    if design.throat.margin_geo <= 0 && ~any(strcmp(s.violations, choke))
        s.violations{end+1} = choke;      % the gate used another choke rule
    end
    s.label = 'converged, physically infeasible';  s.labelBefore = s.label;
    return
end

if ~design.accept.ok
    s.label = 'feasible, rejected by constraints';  s.labelBefore = s.label;
    return
end
s.labelBefore = 'accepted';
if ~isempty(s.hypotheses)
    s.exploratory = true;  s.label = 'exploratory, rests on a HYPOTHESIS';
elseif ~isempty(s.experiments)
    s.exploratory = true;  s.label = 'exploratory, rests on an EXPERIMENT';
elseif ~isempty(s.undeclared)
    s.exploratory = true;  s.label = 'exploratory, origin of the incidence NOT DECLARED';
end
if s.exploratory
    s.rankNote = 'exploratory: outside the ordinary ranking';
    return
end
s.accepted = true;  s.label = 'accepted';
if isempty(s.incidenceSetting), ref = design.cfg.opts.inlet.i1_bar_deg == 0;     % design saved before 2026-12-28
else, ref = s.incidenceSetting.isReference; end
if ref
    s.rankable   = true;
    s.rankNote   = 'comparable with other designs of zero requested mean incidence';
    s.eta_p_rank = st.eta_p_stage;
    s.eta_s_rank = st.eta_s_stage;
else
    s.rankNote = ['passes the checks, but its efficiency is not comparable across incidence settings: ' ...
                  'the model has no incidence loss'];
end
end
