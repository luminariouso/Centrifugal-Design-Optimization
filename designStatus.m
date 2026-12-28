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
%               on no hypothesis and no experiment (see below).
%
% FIVE SEPARATE QUESTIONS (separated 2026-12-28; docs/12)
%   1 convergence          converged
%   2 geometric margin     throatOK, margin_geo; capacity = C_r A_th/A*
%   3 incidence checks     incidence (requested and generated angle against
%                          each reading of Aungier 1995 eq 12). Reported for
%                          every design. NOT a physical feasibility rule: a
%                          failure here changes neither feasible nor accepted
%   4 what it rests on     hypotheses (unpublished readings of a source),
%                          experiments (this project's own derivations)
%   5 eligible to rank     rankable = accepted, and 4 is empty
%
% OUTPUT (struct s)
%   converged, evaluated, feasible, accepted   logical. accepted: every
%               ordinary check passes AND the design rests on no hypothesis
%               and no experiment.
%   exploratory logical: every ordinary check passes, but the design rests
%               on a hypothesis or an experiment.
%   rankable    logical, = accepted. The only flag a ranking may use.
%   label       one of
%                 'accepted'
%                 'exploratory, rests on a HYPOTHESIS'
%                 'exploratory, rests on an EXPERIMENT'
%                 'feasible, rejected by constraints'
%                 'converged, physically infeasible'
%                 'converged, not fully evaluated'
%                 'not converged'
%                 'numerically failed'
%   labelBefore the label the rules of c85c6a1 gave, so that results/14, 21
%               and 22 stay identifiable: 'accepted' where the requested
%               angle met the hypothetical bound
%   violations  cell array: names of the failed checks, or the error text
%   hypotheses, experiments   cell arrays (design.hypotheses, .experiments)
%   incidence   struct array, one per reading (incidenceLimit.m, L.check);
%               i1_requested_deg, i1_generated_deg at the mean radius
%   margin_geo, throatOK, capacity
%   eta_p_rank, eta_s_rank   stage efficiencies FOR RANKING ONLY. NaN unless
%               rankable, so max() over a set of designs can never select an
%               invalid, unchecked or hypothesis-dependent one.
%   eta_p_exploratory, eta_s_exploratory   the same for exploratory designs,
%               NaN otherwise. Never merge the two lists.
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
           'labelBefore', 'numerically failed', 'eta_p_exploratory', NaN, 'eta_s_exploratory', NaN, ...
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
end
if s.exploratory
    s.eta_p_exploratory = st.eta_p_stage;
    s.eta_s_exploratory = st.eta_s_stage;
else
    s.accepted   = true;  s.rankable = true;  s.label = 'accepted';
    s.eta_p_rank = st.eta_p_stage;
    s.eta_s_rank = st.eta_s_stage;
end
end
