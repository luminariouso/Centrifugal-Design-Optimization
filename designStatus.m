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
%               rules and the limits set by the user.
%
% OUTPUT (struct s)
%   converged, evaluated, feasible, accepted   logical
%   label       one of
%                 'accepted'
%                 'feasible, rejected by constraints'
%                 'converged, physically infeasible'
%                 'converged, not fully evaluated'
%                 'not converged'
%                 'numerically failed'
%   violations  cell array: names of the failed checks, or the error text
%   eta_p_rank, eta_s_rank   stage efficiencies FOR RANKING ONLY. They are
%               NaN unless the design is accepted, so max() over a set of
%               designs can never select an invalid or unchecked one.
%
%   s.hypotheses names every unpublished assumption the design rests on
%   (design.hypotheses). An 'accepted' design with an entry here is accepted
%   only under that assumption.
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
           'hypotheses', {{}});

if ~isempty(varargin)
    s.violations = {varargin{1}.message};
    return
end

st    = design.stage;
items = design.accept.items;
if isfield(design, 'hypotheses'), s.hypotheses = design.hypotheses; end
s.violations = {items(~[items.ok]).name};

if ~design.converged.all
    s.label = 'not converged';
    return
end
if ~all(isfinite([st.PR_stage, st.eta_p_stage, st.eta_s_stage]))
    s.violations = {'stage PR or efficiency is not finite'};
    return
end
s.converged = true;

s.evaluated = ~isempty(design.throat);
if ~s.evaluated
    s.label = 'converged, not fully evaluated';
    return
end

physical   = strcmp({items.kind}, 'physical');
s.feasible = design.throat.margin_geo > 0 && all([items(physical).ok]);
if ~s.feasible
    choke = 'impeller geometric throat passes the design flow';
    if design.throat.margin_geo <= 0 && ~any(strcmp(s.violations, choke))
        s.violations{end+1} = choke;      % the gate used another choke rule
    end
    s.label = 'converged, physically infeasible';
    return
end

s.accepted = design.accept.ok;
if s.accepted
    s.label      = 'accepted';
    s.eta_p_rank = st.eta_p_stage;
    s.eta_s_rank = st.eta_s_stage;
else
    s.label = 'feasible, rejected by constraints';
end
end
