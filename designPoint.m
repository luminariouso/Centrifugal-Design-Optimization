function dp = designPoint(m_dot, T0_1, P0_1, PR_target, impellerType, diffuserType, varargin)
% DESIGNPOINT  Duty-constrained design-point selection (the "Option 2" tool).
%
% PURPOSE
%   The thesis/Aungier preliminary procedure runs FORWARD: you fix (r2, N),
%   which fixes the flow coefficient phi, which fixes the work I(phi) and
%   hence the pressure ratio the machine DELIVERS. PR is an output, and the
%   PR/eta the user typed had nowhere to go (see Meanline_V4.m history).
%
%   This function inverts that at the DUTY level -- not by forcing the blade
%   geometry to hit a PR (that is the chapter-4 move, which steps off
%   Aungier's calibrated reference design and loses the efficiency
%   correlation), but by choosing the OPERATING POINT (r2, N) on the locus
%   that delivers the target PR, then letting the unchanged forward
%   procedure run there. The whole Aungier chain stays self-consistent, and
%   efficiency comes out as a supported number rather than an assumption.
%
% THE DUTY LOCUS (closed form, no solver needed)
%   PR_target is a STAGE (diffuser-exit) total pressure ratio, and the
%   correlation that predicts it is Aungier's STAGE efficiency eta_p(phi),
%   eqs (6-1)/(6-2). With the true polytropic relation (polytropic.m):
%       PR = tau^(eta_p*gamma/(gamma-1)),   tau = 1 + I(phi)*U2^2/(cp*T0_1)
%   Requiring PR = PR_target fixes the WORK, not the head:
%       dh_req(phi) = cp*T0_1*(PR_target^((gamma-1)/(gamma*eta_p(phi))) - 1)
%       U2 = sqrt(dh_req/I(phi))
%   ('HeadRelation','thesis' restores the pre-2026-11-24 locus,
%    U2 = sqrt(cp*T0_1*(PR^((gamma-1)/gamma)-1)/mu_p).)
%   This places the locus at CORRELATION level. meanlineConfig then trims N
%   at fixed r2 until the ANALYSED stage (impeller eta_I + diffuser march)
%   delivers PR_target -- see opts.designPoint.matchStagePR.
%   Parametrising by phi:
%       r2 = sqrt(m_dot/(rho00*pi*phi*U2))          (from phi's definition)
%       N  = 60*U2/(2*pi*r2)
%   So the 2-D choice of (r2, N) collapses to a 1-D search over phi.
%
% EFFICIENCY IS THE OBJECTIVE, NOT AN INPUT
%   Along the locus, eta_p = mu_p(phi)/I(phi) is a function of phi alone and
%   has an interior maximum (~0.842 near phi = 0.09-0.10, open impeller with
%   the vaneless penalty; ~0.857 without it).
%   This function MAXIMISES eta_p over the feasible phi window. Because PR is
%   met by construction, the cycle/Aungier enthalpy mismatch that Meanline_V4
%   reports collapses to ~0 at the returned point, and the isentropic
%   efficiency eta_s is reported consistently (converted from eta_p at
%   PR_target). There is no separate eta input any more.
%
% r2 AS AN UPPER BOUND (the caller's stated real constraint)
%   r2 decreases as phi increases along the locus, so 'r2max' sets a LOWER
%   bound on phi. Since eta_p falls off above its peak, and the peak
%   typically needs a larger r2 than a compact machine allows, the optimum
%   usually sits right at r2 = r2max -- i.e. "use the biggest rotor you are
%   allowed, spin it as slowly as the duty permits". When r2max is generous
%   enough to reach the eta_p peak, the optimum sits at the peak with
%   r2 < r2max. Both cases are handled; the binding constraint is reported.
%
% CONSTRAINTS
%   'r2max'         HARD upper bound on tip radius [m]        (default Inf)
%   'Nmax'          HARD upper bound on speed [RPM]           (default Inf)
%   'M1s_max'       shroud relative Mach ceiling             (default Inf,
%                   i.e. reported but not enforced; set 1.0 to forbid
%                   transonic inducers)
%   'deHaller_min'  minimum W2/W1                             (default 0,
%                   i.e. reported only; set ~0.6 to enforce)
%   Feasibility is HARD for r2max/Nmax/physical-validity and, if the user
%   sets them, for M1s_max/deHaller_min. Whatever binds is named in the
%   output. If NO phi satisfies all hard constraints, the conflict is
%   reported and the least-violating point is returned with dp.feasible=false.
%
% OTHER OPTIONS
%   'r1h'            hub radius [m], for the inlet/outer runs  (default 0.012)
%   'tB1'           inlet blade thickness [m]           (default 0.02*r2max
%                   if finite, else 1.2e-3)
%   'alpha1p_bar_deg' inlet mean relative flow angle [deg]     (default 60)
%   'optimizeInlet' at the SELECTED point, minimise M1s_rel over
%                   alpha1p_bar (thesis ch.4 inner loop)      (default true)
%   'phiRange'      [lo hi] sweep bounds                 (default [0.04 0.18])
%   'Nphi'          sweep resolution                          (default 15)
%   'gamma','R','cp'                              (default 1.4 / 287 / 1005)
%   'Verbose'       print the sweep table                     (default true)
%
% OUTPUT struct dp
%   phi, r2, N, U2        selected operating point
%   eta_p, eta_s          polytropic / isentropic efficiency at PR_target
%   PR                    delivered PR (== PR_target by construction)
%   ZI, beta2, deHaller, M1s_rel, r1s, r1s_r2   design at the chosen point
%   alpha1p_bar_deg       (possibly optimised) inlet angle used
%   feasible              did the chosen point satisfy all HARD constraints
%   binding               which constraint set the optimum
%   inletDesign, outer    the full sub-structs at the chosen point
%   sweep                 table struct of every evaluated phi (for plotting)
%   H_req                 isentropic head at PR_target [J/kg] (reported only)
%
% UNITS     SI; angles in degrees where the name ends in _deg.
% EQUATIONS On the duty locus, for each phi: U2 from PR_target with the
%   STAGE target efficiency (Aungier 6-1/6-2 or C&R 10.55) and I(phi);
%   r2 = sqrt(m/(rho01 pi phi U2)); N = U2/r2.
% NUMERICS
%   scan        Nphi = 15 values of phi, best feasible eta_p kept. A scan
%               first, because feasibility can switch on and off along phi.
%   refinement  fminbnd on eta_p(phi), or fzero on r2(phi) = r2max when
%               that limit binds (default tolerances)
%   U2(phi)     fixed point, at most 30 passes (the C&R target depends on
%               Mu2); direct when the Aungier target is used
%   inlet angle fminbnd of M1s_rel over 45 to 72 deg at the selected point
% LIMITS
%   The objective is the target CORRELATION, a function of phi (and Mu2),
%   not the analysed stage efficiency. It cannot see blade shape, throat or
%   diffuser. It selects a starting point; it is not a design optimiser
%   (docs/07). The stage PR is matched afterwards by trimStagePR.

p = inputParser;
p.addParameter('r2max',        Inf);
p.addParameter('Nmax',         Inf);
p.addParameter('M1s_max',      Inf);
p.addParameter('deHaller_min', 0);
p.addParameter('r1h',          0.012);
p.addParameter('tB1',          NaN);
p.addParameter('alpha1p_bar_deg', 60);
p.addParameter('optimizeInlet', true);
p.addParameter('phiRange',     [0.04 0.18]);
p.addParameter('Nphi',         15);
p.addParameter('gamma',        1.4);
p.addParameter('R',            287.0);
p.addParameter('cp',           1005.0);
p.addParameter('Verbose',      true);
% Throat choke constraint. designPoint itself runs only inlet + outer loop,
% so the throat needs a full solve per candidate; meanlineConfig supplies
% that as ChokeFn(r2, N), returning margin_geo, CrRatio and CrValid from
% impellerThroat.m.
%   'off'        no throat check (default)
%   'geometric'  margin_geo > 0: design flow passes the geometric throat,
%                Casey & Robinson eqs (11.30)-(11.33)
%   'aungier'    CrValid and CrRatio >= 1.1: contracted throat clears the
%                onset of Aungier's choking loss, eqs (5-31), (5-32)
p.addParameter('ChokeFn',      []);
p.addParameter('ChokeCheck',   'off');
% Loss bookkeeping, forwarded to impellerOuterLoop and used for the locus
p.addParameter('ImpellerHead', 'etaI');
p.addParameter('HeadRelation', 'polytropic');
% Stage efficiency target on the locus: 'aungier' (phi only) or
% 'caseyRobinson' (phi and Mu2, C&R eq 10.55) -- see stageTargetEta.m
p.addParameter('StageTarget', 'aungier');
% Specified blade work coefficient I_B (NaN = Aungier correlation). The
% parasitic part I_par stays on Aungier's correlation.
p.addParameter('WorkIB', NaN);
% Candidate evaluator. When given (meanlineConfig does, unless
% opts.compat.selector = 'legacy'), every candidate's inlet and outer loop
% come from ChainFn(r2, N, alpha1p_bar_deg) = impellerChain on the caller's
% full cfg -- the SAME calculation the final solve runs, with the same
% prewhirl, blade thickness, taper, inlet and outer-loop options, size
% correction and integer blade count (external review ER-04). Without it,
% the fixed settings above are used, as before.
p.addParameter('ChainFn', []);
p.parse(varargin{:});
impHead = p.Results.ImpellerHead;  headRel = p.Results.HeadRelation;
stgTgt  = p.Results.StageTarget;   workIB  = p.Results.WorkIB;
gasL = struct('gamma', p.Results.gamma, 'R', p.Results.R, 'cp', p.Results.cp);
r2max   = p.Results.r2max;    Nmax    = p.Results.Nmax;
M1s_max = p.Results.M1s_max;  dH_min  = p.Results.deHaller_min;
r1h     = p.Results.r1h;      tB1in   = p.Results.tB1;
a1p_bar = p.Results.alpha1p_bar_deg;
optIn   = p.Results.optimizeInlet;
phiRng  = p.Results.phiRange; Nphi    = p.Results.Nphi;
gam     = p.Results.gamma;    Rgas    = p.Results.R;   cp = p.Results.cp;
chatty  = p.Results.Verbose;
chokeFn = p.Results.ChokeFn;
chainFn = p.Results.ChainFn;
chkMode = lower(p.Results.ChokeCheck);
if ~any(strcmp(chkMode, {'off','geometric','aungier'}))
    error('designPoint: ChokeCheck must be ''off'', ''geometric'' or ''aungier''.');
end
if ~strcmp(chkMode, 'off') && isempty(chokeFn)
    error('designPoint: ChokeCheck=''%s'' needs a ChokeFn(r2, N).', chkMode);
end

rho00 = P0_1/(Rgas*T0_1);
H_req = cp*T0_1*(PR_target^((gam-1)/gam) - 1);   % isentropic head (reported only)

if isfinite(r2max), tB1 = 0.02*r2max; else, tB1 = 1.2e-3; end
if ~isnan(tB1in),   tB1 = tB1in; end

% ---- sweep phi along the duty locus -------------------------------------
phis = linspace(phiRng(1), phiRng(2), Nphi);
n    = numel(phis);
[R2,NN,U2v,ETAp,ETAs,ZIv,B2v,DH,M1s,R1S,FEAS,MGEO,CRR] = deal(nan(1,n));
bindtag = cell(1,n);

for k = 1:n
    phi = phis(k);
    [dpt, ok, why] = evalPoint(phi, a1p_bar, false);   % screening: fixed angle
    R2(k)=dpt.r2; NN(k)=dpt.N; U2v(k)=dpt.U2;
    ETAp(k)=dpt.eta_p; ETAs(k)=dpt.eta_s;
    ZIv(k)=dpt.ZI; B2v(k)=dpt.beta2*180/pi; DH(k)=dpt.deHaller;
    M1s(k)=dpt.M1s_rel; R1S(k)=dpt.r1s;
    MGEO(k)=dpt.margin_geo; CRR(k)=dpt.CrRatio;
    FEAS(k)=ok; bindtag{k}=why;
end

% ---- pick the feasible phi with the highest eta_p -----------------------
feasIdx = find(FEAS==1);
if ~isempty(feasIdx)
    [~,jj] = max(ETAp(feasIdx));
    kstar  = feasIdx(jj);
    feasible = true;
else
    % none feasible: report conflict, return least-violating (max eta_p among
    % the ones that at least satisfy the PHYSICAL/r2max/Nmax hard bounds; if
    % even those are empty, the point closest to r2max)
    softOK = find(isfinite(R2) & R2<=r2max*(1+1e-9) & NN<=Nmax*(1+1e-9));
    if ~isempty(softOK)
        [~,jj] = max(ETAp(softOK)); kstar = softOK(jj);
    else
        [~,kstar] = min(abs(R2 - r2max));
    end
    feasible = false;
end
phistar = phis(kstar);

% ---- refine: solve phi to the eta_p peak or the binding r2max edge ------
% If the interior eta_p peak is feasible, locate it precisely; otherwise the
% optimum is at a constraint edge, which the sweep already brackets well.
phi_peak = fminbnd(@(x) -etaP(x), max(phiRng(1),1e-3), phiRng(2));
if feasible
    % evalPoint's ok flag carries every HARD constraint, the throat
    % included, so the interior peak is tested exactly as the sweep was.
    [~, okPeak, whyPeak] = evalPoint(phi_peak, a1p_bar, false);
    if okPeak
        phistar = phi_peak;                 % interior optimum is feasible
        binding = 'eta_p interior maximum';
    elseif strcmp(whyPeak, 'r2 > r2max')
        % optimum is at the r2max edge: solve phi such that r2(phi) = r2max
        phistar = fzero(@(x) r2ofPhi(x) - r2max, [phiRng(1), phiRng(2)]);
        binding = 'r2 = r2max (largest allowed rotor)';
    else
        % Some other HARD constraint (Nmax, M1s_max, deHaller_min, throat)
        % fails at the peak. The r2max edge solve does not apply -- with
        % r2max = Inf it is not even defined -- so keep the best feasible
        % sweep point, phis(kstar), already selected above.
        binding = sprintf('%s at the eta_p peak; best feasible sweep point', whyPeak);
    end
else
    binding = sprintf('INFEASIBLE: %s', bindtag{kstar});
end

% ---- final evaluation at phistar, optionally optimising the inlet angle --
[dfinal, okf, whyf] = evalPoint(phistar, a1p_bar, optIn);
if ~okf && feasible
    binding = sprintf('%s (final point: %s)', binding, whyf);
end

% ---- assemble output -----------------------------------------------------
dp.phi     = phistar;
dp.r2      = dfinal.r2;
dp.N       = dfinal.N;
dp.U2      = dfinal.U2;
dp.eta_p   = dfinal.eta_p;
dp.eta_s   = dfinal.eta_s;
dp.PR      = dfinal.PR;
dp.ZI      = dfinal.ZI;
dp.beta2   = dfinal.beta2;
dp.deHaller= dfinal.deHaller;
dp.M1s_rel = dfinal.M1s_rel;
dp.r1s     = dfinal.r1s;
dp.r1s_r2  = dfinal.r1s/dfinal.r2;
dp.alpha1p_bar_deg = dfinal.a1p_used;
dp.feasible = okf && feasible;
dp.binding  = binding;
dp.inletDesign = dfinal.inletDesign;
dp.outer       = dfinal.outer;
dp.H_req    = H_req;
dp.sweep.phi=phis; dp.sweep.r2=R2; dp.sweep.N=NN; dp.sweep.eta_p=ETAp;
dp.sweep.eta_s=ETAs; dp.sweep.deHaller=DH; dp.sweep.M1s_rel=M1s;
dp.sweep.ZI=ZIv; dp.sweep.beta2=B2v; dp.sweep.feasible=FEAS;
dp.sweep.margin_geo=MGEO; dp.sweep.CrRatio=CRR;
dp.chokeCheck = chkMode;
dp.margin_geo = dfinal.margin_geo;
dp.CrRatio    = dfinal.CrRatio;

% ---- report --------------------------------------------------------------
if chatty
    fprintf('\n=== DESIGN-POINT SELECTION (Option 2: PR as target) ===\n');
    fprintf('target PR = %.3f -> isentropic head = %.0f J/kg\n', PR_target, H_req);
    if isfinite(r2max), fprintf('r2max = %.2f mm (upper bound)', r2max*1000); else, fprintf('r2max = (none)'); end
    if isfinite(Nmax),  fprintf('   Nmax = %.0f RPM', Nmax); end
    if M1s_max<Inf,     fprintf('   M1s_max = %.2f', M1s_max); end
    if dH_min>0,        fprintf('   deHaller_min = %.2f', dH_min); end
    if ~strcmp(chkMode,'off'), fprintf('   chokeCheck = %s', chkMode); end
    fprintf('\n\n  phi     r2[mm]    N[RPM]    eta_p   eta_s   M1s_rel  deHaller  ZI');
    if ~strcmp(chkMode,'off'), fprintf('  margin_geo  CrRatio'); end
    fprintf('   feasible\n');
    for k=1:n
        mark = ''; if k==kstar, mark=' <=='; end
        fprintf(' %.4f  %7.2f  %8.0f   %.4f  %.4f   %.3f    %.3f   %2d', ...
            phis(k), R2(k)*1000, NN(k), ETAp(k), ETAs(k), M1s(k), DH(k), round(ZIv(k)));
        if ~strcmp(chkMode,'off'), fprintf('   %+6.1f%%    %.3f', 100*MGEO(k), CRR(k)); end
        fprintf('    %s%s\n', ternary(FEAS(k)==1,'yes','NO '), mark);
    end
    fprintf('\nSELECTED: phi=%.4f  r2=%.2f mm  N=%.0f RPM  U2=%.1f m/s\n', ...
        dp.phi, dp.r2*1000, dp.N, dp.U2);
    fprintf('          eta_p=%.4f  eta_s=%.4f (at PR=%.3f)  delivered PR=%.3f\n', ...
        dp.eta_p, dp.eta_s, PR_target, dp.PR);
    fprintf('          M1s_rel=%.3f  deHaller=%.3f  r1s/r2=%.3f  beta2=%.2f deg  ZI=%d\n', ...
        dp.M1s_rel, dp.deHaller, dp.r1s_r2, dp.beta2*180/pi, dp.outer.ZI_round);
    fprintf('          binding: %s\n', dp.binding);
    if ~dp.feasible
        fprintf(['\nWARNING: no point on the duty locus satisfies all HARD constraints.\n' ...
                 'The returned point is the least-violating one. The usual conflict is\n' ...
                 'r2max (wants LOW phi -> big rotor) vs M1s_max (wants LOW phi too, but\n' ...
                 'via a bigger inducer) pulling against a compact-rotor requirement.\n' ...
                 'Relax r2max or the Mach ceiling to open a feasible window.\n']);
    end
end

% ======================= nested helpers ==================================
    function e = etaP(phi)
        [~, e] = U2ofPhi(phi);      % stage target at the locus point
    end
    function [I_, Ipar_, IB_, mu_, ep_] = workAt(phi)
        % Aungier work set, with the optional specified blade work
        [I_, Ipar_, IB_, ~, ~, ep_] = aungierHead(phi, 100, impellerType, diffuserType);
        if isfinite(workIB)
            IB_ = workIB;  I_ = IB_ + Ipar_;
        end
        mu_ = ep_*I_;
    end
    function [U2, ep_] = U2ofPhi(phi)
        % tip speed on the duty locus: the stage delivers PR_target at phi
        [I_,~,~,mu_,ep_] = workAt(phi);
        if strcmpi(headRel, 'thesis')
            U2 = sqrt(H_req/mu_);                          % pre-2026-11-24
            return;
        end
        a01 = sqrt(gam*Rgas*T0_1);
        for itU = 1:30                 % fixed point: CR target depends on Mu2
            tauReq = polytropic('tau', PR_target, ep_, gasL, headRel);
            U2 = sqrt(cp*T0_1*(tauReq - 1)/I_);
            if ~strcmpi(stgTgt, 'caseyRobinson'), break; end
            epNew = stageTargetEta(stgTgt, phi, U2/a01, impellerType, diffuserType);
            if abs(epNew - ep_) < 1e-10, ep_ = epNew; break; end
            ep_ = epNew;
        end
    end
    function r2 = r2ofPhi(phi)
        U2 = U2ofPhi(phi);
        r2 = sqrt(m_dot/(rho00*pi*phi*U2));
    end

    function [out, ok, why] = evalPoint(phi, a1p_deg, doOpt)
        [I,~,I_B,mu_p] = workAt(phi);
        [U2, eta_p] = U2ofPhi(phi);
        r2 = sqrt(m_dot/(rho00*pi*phi*U2));
        N  = 60*U2/(2*pi*r2);
        dh_a = I*U2^2;                              % refresh at real U2

        % optionally optimise the inlet mean relative angle for min M1s_rel
        a1p_used = a1p_deg;
        if doOpt
            a1p_used = fminbnd(@(a) m1sOf(a, r2, N, phi), 45, 72);
        end
        if isempty(chainFn)
            d = impellerDesign(m_dot, T0_1, P0_1, 0, N, r2, r1h, ...
                    'tB1', tB1, 'alpha1p_bar_deg', a1p_used, 'Verbose', false);
            o = impellerOuterLoop(m_dot, T0_1, P0_1, phi, U2, r2, ...
                    I, I_B, mu_p, dh_a, d, diffuserType, impellerType, ...
                    'N_rpm', N, 'alpha1_deg', 0, ...
                    'ImpellerHead', impHead, 'HeadRelation', headRel, ...
                    'gamma', gam, 'R', Rgas, 'cp', cp);
            % second inlet pass at converged ZI (as Meanline_V4 does)
            d = impellerDesign(m_dot, T0_1, P0_1, 0, N, r2, r1h, ...
                    'tB1', tB1, 'alpha1p_bar_deg', a1p_used, 'ZI', o.ZI_round, 'Verbose', false);
        else
            cc = chainFn(r2, N, a1p_used);
            d = cc.inlet;  o = cc.outer;
        end

        % stage PR the CORRELATION predicts here (== PR_target on the locus)
        PRdel = polytropic('PR', 1 + I*U2^2/(cp*T0_1), eta_p, gasL, headRel);
        eta_s = (PR_target^((gam-1)/gam) - 1) / (PR_target^((gam-1)/(gam*eta_p)) - 1);

        out.phi=phi; out.r2=r2; out.N=N; out.U2=U2;
        out.eta_p=eta_p; out.eta_s=eta_s; out.PR=PRdel;
        out.ZI=o.ZI; out.beta2=o.beta2; out.deHaller=o.deHaller;
        out.M1s_rel=d.state.M1s_rel; out.r1s=d.r1s;
        out.a1p_used=a1p_used; out.inletDesign=d; out.outer=o;

        % throat: full solve at (r2, N) via the caller-supplied ChokeFn
        out.margin_geo = NaN;  out.CrRatio = NaN;  out.CrValid = false;
        chokeOK = true;  chokeWhy = '';
        if ~strcmp(chkMode, 'off')
            if nargin(chokeFn) >= 3
                ch = chokeFn(r2, N, a1p_used);    % same inlet angle as the candidate
            else
                ch = chokeFn(r2, N);
            end
            out.margin_geo = ch.margin_geo;
            out.CrRatio    = ch.CrRatio;
            out.CrValid    = ch.CrValid;
            switch chkMode
                case 'geometric'
                    chokeOK  = ch.margin_geo > 0;
                    chokeWhy = 'throat chokes (geometric)';
                case 'aungier'
                    chokeOK  = ch.CrValid && ch.CrRatio >= 1.1;
                    chokeWhy = 'CrRatio < 1.1 (Aungier 5-32)';
            end
        end

        ok = (r2 <= r2max*(1+1e-9)) && (N <= Nmax*(1+1e-9)) ...
             && (M1s_max==Inf || d.state.M1s_rel <= M1s_max) ...
             && (out.deHaller >= dH_min) && isreal(r2) && r2>0 ...
             && chokeOK;
        why = 'feasible';
        if      r2 > r2max*(1+1e-9),           why='r2 > r2max';
        elseif  N  > Nmax*(1+1e-9),            why='N > Nmax';
        elseif  M1s_max<Inf && d.state.M1s_rel>M1s_max, why='M1s_rel > M1s_max';
        elseif  out.deHaller < dH_min,         why='deHaller < min';
        elseif  ~chokeOK,                      why=chokeWhy;
        end
    end

    function m = m1sOf(a1p_deg, r2, N, phi)
        if isempty(chainFn)
            d = impellerDesign(m_dot, T0_1, P0_1, 0, N, r2, r1h, ...
                    'tB1', tB1, 'alpha1p_bar_deg', a1p_deg, 'Verbose', false);
        else
            cc = chainFn(r2, N, a1p_deg);
            d = cc.inlet;
        end
        m = d.state.M1s_rel;
    end
end

function s = ternary(c,a,b), if c, s=a; else, s=b; end, end
