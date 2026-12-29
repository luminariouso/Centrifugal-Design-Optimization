function out = impellerOuterLoop(m_dot, T0_1, P0_1, phi, U2, r2, ...
                                 I, I_B, mu_p, dh_aungier, ...
                                 inletDesign, diffuserType, impellerType, varargin)
% IMPELLEROUTERLOOP  Outer blade-number / backsweep iteration of the
% Schiff/LURC preliminary design procedure (thesis Fig. 3.5 / 3.6).
%
% Given the mean-line results (Meanline_V4.m) and a converged inlet sizing
% (impellerDesign.m), this iterates the number of blades ZI, the backsweep
% angle beta2, the Wiesner slip factor sigma, and the tip distortion
% factor lambda to mutual consistency, per the loop in thesis Fig. 3.6:
%
%   guess ZI, beta2
%     -> exit velocity triangle + thermodynamics (eqs 3.52, 3.22/3.23,
%        3.3, 3.14/3.17/3.18, 2.6, 2.1)
%     -> new ZI from the max blade loading criterion (eqs 3.32, 3.33)
%     -> slip factor sigma (eq 3.25 with radial exit flow => eq 4.7 form)
%     -> tip distortion lambda (eqs 3.20, 3.21, x1.02 if unshrouded)
%     -> new beta2 from the work/slip/continuity relation (eq 3.31)
%   repeat until ZI converges.
%
% ======================= SIGN-CONVENTION CORRECTION ======================
% Thesis eq. (3.29) as printed reads
%     Ctheta2_inf/U2 = 1 - Cm2*tan(beta2)/U2
% while its own Figure 2.5 caption defines POSITIVE beta2 as FORWARD sweep.
% Taken together, those imply forward sweep REDUCES the ideal work input --
% which contradicts the Euler equation (forward sweep increases Cu2 and
% work; see e.g. Radial Flow Turbocompressors, eq. 11.35, where
% lambda_Euler = 1 - sigma_s + phi2*tan(beta2') with backsweep NEGATIVE).
% We therefore use the physics-consistent form
%     Ctheta2_inf = U2 + Cm2*tan(beta2),   beta2 < 0 for backsweep,
% and eq. (3.31) correspondingly becomes
%     I_B = sigma*(1 + (Cm2/U2)*tan(beta2)) - U1*Cu1/U2^2.
% (The lambda*m_dot/(rho2*A2*U2) factor in the printed eq. 3.31 equals
% Cm2/U2 identically once A2 is the geometric area from eq. 3.28, so the
% relation is written directly in that reduced form here.)
% This choice was verified numerically: it converges to backswept blades
% (beta2 ~ -42 deg, Z ~ 18, sigma ~ 0.89, de Haller ~ 0.67 for the JetCat
% P500 default case), all in normal design ranges, whereas the printed
% sign converges to a physically implausible FORWARD-swept design across
% the entire plausible range of exit flow angles.
% =========================================================================
%
% APPROXIMATIONS vs. the full thesis procedure (documented, not hidden):
%  1. Blade mean camberline length LB: the thesis computes this from the
%     generated 3D geometry (eqs 3.34-3.39 + appendix C), which is outside
%     the scope of this 1D loop. Here LB = LBratio*r2 with LBratio = 1
%     (i.e. LB ~ 0.5*D2), per the "camber line length ... typically close
%     to 0.5*D2" guidance in Radial Flow Turbocompressors sec. 7.5.12.
%     Override with 'LBratio' once real geometry exists.
%  1b. TIP DISTORTION ln(phi) COEFFICIENT -- CORRECTED. Aungier (2000)
%     eq (6-5) reads
%        lambda = K_lambda + (0.00175/phi)^2 + 0.0015/phi - 0.022*ln(phi)
%     The Schiff thesis eq (3.20) prints 0.22, a factor of ten larger.
%     Aungier's 0.022 is confirmed in both copies of the source text in the
%     project. The consequence is not cosmetic: at phi = 0.116 the thesis
%     coefficient gives lambda = 1.604, i.e. a tip blockage
%     B2 = 1 - 1/lambda = 37.6%, where real impellers run 10-20%. Aungier's
%     coefficient gives lambda = 1.169, B2 = 14.5%. Since A2 = lambda*mdot/
%     (rho2*Cm2), the exit area and tip width are 27% smaller once
%     corrected. 0.022 is therefore the default; 'LambdaLogCoef',0.22
%     reproduces the thesis.
%
%  2. Klambda (eq 3.21): the equation grouping was recovered from an
%     imperfect text extraction of the thesis; the implemented form is
%       Klam = 1 + (0.3 + (b2/LB)^2) * (b2*A2^2*cos(beta2)^2) ...
%                                     / (LB*A1^2*cos(beta1m)^2)
%     which matches the structure of Aungier's tip-blockage model
%     (eq. 4-12 terms) that eq 3.21 simplifies. Its numerical influence is
%     small (Klam ~ 1.09 for the default case), but treat it as a
%     best-effort parse, not gospel.
%  3. Exit stagnation pressure -- CHANGED 2026-11-24 (loss bookkeeping).
%     The impeller tip is set by the IMPELLER's own head, not the stage's:
%         mu_imp   = eta_I*I_B           Aungier eq (6-9), thesis eq (3.18)
%         eta_imp  = mu_imp/I            polytropic, on TOTAL work (parasitic
%                                        work heats the gas, adds no head)
%         P02/P01  = tau^(eta_imp*gamma/(gamma-1)),  tau = T02/T01
%     Previously P02 = P0_1*(1 + mu_p*U2^2/(cp*T0_1))^(gamma/(gamma-1)) with
%     the STAGE mu_p of eqs (6-1)/(6-2). That (i) put the whole stage loss
%     at the impeller tip, so the vaneless diffuser downstream charged its
%     own friction loss a second time, and (ii) used Schiff's eq (3.17)
%     form, which treats a polytropic head as an isentropic one. Both are
%     switchable for comparison:
%         'ImpellerHead'  'etaI' (default) | 'stage'   (old: 'stage')
%         'HeadRelation'  'polytropic' (default) | 'thesis' (old: 'thesis')
%     See polytropic.m for the relation and its sources.
%  4. IB -> Cu2 uses the simplified eq (3.52), IB = Cu2/U2, i.e. inlet
%     swirl work U1*Cu1/U2^2 neglected in setting the exit triangle
%     (exact for the axial-inflow default, alpha1 = 0).
%
% Required inputs
%   m_dot, T0_1, P0_1   duty + inlet stagnation state [kg/s, K, Pa]
%   phi, U2, r2         flow coefficient [-], tip speed [m/s], tip radius [m]
%   I, I_B, mu_p        Aungier work / blade-work / polytropic-head coeffs
%   dh_aungier          Aungier-predicted enthalpy rise I*U2^2 [J/kg]
%   inletDesign         struct from impellerDesign.m (uses r1h, r1s, r1m,
%                       beta1_span, mdot_calc-consistent geometry)
%   diffuserType        'vaned' (eq 3.23) or 'vaneless' (eq 3.22)
%   impellerType        'unshrouded'/'open' (lambda x1.02) or 'shrouded'
%
% Optional name/value
%   'BLmax'    max blade loading (thesis suggests <= 0.9)      (default 0.9)
%   'LBratio'  LB = LBratio*r2                                  (default 1.0)
%   'Z0'       initial blade count guess                        (default 15)
%   'beta2_0'  initial backsweep guess [rad], NEGATIVE          (default -30 deg)
%   'N_rpm'    rotor speed [RPM]. RETAINED FOR CALL COMPATIBILITY ONLY --
%              U1 at r1m now comes from inletDesign.state.U1m, which is the
%              speed the inlet march actually converged on.
%   'alpha1_deg' inlet pre-whirl [deg]. LIKEWISE UNUSED -- the inlet swirl
%              Cu1 now comes from inletDesign.state.Cu1. Both are ignored
%              rather than removed so existing call sites keep working; the
%              inlet design struct is the single source of truth.
%   'gamma','R','cp'  gas properties                (default 1.4/287/1005)
%   'MaxIter','TolZ'  outer-loop controls           (default 60 / 1e-4)
%   'Verbose'  print per-iteration trace                        (default false)
%
% Output struct "out":
%   ZI          converged blade count (real) ; ZI_round = round(ZI)
%   beta2       backsweep blade angle [rad] (negative)
%   sigma       Wiesner slip factor
%   lambda      tip distortion factor ; Klam component
%   BL          blade loading at convergence (== BLmax by construction)
%   alpha2      exit absolute flow angle [rad]
%   Cu2,Cm2,C2,W2   exit velocities [m/s]
%   T02,P02,T2,P2,rho2   exit thermodynamic state
%   A2,b2       geometric exit area [m^2] and tip width [m]
%   deHaller    W2/W1 (rule of thumb: keep >~ 0.6)
%   LB          camberline length used [m]
%   history     per-iteration trace (ZI, beta2, sigma, lambda)
%
% ITERATION (one loop, four coupled unknowns)
%   variables  Z (blade count), beta2, lambda; sigma follows from Z, beta2
%   start      Z0 = 15, beta2_0 = -30 deg, lambda = 1.3
%   residuals  |dZ| < TolZ = 1e-4, |d beta2| < 1e-6 rad, |d lambda| < 1e-5
%   update     successive substitution, no relaxation: the exit triangle is
%              fixed before the loop, so the map is a strong contraction
%              (5 passes for both validation cases)
%   limit      MaxIter = 60; then out.converged = false and a warning
%   check      a simultaneous Newton-type solve of the same equations gives
%              the same answer to 0.05 % (docs/05)
%
% REFERENCES  Schiff (2013) eqs (3.20)-(3.33), (3.52); Aungier (2000) eqs
%   (4-7)-(4-10), (4-42), (6-4), (6-5), (6-9), (6-10), (6-13); Wiesner (1967).
%   The grouping of K_lambda (note 2 above) agrees with the structure of
%   Aungier (4-12), p. 58.
%
% SOURCE FORMS AS OPTIONS (decisions D2, D3, D4). The fallback values of THIS
% function stay the 5 Dec (legacy) forms. The package never relies on them:
% impellerChain passes cfg.opts.source, whose defaults are D2 to D4.
%   'LB'       camber length [m]; NaN = LBratio*r2. impellerChain passes the
%              length of the generated blade (meanStreamline.m) when
%              opts.source.camberLength = 'geometry'. Schiff p. 24, 35.
%   'W2Model'  'alongBlade'  W2 = Cm2/cos(beta2)            (5 Dec)
%              'triangle'    W2 = sqrt(Cm2^2 + (U2 - Cu2)^2)
%              Schiff fig 3.5, p. 29: W2 follows from the tip velocity
%              triangle. His printed example confirms it (fig 8.9: W2 =
%              106.391 m/s; along the blade it would be 88.1 m/s).
%   'TipDistortion'  where the tip distortion factor lambda = 1/(1 - B2)
%              acts. Angles here are from MERIDIONAL, backsweep negative, so
%              Aungier's -cot(beta2,tangent) is +tan(beta2).
%              'area'  (5 Dec, Schiff 3.28)
%                   Cm2 is the CORE velocity;  m = rho2 Cm2 A2/lambda
%                   A2  = lambda m/(rho2 Cm2)
%                   I_B = sigma (1 + Cm2 tan(beta2)/U2) - U1 Cu1/U2^2
%              'work'  (Aungier 1995 eq 17, p. 5; Aungier 2000 eqs 4-3, 4-5,
%                   6-20; Schiff 3.53, p. 31)
%                   Cm2 is the MEAN velocity;  m = rho2 Cm2 A2   (continuity)
%                   A2  = m/(rho2 Cm2)
%                   I_B = sigma (1 + lambda Cm2 tan(beta2)/U2) - U1 Cu1/U2^2
%                   The core moves at lambda Cm2. Aerodynamic blockage
%                   therefore enters the WORK (deviation of the core along
%                   the blade) and not the passage area.
%              In both, A2 is the area between the blades normal to Cm. Blade
%              METAL enters only when A2 is turned into a width:
%                   b2 = A2/(2 pi r2 - Z tB2/cos(beta2))    Schiff (3.60)
%              With 'work' that width is used here (K_lambda, clearance
%              ratio); with 'area' the 5 Dec width A2/(2 pi r2) is kept.
%   'tB2'      span-effective blade thickness at the tip [m] for (3.60)
%
% DEPARTURES FROM THE SOURCES FOUND IN THE 2026-12-27 AUDIT (the legacy forms;
% package defaults until docs/13; decisions in docs/08):
%   F2  L_B = LBratio*r2 instead of the generated camber length.
%   F3  W2 = Cm2/cos(beta2) assumes the flow leaves along the blade. The
%       relative velocity in the actual triangle, slip included, is
%       W2 = sqrt(Cm2^2 + (U2 - Cu2)^2) (Schiff fig 3.5, p. 29). The code's
%       W2 is about 11 % low, so Z and BL are overstated and the reported
%       de Haller number is 0.74 where the triangle gives 0.83.
%   F4  A2 = lambda m/(rho2 Cm2). Schiff (3.53), p. 31 and Aungier (6-20),
%       p. 121 use A2 = m/(rho2 Cm2) with lambda in the work equation.
%       Schiff's own (3.28) supports the code's form, so the thesis is not
%       consistent with itself; Aungier is unambiguous.
%       The sign correction above is not affected.

p = inputParser;
p.addParameter('BLmax', 0.9);
p.addParameter('LBratio', 1.0);
% Coefficient on the ln(phi) term of the tip distortion correlation.
% 0.022 is Aungier (2000) eq (6-5), verified in both copies of the source.
% The Schiff thesis eq (3.20) prints 0.22 -- a factor-of-10 typo. Pass
% 0.22 only to reproduce thesis-faithful numbers for comparison.
p.addParameter('LambdaLogCoef', 0.022);
p.addParameter('Z0', 15);
p.addParameter('beta2_0', -30*pi/180);
p.addParameter('N_rpm', NaN);
p.addParameter('alpha1_deg', 0);
p.addParameter('gamma', 1.4);
p.addParameter('R', 287.0);
p.addParameter('cp', 1005.0);
p.addParameter('MaxIter', 60);
p.addParameter('TolZ', 1e-4);
p.addParameter('Verbose', false);
% Loss bookkeeping (see APPROXIMATIONS note 3). Defaults are the corrected
% model; 'stage' + 'thesis' reproduce the pre-2026-11-24 numbers.
p.addParameter('ImpellerHead', 'etaI');
p.addParameter('HeadRelation', 'polytropic');
% Additive correction to the impeller polytropic efficiency (size,
% Reynolds, roughness, clearance, calibration) -- see sizeCorrection.m.
% Applied only in the 'etaI' bookkeeping.
p.addParameter('EtaCorrection', 0);
% Fixed (integer) blade count. NaN (default) solves ZI from BL = BLmax as
% before. A finite value holds ZI there and re-converges beta2, sigma and
% lambda at that count: the physical wheel has an integer number of
% blades, and slip (eq 4-7), blockage (eq 3.21) and the backsweep that
% delivers I_B (eq 3.31) must all be evaluated at THAT count (external
% review ER-05). The returned BL is then the loading at the integer count.
p.addParameter('ZFixed', NaN);
p.addParameter('LB', NaN);
p.addParameter('W2Model', 'alongBlade');
p.addParameter('TipDistortion', 'area');
p.addParameter('tB2', 0);
p.parse(varargin{:});
BLmax   = p.Results.BLmax;   LB      = p.Results.LBratio*r2;
lamLog  = p.Results.LambdaLogCoef;
Z       = p.Results.Z0;      beta2   = p.Results.beta2_0;
gamma   = p.Results.gamma;   R       = p.Results.R;   cp = p.Results.cp;
MaxIter = p.Results.MaxIter; TolZ    = p.Results.TolZ;
chatty  = p.Results.Verbose;
Zfix    = p.Results.ZFixed;
if ~isnan(p.Results.LB), LB = p.Results.LB; end
w2tri   = strcmpi(p.Results.W2Model, 'triangle');
lamWork = strcmpi(p.Results.TipDistortion, 'work');
if ~w2tri && ~strcmpi(p.Results.W2Model, 'alongBlade')
    error('impellerOuterLoop: W2Model must be ''alongBlade'' or ''triangle''.');
end
if ~lamWork && ~strcmpi(p.Results.TipDistortion, 'area')
    error('impellerOuterLoop: TipDistortion must be ''area'' or ''work''.');
end
tB2     = p.Results.tB2;
if ~isnan(Zfix)
    if ~(isscalar(Zfix) && isfinite(Zfix) && Zfix >= 1 && Zfix == round(Zfix))
        error('impellerOuterLoop: ZFixed must be a positive integer (got %g).', Zfix);
    end
    Z = Zfix;
end
deg     = pi/180;

if beta2 > 0
    warning('impellerOuterLoop: beta2_0 = %.1f deg is FORWARD sweep; backsweep should be negative.', beta2/deg);
end

% ---- pull inlet quantities from the converged inlet design ----
% CHANGED: these now come from inletDesign.state, i.e. the SAME velocity
% triangle and static density that iterateInletSizing.m converged on.
% Previously this block recomputed its own inlet velocity as
%       rho_1 = P0_1/(R*T0_1);   Cm1 = m_dot/(rho_1*A1_ann);
% which was wrong twice over: (i) it used the STAGNATION density, whereas
% the fluid crossing the inlet plane has the static density (a >12% error at
% the JetCat P500 point), and (ii) it re-derived Cm1 from the annulus
% instead of taking the converged value, so the outer loop and the inlet
% sizing disagreed about the inlet velocity by ~70%. W1 feeds the blade
% loading (eq 3.32/3.33) and the de Haller number, so that inconsistency
% propagated straight into ZI and the reported diffusion.
if ~isfield(inletDesign, 'state')
    error(['impellerOuterLoop: inletDesign has no .state field. This function ' ...
           'now requires the inlet flow state exported by the rewritten ' ...
           'iterateInletSizing.m -- re-run impellerDesign.m with the new signature.']);
end
r1h = inletDesign.r1h;  r1s = inletDesign.r1s;  r1m = inletDesign.r1m;
A1_ann = inletDesign.state.A1_ann;
% mean inlet blade angle: value of beta1_span at (nearest to) r1m.
% NOTE r_span is now non-uniformly spaced (equal-AREA increments per eq
% 3.58), so this nearest-node lookup matters more than it used to.
[~, im] = min(abs(inletDesign.r_span - r1m));
beta1m = inletDesign.beta1_span(im);
% converged inlet velocity triangle (static-density basis)
rho_1 = inletDesign.state.rho1;
Cm1   = inletDesign.state.Cm1;
Cu1   = inletDesign.state.Cu1;
U1    = inletDesign.state.U1m;
% W1 at the mean radius, taken directly from the converged triangle rather
% than as Cm1/cos(beta1m). The two agree only at zero mean incidence; the
% relative FLOW angle is what sets W1, not the blade angle.
W1    = inletDesign.state.W1m;

% ---- exit velocity triangle + thermodynamics (once; Z/beta2-independent) ----
Cu2 = I_B*U2;                                    % eq (3.52), alpha1 ~ 0
switch lower(diffuserType)
    case 'vaneless'
        alpha2 = atan(1/(0.26 + 3*phi));         % eq (3.22)
    case 'vaned'
        alpha2 = (72 - 0.5*log(phi) - 585*phi^2)*deg;   % eq (3.23)
    otherwise
        error('impellerOuterLoop: unknown diffuserType "%s".', diffuserType);
end
Cm2 = Cu2/tan(alpha2);
C2  = sqrt(Cu2^2 + Cm2^2);
T02 = T0_1 + dh_aungier/cp;                      % eq (3.3): ALL work, incl. parasitic
tau2 = T02/T0_1;
gasLoc = struct('gamma', gamma, 'R', R, 'cp', cp);
% impeller head: internal efficiency on blade work (Aungier 6-9 / thesis 3.18)
[~,~,~,~,~,~,etaI] = aungierHead(phi, U2, impellerType, diffuserType);
mu_imp = etaI*I_B;
switch lower(p.Results.ImpellerHead)
    case 'etai'
        eta_imp = mu_imp/I + p.Results.EtaCorrection;   % on total work I
    case 'stage'
        eta_imp = mu_p/I;                        % OLD: stage target at the tip
    otherwise
        error('impellerOuterLoop: ImpellerHead must be ''etaI'' or ''stage''.');
end
P02 = P0_1*polytropic('PR', tau2, eta_imp, gasLoc, p.Results.HeadRelation);
T2  = T02 - C2^2/(2*cp);
P2  = P02*(T2/T02)^(gamma/(gamma-1));            % eq (2.6)
rho2 = P2/(R*T2);                                % eq (2.1)

% unshrouded lambda correction factor
switch lower(impellerType)
    case {'unshrouded','open'},        lamCorr = 1.02;
    case {'shrouded','covered','closed'}, lamCorr = 1.00;
    otherwise, error('impellerOuterLoop: unknown impellerType "%s".', impellerType);
end

% ---- outer iteration (Fig 3.6) ----
lambda = 1.3;   % initial distortion guess; self-consistent within the loop
slipCorrected = false;
history.it = []; history.Z = []; history.beta2 = []; history.sigma = []; history.lambda = [];
converged = false;

for it = 1:MaxIter
    % geometric exit area incl. blockage (eq 3.28) and tip width
    if lamWork
        A2 = m_dot/(rho2*Cm2);                           % continuity, mean Cm2
        b2 = A2/(2*pi*r2 - Z*tB2/cos(beta2));            % eq (3.60), metal
    else
        A2 = lambda*m_dot/(rho2*Cm2);
        b2 = A2/(2*pi*r2);
    end

    % new blade count from BL = BLmax (eqs 3.32 + 3.33 solved for ZI)
    if w2tri
        W2 = hypot(Cm2, U2 - Cu2);                       % tip velocity triangle
    else
        W2 = Cm2/cos(beta2);
    end
    if isnan(Zfix)
        Z_new = 8*pi*r2*U2*I_B/(BLmax*LB*(W1 + W2));
        Z_new = max(Z_new, 5);   % floor: absurd Z means inputs are off
    else
        Z_new = Zfix;            % integer count held; BL follows from it
    end

    % Wiesner slip at zero flow, radial exit flow (eq 3.25 -> 4.7 form).
    % Equivalent to Aungier eq (4-7) sigma = 1 - sqrt(sin beta2_tangent)/Z^0.7,
    % since beta_tangent = 90 + beta_meridional so sin(beta_t) = cos(beta_m).
    sigma = 1 - sqrt(cos(beta2))/Z_new^0.7;

    % --- Wiesner validity limit, Aungier eqs (4-8)/(4-9)/(4-10) ---
    % Busemann's result lets the slip factor be treated as constant only up
    % to a limiting radius ratio eps_LIM; beyond it slip falls off and eq
    % (4-7) over-predicts sigma. This check was previously absent, so a
    % design past the limit would have used an invalid slip factor silently.
    % beta2 is converted to Aungier's tangent datum, in degrees, because
    % eqs (4-9)/(4-10) are written for that convention.
    b2t_deg = 90 + beta2/deg;                       % blade angle from tangent
    eps_ratio = r1m/r2;                             % eq: eps = r1/r2
    sigma_star = sin((19 + 0.2*b2t_deg)*deg);       % eq (4-9)
    eps_lim = (sigma - sigma_star)/(1 - sigma_star);
    if eps_ratio > eps_lim
        % eq (4-10): corrected slip factor beyond the limiting radius ratio
        sigma = sigma*(1 - ((eps_ratio - eps_lim)/(1 - eps_lim))^sqrt(b2t_deg/10));
        slipCorrected = true;
    end

    % tip distortion (eqs 3.20 + 3.21; see APPROXIMATIONS note 2)
    Klam = 1 + (0.3 + (b2/LB)^2) * (b2*A2^2*cos(beta2)^2) ...
                                 / (LB*A1_ann^2*cos(beta1m)^2);
    lambda_new = (Klam + (0.00175/phi)^2 + 0.0015/phi - lamLog*log(phi))*lamCorr;

    % new backsweep from CORRECTED eq (3.31) -- see header
    if lamWork
        tan_b2 = (U2/(lambda_new*Cm2))*((I_B + U1*Cu1/U2^2)/sigma - 1);  % Aungier 1995 (17)
    else
        tan_b2 = (U2/Cm2)*((I_B + U1*Cu1/U2^2)/sigma - 1);
    end
    beta2_new = atan(tan_b2);

    history.it(end+1)     = it;
    history.Z(end+1)      = Z_new;
    history.beta2(end+1)  = beta2_new;
    history.sigma(end+1)  = sigma;
    history.lambda(end+1) = lambda_new;

    if chatty
        fprintf('outer it=%02d  Z=%7.3f  beta2=%7.2f deg  sigma=%.4f  lambda=%.4f\n', ...
                it, Z_new, beta2_new/deg, sigma, lambda_new);
    end

    if abs(Z_new - Z) < TolZ && abs(beta2_new - beta2) < 1e-6 && abs(lambda_new - lambda) < 1e-5
        Z = Z_new; beta2 = beta2_new; lambda = lambda_new;
        converged = true;
        break;
    end
    Z = Z_new; beta2 = beta2_new; lambda = lambda_new;
end

if ~converged
    warning('impellerOuterLoop: outer loop did NOT converge in %d iterations (last dZ trace in out.history).', MaxIter);
end

% final consistent values
if lamWork
    A2 = m_dot/(rho2*Cm2);
    b2 = A2/(2*pi*r2 - Z*tB2/cos(beta2));
else
    A2 = lambda*m_dot/(rho2*Cm2);
    b2 = A2/(2*pi*r2);
end
if w2tri, W2 = hypot(Cm2, U2 - Cu2); else, W2 = Cm2/cos(beta2); end
BL = 2*(4*pi*r2*U2*I_B/(Z*LB))/(W1 + W2);

out.slipCorrected = slipCorrected;
out.epsRatio      = r1m/r2;
out.epsLim        = eps_lim;
if slipCorrected
    warning(['impellerOuterLoop: inlet radius ratio eps = %.3f exceeds the Wiesner ' ...
             'limiting value %.3f; slip factor corrected per Aungier eq (4-10).'], ...
             r1m/r2, eps_lim);
end

% Loss bookkeeping at the impeller tip. mu_p (eqs 6-1/6-2) is the STAGE
% head; eta_I*I_B (eq 6-9) is the IMPELLER head. Their difference is not a
% defect of the correlation set (as an earlier note here claimed): it is
% the head the stage target expects to lose downstream of the impeller
% tip, i.e. in the diffuser. Expressed as efficiency points on total work:
%     dEta_implied = (eta_I*I_B - mu_p)/I
% meanlineSolve compares this with what the diffuser model actually loses.
out.etaI         = etaI;
out.mu_imp       = mu_imp;
out.eta_imp      = eta_imp;              % impeller polytropic eff. used for P02
out.etaCorrection = p.Results.EtaCorrection;
out.mu_stage     = mu_p;
out.eta_stage_target = mu_p/I;
out.dEta_implied = (mu_imp - mu_p)/I;
out.impellerHead = lower(p.Results.ImpellerHead);
out.headRelation = lower(p.Results.HeadRelation);
% retained for continuity with older reports
out.etaI_corr   = mu_p/I_B;
out.etaI_eq69   = etaI;
out.etaI_resid  = out.etaI_corr/out.etaI_eq69 - 1;

out.ZI       = Z;
out.ZI_round = round(Z);
out.ZFixed   = ~isnan(Zfix);
out.BLmax    = BLmax;
out.beta2    = beta2;
out.sigma    = sigma;
out.lambda   = lambda;
out.Klam     = Klam;
out.BL       = BL;
out.alpha2   = alpha2;
out.Cu2 = Cu2;  out.Cm2 = Cm2;  out.C2 = C2;  out.W2 = W2;
out.T02 = T02;  out.P02 = P02;  out.T2 = T2;  out.P2 = P2;  out.rho2 = rho2;
out.A2 = A2;    out.b2 = b2;
out.Cm2_mean = m_dot/(rho2*A2);          % mean over the passage area A2 [m/s]
out.Cm2_core = lambda*out.Cm2_mean;      % core velocity, eq (4-3) [m/s]
out.alpha2p  = atan((Cu2 - U2)/Cm2);     % relative flow angle in the triangle [rad]
out.W2model  = lower(p.Results.W2Model);
out.tipDistortion = lower(p.Results.TipDistortion);
out.W1 = W1;
out.deHaller = W2/W1;
out.LB = LB;
out.converged = converged;
out.history = history;

end
