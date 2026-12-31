function out = impellerAnalysis(design, varargin)
% IMPELLERANALYSIS  Optional: the impeller performance analysis of Aungier
% (2000), chapters 4 and 5, for the FIXED blade of a finished design.
%
%   design = meanlineSolve(meanlineConfig(3, 'm_dot', 0.9, 'PR', 3.6));
%   out = impellerAnalysis(design);                    both readings of (5-25)
%   out = impellerAnalysis(design, 'Verbose', true);   the same, printed
%   out = impellerAnalysis(design, 'Choking', false);  without (5-32), diagnostic
%
% OPT-IN. meanlineSolve does not call it, no option refers to it, and the
% design is not changed. The sizing, its losses and every baseline stay as
% they are. docs/21 has the derivation, the results and the limits.
%
% QUESTION. The blade, the duty and the inlet state are given. Which exit
% state do the equations allow, and is there one at all?
%   unknown     Cm2; from it lambda, I_B, Cu2, W2, T2, p2, rho2
%   closure     rho2 Cm2 A2 = m                                        p. 85
%   work        I_B = sigma (1 - lambda phi2 cot beta2) - U1 CU1/U2^2  (4-5)
%               sigma (4-7) to (4-10); lambda = 1/(1 - B2) (4-4), (4-12)
%   losses      shock p. 82, (5-27) to (5-42), choking (5-32) included
%   pressure    pt2' = pt2id' - fc (pt1' - p1) sum(w)                  (5-24)
%
% TWO READINGS OF fc = rho_t2' T_t2'/(rho_t1' T_t1'), (5-25), p. 80. With
% L = (1 - p1/pt1') sum(w) and y = pt2'/pt2id' (perfect gas):
%   'entropy'  PRIMARY. Ideal discharge state: y = 1 - L. The entropy rise
%              -R ln(1-L) is that of the same loss at the inlet, exactly, as
%              p. 30 and p. 80 demand. The print does not say "ideal": this
%              is an INTERPRETATION, chosen by the author of the thesis.
%   'actual'   SENSITIVITY. The symbols as printed: y = 1/(1 + L), entropy
%              rise R ln(1+L), smaller by second order. Always computed.
%
% OMITTED: THE INLET CURVATURE CORRECTION (5-26), p. 82,
%     Cm,h1 = Cm1 (1 + kappa_m1 b1/2),   Cm,s1 = Cm1 (1 - kappa_m1 b1/2),
%   kappa_m = -d(alpha_C)/dm, (3-19), p. 41. Here Cm1 is the SAME at hub, mean
%   and shroud. It would act on the shock, the incidence loss and the stall
%   ratio. Reason: the shroud contour of the package turns inwards behind the
%   leading edge, so it gives no reliable kappa_m1. Aungier accepts uniform
%   inflow for the sizing of full-inducer impellers, p. 118, but his analysis
%   contains the correction. docs/21, section 5, has its size.
%
% FLAGS, kept apart because they answer different questions
%   flags.throatScreen   'pass' if Cr Ath >= A*, generated contraction ratio.
%                        'fail': no subsonic throat velocity, no exit solution
%   flags.exitClosure    .entropy, .actual: 'root' | 'no root' | 'not evaluated'
%   flags.readingsAgree  'yes' | 'no': do both readings answer that question alike
%   flags.inducerStall   'yes' | 'no': W1s/Wth >= 1.75 (5-29)
%   flags.bladeStall     'yes' | 'no': D_eq > 2 (4-41), p. 67, primary reading
%                        These three are 'not evaluated' where the value does
%                        not exist. That is neither a pass nor a fail
%   flags.evidence       flow coefficient and stage pressure ratio against
%                        p. 70. He states no limit for the Mach number
%   out.assumptions      every interpretation, approximation and omission
%
% OUTPUT  out.entropy, out.actual: peak (largest exit flow over the duty and
%   its Cm2; the flow is held fixed inside the correlations, so this is NO
%   choke flow), and with a root Cm2, Cu2, W2, T2, P2, rho2, lambda, I_B, I,
%   P02, T02 and PR = P02/P01 at the impeller exit with parasitic work, eta_p,
%   losses, residuals, Deq, W2W1. Without a root these are NaN.
%   out.inlet, out.throat, out.blade, out.package (exit of the design), out.scan.
%   SI units, angles from MERIDIONAL, negative against rotation (his angles are
%   from tangent: his sin(beta) is cos(beta), his cot(beta2) is -tan(beta2)).
%
% SCOPE. Open impeller, full blades, axial inflow; anything else is an error.
% Perfect gas with the constants of the design. No parameter is fitted.
% Nothing here has been compared with a measurement.
p = inputParser;
p.addParameter('Choking', true);
p.addParameter('Losses', true);                  % false: all coefficients zero, the isentropic limit (tests)
p.addParameter('CmRange', [0.2 0.85]);           % searched range of Cm2/U2
p.addParameter('Verbose', false);
p.parse(varargin{:});  o = p.Results;

g = inletSide(design);
g.choking = logical(o.Choking);  g.losses = logical(o.Losses);
out.inlet = g.inlet;  out.throat = g.throat;  out.blade = g.blade;  out.choking = g.choking;
out.package = packageExit(design);
nm = {'entropy', 'actual'};
for k = 1:2
    if g.throat.ratio > 1
        [out.(nm{k}), out.scan.(nm{k})] = closeExit(g, nm{k}, o.CmRange*g.U2);
        if out.(nm{k}).root, s = 'root'; else, s = 'no root'; end
    else
        out.(nm{k}) = emptyExit();  out.scan.(nm{k}) = zeros(0, 2);  s = 'not evaluated';
    end
    f.exitClosure.(nm{k}) = s;
end
if g.throat.ratio > 1, f.throatScreen = 'pass'; else, f.throatScreen = 'fail'; end
f.chokingLossZero = g.throat.ratio >= 1.1;                          % (5-32): X <= 0
ok = g.throat.ratio > 1;
f.readingsAgree   = answer(ok, strcmp(f.exitClosure.entropy, f.exitClosure.actual));
f.inducerStall    = answer(ok, g.throat.W1s_Wth >= 1.75);           % (5-29)
f.bladeStall      = answer(out.entropy.root, out.entropy.Deq > 2);  % (4-41), p. 67
f.evidence        = evidence(design, g);
out.flags = f;
out.assumptions = assumptionList();
if o.Verbose, show(out); end
end

% ======================================================================
% Everything that does not depend on the exit state
% ======================================================================
function g = inletSide(d)
need = {'cfg', 'gas', 'duty', 'inlet', 'outer', 'coeff', 'geom', 'throat', 'checks', 'tipTransition'};
for i = 1:numel(need)
    if ~isfield(d, need{i}) || isempty(d.(need{i})), error('impellerAnalysis: the design has no field ''%s''. Pass the result of meanlineSolve.', need{i}); end
end
c = d.cfg;  geo = d.geom;  le = d.checks.leadingEdge;  ms = d.checks.camber;  th = d.throat;  st = d.inlet.state;
if ~any(strcmpi(c.impellerType, {'unshrouded', 'open'}))
    error('impellerAnalysis: only open impellers. The seal leakage of covered impellers, (4-33) to (4-39), is not implemented.');
end
if st.Cu1 ~= 0, error('impellerAnalysis: only axial inflow (Cu1 = 0) has been verified.'); end
if th.capBinding, error('impellerAnalysis: the throat search of the design ended at its limit, so the throat is not known.'); end
g.gam = d.gas.gamma;  g.R = d.gas.R;  g.cp = d.gas.cp;  g.k = g.gam/(g.gam - 1);
g.m = c.m_dot;  g.T01 = c.T0_1;  g.P01 = c.P0_1;  g.r2 = c.r2;  g.om = d.duty.omega;  g.U2 = d.duty.U2;
g.Z = round(d.outer.ZI_round);  g.beta2 = d.outer.beta2;  g.b2 = geo.b2geo;  g.Ipar = d.coeff.I_par;
g.clearance = c.opts.corr.clearance;  g.e = pi*c.opts.corr.Ra;     % (5-8), his sine wave: Ra = 2A/pi, e = 2A = pi Ra
g.A2 = (2*pi*g.r2 - g.Z*geo.tB2/cos(g.beta2))*g.b2;                % exit area between the blades, normal to Cm
if ~(g.A2 > 0 && isfinite(g.A2)), error('impellerAnalysis: the exit area is not positive.'); end

% ---- inlet state between the leading edges: continuity on the net annulus
% of the generated blade, one-dimensional, uniform Cm1; (5-26) omitted
r = [d.inlet.r1h, d.inlet.r1m, d.inlet.r1s];  b = [le.station.beta_real];
g.U1 = g.om*r(2);  g.b1 = r(3) - r(1);
rho = @(C) g.P01/(g.R*g.T01)*(1 - C^2/(2*g.cp*g.T01))^(1/(g.gam - 1));
Cx  = sqrt(2*(g.gam - 1)/(g.gam + 1)*g.cp*g.T01);                  % sonic: largest flow per area
if rho(Cx)*Cx*le.metal.A_real <= g.m, error('impellerAnalysis: the inlet annulus between the blades does not pass the flow.'); end
g.Cm1 = fzero(@(C) rho(C)*C*le.metal.A_real/g.m - 1, [1e-3 Cx]);
g.T1 = g.T01 - g.Cm1^2/(2*g.cp);  g.rho1 = rho(g.Cm1);  g.p1 = g.rho1*g.R*g.T1;  a1 = sqrt(g.gam*g.R*g.T1);
W = hypot(g.Cm1, g.om*r);  g.W1 = W(2);  M = W/a1;  g.M1 = M(2);
g.T01r = g.T1 + g.W1^2/(2*g.cp);           g.p01r = g.p1*(g.T01r/g.T1)^g.k;
g.T02r = g.T01r + (g.U2^2 - g.U1^2)/(2*g.cp);  g.p02id = g.p01r*(g.T02r/g.T01r)^g.k;      % (5-23)

% ---- losses at the leading edge; weights 1:10:1 on the coefficients, p. 82
t  = geo.thick_hub(1) + (r - r(1))/g.b1*(geo.thick_shr(1) - geo.thick_hub(1));
wt = @(v) (v(1) + 10*v(2) + v(3))/12;
g.w.shock     = wt(shockCoefficient(M, g.gam, g.k));
g.w.incidence = wt(0.8*(1 - g.Cm1./(W.*cos(b))).^2 + (g.Z*t./(2*pi*r.*cos(b))).^2);           % (5-27)

% ---- throat: contraction ratio with the leading-edge area of the generated blade
x  = le.metal.ALE_real/th.A_th;  Cr = max(min(sqrt(x), 1 - (x - 1)^2), 0);                     % (5-31)
As = g.m/(th.rho_star*th.a_star);  q = Cr*th.A_th/As;  Wth = NaN;
if q > 1
    T = @(V) (g.cp*g.T01 + 0.5*th.u_rms^2 - 0.5*V^2)/g.cp;                                     % rothalpy, axial inflow
    Wth = fzero(@(V) g.P01/(g.R*g.T01)*(T(V)/g.T01)^(1/(g.gam - 1))*V*Cr*th.A_th/g.m - 1, [1e-6*th.a_star, th.a_star]);
end
g.Wth = Wth;  s = W(3)/Wth;
g.w.diffusion = max(0.8*(1 - Wth/g.W1)^2 - g.w.incidence, 0);                                  % (5-28)
if s >= 1.75, g.w.diffusion = max(g.w.diffusion, ((W(3) - 1.75*Wth)/g.W1)^2 - g.w.incidence); end   % (5-30)
X = 11 - 10*q;  g.chi = (X > 0)*0.5*(0.05*X + X^7);                                            % (5-32)

% ---- lengths and hydraulic diameter
g.LB = ms.LB;  g.L = sum(hypot(diff(ms.z), diff(ms.r)));           % camber and MERIDIONAL length of the same mean streamline
ow = th.A_th/(g.Z*g.b1);  w2 = 2*pi*g.r2*cos(g.beta2)/g.Z - geo.tB2;
g.dH = 0.5*(2*ow*g.b1/(ow + g.b1) + 2*w2*g.b2/(w2 + g.b2));        % (5-7), mean of throat and tip, p. 83
g.sigma = slipFactor(g.beta2, g.Z, d.inlet.r1m/g.r2);

% ---- area ratio of the tip blockage (4-13): suction-surface angle at the throat, mean stream surface
bth = throatAngle(geo, th, (r(2) - r(1))/g.b1);
A1  = g.m/(g.rho1*g.Cm1);  AR = g.A2*cos(g.beta2)/(A1*cos(bth));
g.diffTerm = (0.3 + (g.b2/g.LB)^2)*AR^2*g.b2/(g.rho1*g.LB);        % times rho2 in (4-12)

g.inlet  = struct('Cm1', g.Cm1, 'Cm1_sizing', st.Cm1, 'A1', A1, 'T1', g.T1, 'P1', g.p1, 'rho1', g.rho1, 'r', r, 'beta', b, 'W1', W, 'M1_rel', M, ...
                  'incidence', b + atan(g.om*r/g.Cm1), 'T01_rel', g.T01r, 'P01_rel', g.p01r, 'T02_rel', g.T02r, 'P02_rel_ideal', g.p02id);
g.throat = struct('A_th', th.A_th, 'r_rms', th.r_rms, 'x', x, 'Cr', Cr, 'Astar', As, 'ratio', q, 'X', X, 'Wth', Wth, 'W1s_Wth', s, 'beta_suction', bth);
g.blade  = struct('Z', g.Z, 'beta2', g.beta2, 'A2', g.A2, 'b2', g.b2, 'LB', g.LB, 'L', g.L, 'dH', g.dH, 'AR', AR, 'sigma', g.sigma, 'clearance', g.clearance, 'roughness', g.e);
end

function w = shockCoefficient(M, gam, k)
% Normal shock where M > 1, p. 82; total pressure loss over pt' - p ahead of it.
w = zeros(size(M));
for i = find(M > 1)
    m2 = M(i)^2;  rr = (gam + 1)*m2/((gam - 1)*m2 + 2);  pr = 1 + 2*gam/(gam + 1)*(m2 - 1);
    q = (1 + (gam - 1)/2*m2)^k;  w(i) = (1 - rr^k*pr^(-1/(gam - 1)))*q/(q - 1);
end
end

function s = slipFactor(beta2, Z, epsr)
% (4-7), (4-9), (4-10), p. 55-56, radial exit. b in degrees from tangent.
b = 90 - abs(beta2)*180/pi;  s = 1 - sqrt(sin(b*pi/180))/Z^0.7;
star = sin((19 + 0.2*b)*pi/180);  lim = (s - star)/(1 - star);
if epsr > lim, s = s*(1 - ((epsr - lim)/(1 - lim))^sqrt(b/10)); end
end

function b = throatAngle(geo, th, fm)
% Angle of the suction surface where the throat line meets it, linear between the layers. The throat line runs from the
% leading edge of one blade to the suction side of the next, so the end further along the blade is the suction side.
NL = th.Nlayers;  sf = bladeSurface(geo, 'Nlayers', NL, 'ExportDir', '', 'Verbose', false);  z = geo.zeta(:);  n = numel(z);  a = zeros(1, NL);
for i = 1:NL
    S = sf.suct_xyz(:,:,i);  D = [S(2,:) - S(1,:); S(3:n,:) - S(1:n-2,:); S(n,:) - S(n-1,:)]./([z(2) - z(1); z(3:n) - z(1:n-2); z(n) - z(n-1)]*ones(1, 3));
    q = max(th.tg.zetaP(i), th.tg.zetaQ(i));  X = interp1(z, S, q);  V = interp1(z, D, q);  er = X(1:2)/hypot(X(1), X(2));
    a(i) = atan((V(1:2)*[-er(2); er(1)])/hypot(V(1:2)*er(:), V(3)));
end
b = interp1(linspace(0, 1, NL), a, fm);
end

% ======================================================================
% Exit state
% ======================================================================
function s = exitState(g, reading, Cm2)
% State that follows from one Cm2. Substitution in lambda, rho2 and T2. s.ok is
% false where the formulas have no meaning (loss above the available pressure).
lam = 1.15;  T2 = g.T02r - 0.5*(0.55*g.U2)^2/g.cp;  rho2 = 0.8*g.p02id/(g.R*g.T02r);  s.ok = false;  s.mass = NaN;
for it = 1:300
    IB  = g.sigma*(1 + lam*Cm2/g.U2*tan(g.beta2));                                             % (4-5), CU1 = 0
    Cu2 = IB*g.U2;  WU2 = g.U2 - Cu2;  W2 = hypot(Cm2, WU2);
    [w, e] = exitLosses(g, Cm2, Cu2, WU2, W2, lam, IB, rho2, T2);
    sw = sum(struct2array_(w))*g.losses;  L = (1 - g.p1/g.p01r)*sw;
    if strcmp(reading, 'entropy'), y = 1 - L; else, y = 1/(1 + L); end                         % (5-24), (5-25)
    if ~(y > 0), return; end
    p02r = g.p02id*y;  T2n = g.T02r - W2^2/(2*g.cp);
    if ~(T2n > 0), return; end
    p2 = p02r*(T2n/g.T02r)^g.k;  rn = p2/(g.R*T2n);
    B2 = w.friction*(g.p01r - g.p1)/(p02r - p2)*sqrt(g.W1*g.dH/(W2*g.b2)) + g.diffTerm*rn + g.clearance/(2*g.b2);   % (4-12)
    if ~(B2 < 1), return; end
    ln = 1/(1 - B2);  r = max(abs([rn/rho2, T2n/T2, ln/lam] - 1));  rho2 = rn;  T2 = T2n;  lam = ln;
    if r < 1e-14, break; end
end
if r > 1e-10, error('impellerAnalysis: the exit state at Cm2 = %.3f m/s did not converge (%.1e).', Cm2, r); end
s = struct('ok', true, 'mass', rho2*Cm2*g.A2/g.m, 'Cm2', Cm2, 'Cu2', Cu2, 'W2', W2, 'WU2', WU2, 'T2', T2, 'P2', p2, 'rho2', rho2, 'lambda', lam, 'B2', B2, ...
           'I_B', IB, 'sumw', sw, 'L', L, 'retained', y, 'dsR', -log(y), 'w', w, 'e', e, 'passes', it);
end

function [w, e] = exitLosses(g, Cm2, Cu2, WU2, W2, lam, IB, rho2, T2)
% Coefficients on pt1' - p1 at the inlet mean radius, in the order of p. 81-82.
w.shock = g.w.shock;  w.incidence = g.w.incidence;  w.diffusion = g.w.diffusion;  w.choking = g.choking*g.chi;
Wb = sqrt((max(g.W1, g.Wth)^2 + W2^2)/2);                                                      % (5-33), both lines
Re = 0.5*(g.rho1 + rho2)*Wb*g.dH/viscosity(0.5*(g.T1 + T2));
e.cf = pipeFriction(Re, g.e/g.dH);  e.Re = Re;
w.friction = 4*e.cf*(Wb/g.W1)^2*g.LB/g.dH;
e.dW = 2*pi*2*g.r2*g.U2*IB/(g.Z*g.LB);  w.bladeLoading = (e.dW/g.W1)^2/24;                     % (4-42), (5-34)
w.hubToShroud = ((pi/2)/g.L*0.5*(g.b1 + g.b2)*0.5*(g.W1 + W2)/g.W1)^2/6;                       % (5-35), axial inlet, radial exit
w.distortion  = ((lam - 1)*Cm2/g.W1)^2;                                                        % (5-36)
Wmax = 0.5*(g.W1 + W2 + e.dW);  e.Deq = Wmax/W2;                                               % (4-41)
Wsep = W2*max(e.Deq/2, 1);  Cmix = Cm2*g.A2/(2*pi*g.r2*g.b2);                                  % (5-37), (5-38)
w.wakeMixing  = ((sqrt(max(Wsep^2 - WU2^2, 0)) - Cmix)/g.W1)^2;                                % (5-39)
rm = 0.5*(g.U1 + g.U2)/g.om;  dp = g.m*g.r2*Cu2/(g.Z*rm*0.5*(g.b1 + g.b2)*g.L);                % (4-18)
Ucl = 0.816*sqrt(2*dp/rho2);  mcl = rho2*g.Z*g.clearance*g.L*Ucl;                              % (4-17), (4-19)
w.clearance   = 2*mcl*dp/(g.m*g.rho1*g.W1^2);                                                  % (5-40)
Wstar = sqrt(2*(g.gam - 1)/(g.gam + 1)*g.cp*(g.T01r + ((0.5*(g.U1 + g.U2))^2 - g.U1^2)/(2*g.cp)));   % sonic velocity at mid passage, p. 84
w.supercritical = 0.4*(max(g.M1 - g.M1*Wstar/Wmax, 0)*Wmax/g.W1)^2;                            % (5-41), (5-42)
e.I_leakage = mcl*Ucl/(2*g.U2*g.m);                                                            % (4-40)
e.I_recirculation = (e.Deq > 2)*max((e.Deq/2 - 1)*(WU2/Cm2 - 2*abs(tan(g.beta2))), 0);         % (4-43)
end

function v = struct2array_(s), v = cell2mat(struct2cell(s)); end

function mu = viscosity(T), mu = 1.716e-5*((273.15 + 110.4)/(T + 110.4))*(T/273.15)^1.5; end   % as in vanelessDiffuser.m

function cf = pipeFriction(Re, ed)
% (5-1) to (5-6), p. 74-75. ed: peak-to-valley roughness over hydraulic diameter.
cl = 16/Re;
if Re <= 2000, cf = cl; return; end
x = 8;
for i = 1:50, xn = -2*log10(2.51*x/Re);  if abs(xn - x) < 1e-15*x, break; end, x = xn; end     % (5-2), x = 1/sqrt(4 cf)
cf = 1/(4*x^2);  Ree = (Re - 2000)*ed;                                                         % (5-4)
if Ree >= 60, cf = cf + (1/(4*(2*log10(ed/3.71))^2) - cf)*(1 - 60/Ree); end                    % (5-3), (5-5)
if Re < 4000, cf = cl + (cf - cl)*(Re/2000 - 1); end                                           % (5-6)
end

function [r, tab] = closeExit(g, reading, range)
% Mass flow over Cm2: a scan, the peak, and the root below the peak (subsonic branch).
n = 61;  c = linspace(range(1), range(2), n);  m = NaN(1, n);
for i = 1:n, s = exitState(g, reading, c(i));  m(i) = s.mass; end
[mp, i] = max(m);  tab = [c(:), m(:)];
if ~(mp > 0) || i == 1 || i == n || isnan(m(i+1)), error('impellerAnalysis: the exit mass flow has no peak inside CmRange = [%g %g] m/s. Widen it.', range); end
f = @(x) -getfield(exitState(g, reading, x), 'mass');
cp = fminbnd(f, c(i-1), c(i+1), optimset('TolX', 1e-7));  mp2 = -f(cp);
if mp2 < mp, cp = c(i);  mp2 = mp; end
r = emptyExit();  r.peak = struct('massRatio', mp2, 'Cm2', cp);
if mp2 < 1, return; end
j = find(c < cp & m < 1, 1, 'last');
if isempty(j), error('impellerAnalysis: the root lies below CmRange. Lower its first value.'); end
s = exitState(g, reading, fzero(@(x) 1 + f(x), [c(j), cp]));
r.root = true;  q = {'Cm2', 'Cu2', 'W2', 'T2', 'P2', 'rho2', 'lambda', 'B2', 'I_B', 'dsR'};
for i = 1:numel(q), r.(q{i}) = s.(q{i}); end
r.I = s.I_B + g.Ipar;  r.Deq = s.e.Deq;  r.W2W1 = s.W2/g.W1;  r.sumOfCoefficients = s.sumw;  r.retained = s.retained;
r.I_leakage = s.e.I_leakage;  r.I_recirculation = s.e.I_recirculation;  r.Re = s.e.Re;  r.cf = s.e.cf;

% outside the blades: parasitic work as enthalpy at the static pressure of the passage, p. 80-81 and (5-43)
C2 = hypot(s.Cm2, s.Cu2);  r.T02 = g.T01 + r.I*g.U2^2/g.cp;  r.P02 = s.P2*(r.T02/(r.T02 - C2^2/(2*g.cp)))^g.k;
r.PR = r.P02/g.P01;  pts = 100/(g.k*log(r.T02/g.T01));  r.eta_p = pts/100*log(r.PR);
w = s.w;  nm = fieldnames(w);  v = struct2array_(w)*g.losses;
r.losses = struct('name', {nm}, 'coefficient', v, 'dsR', s.dsR*v/max(s.sumw, realmin), 'points', s.dsR*v/max(s.sumw, realmin)*pts);

% conservation, from the end states alone
r.residual.mass     = s.rho2*s.Cm2*g.A2/g.m - 1;
r.residual.rothalpy = (g.cp*s.T2 + s.W2^2/2 - g.U2^2/2)/(g.cp*g.T1 + g.W1^2/2 - g.U1^2/2) - 1;
r.residual.euler    = (g.cp*s.T2 + C2^2/2 - g.cp*g.T01)/(g.U2*s.Cu2) - 1;
r.residual.entropy  = g.k*log(s.T2/g.T01) - log(s.P2/g.P01) - s.dsR;
end

function r = emptyExit()
q = {'Cm2', 'Cu2', 'W2', 'T2', 'P2', 'rho2', 'lambda', 'B2', 'I_B', 'I', 'T02', 'P02', 'PR', 'eta_p', 'dsR', 'Deq', 'W2W1', 'sumOfCoefficients', 'retained', 'I_leakage', 'I_recirculation', 'Re', 'cf'};
r.root = false;  r.peak = struct('massRatio', NaN, 'Cm2', NaN);
for i = 1:numel(q), r.(q{i}) = NaN; end
r.losses = struct('name', {{}}, 'coefficient', [], 'dsR', [], 'points', []);
r.residual = struct('mass', NaN, 'rothalpy', NaN, 'euler', NaN, 'entropy', NaN);
end

% ======================================================================
% What the design itself says, evidence range, assumptions, print
% ======================================================================
function r = packageExit(d)
t = d.tipTransition;  k = d.gas.gamma/(d.gas.gamma - 1);  x = d.outer;
r = struct('source', 'design: work correlation (6-2), eta_I (6-9), size terms, D5', 'lambda', x.lambda, 'Cm2', x.Cm2, 'Cu2', x.Cu2, 'W2', x.W2, 'I_B', d.coeff.I_B, 'I', d.coeff.I, ...
           'P02', t.P02, 'T02', t.T02, 'PR', t.P02/d.cfg.P0_1, 'eta_p', log(t.P02/d.cfg.P0_1)/(k*log(t.T02/d.cfg.T0_1)));
end

function e = evidence(d, g)
PR = d.stage.PR_stage;  e.phi = d.coeff.phi;  e.phiInside = e.phi >= 0.009 && e.phi <= 0.16;  e.PR_stage_design = PR;
if PR <= 3.5, e.pressureRatio = 'within detailed validation (about 3.5)';
elseif PR <= 4.2, e.pressureRatio = 'above detailed validation (about 3.5), within application (about 4.2)';
else, e.pressureRatio = 'above every pressure ratio he reports (about 4.2)'; end
e.M1s_rel = g.inlet.M1_rel(3);  e.machNumber = 'no limit stated by the source';  e.machine = 'industrial compressors; no statement on size';  e.source = 'Aungier (2000), p. 70';
end

function a = assumptionList()
L = {'omitted',        '(5-26), (3-19)', '82, 41', 'INLET CURVATURE CORRECTION NOT APPLIED. Cm1 is the same at hub, mean and shroud. Acts on shock, incidence and stall ratio.'; ...
     'interpretation', '(5-25)',         '80, 30', 'Discharge state of the pressure correction: ideal, so the entropy rise is preserved (primary). As printed, actual state (sensitivity).'; ...
     'interpretation', '(5-27)',         '82',     'Inlet velocities are those between the leading edges. Not stated by the source for impellers (docs/15).'; ...
     'interpretation', '(5-27)',         '82',     'Incidence uses the velocities ahead of the normal shock. The order shock, incidence is his; the velocities are not named.'; ...
     'interpretation', '(5-31)',         '83',     'Contraction ratio with the leading-edge area of the generated blade, integrated over the span.'; ...
     'interpretation', '(5-28)',         '82',     'Throat velocity from mass and rothalpy at the rms radius of the throat.'; ...
     'interpretation', '(5-41)',         '84',     'Midpassage sonic velocity at the mean of U1 and U2.'; ...
     'interpretation', '(5-8)',          '75',     'Peak-to-valley roughness e = pi Ra, from his sine wave.'; ...
     'approximation',  '(6-8)',          '114',    'Parasitic work from the preliminary correlation. Windage (4-20) to (4-32) needs the gap behind the disk, which is not design data.'; ...
     'approximation',  '(5-35)',         '83',     'Mean stream surface axial at the inlet and radial at the exit, as the contours are generated.'; ...
     'approximation',  'gas',            '',       'Perfect gas with constant properties. The source allows real gases.'; ...
     'evidence',       'range',          '70',     'Validated as a set on industrial compressors. Not compared with a measurement here.'};
a = struct('kind', L(:,1), 'equation', L(:,2), 'page', L(:,3), 'text', L(:,4));
end

function show(o)
f = o.flags;  d = 180/pi;
fprintf('\nIMPELLER ANALYSIS, fixed blade, Aungier (2000). Optional; the design itself is unchanged.\n');
fprintf('  throat screen   %s: contracted area over need %.5f%s\n', upper(f.throatScreen), o.throat.ratio, pick(f.chokingLossZero, ', no choking loss', ''));
fprintf('  exit closure    entropy preserved (primary) %s, actual state (sensitivity) %s%s\n', upper(f.exitClosure.entropy), upper(f.exitClosure.actual), pick(strcmp(f.readingsAgree, 'no'), '   THE ANSWER DEPENDS ON THE READING OF (5-25)', ''));
fprintf('  stall           inducer %s (W1s/Wth %.3f, limit 1.75); blade %s (D_eq %.3f, limit 2)\n', f.inducerStall, o.throat.W1s_Wth, f.bladeStall, o.entropy.Deq);
fprintf('  evidence        flow coefficient %.4f %s; stage pressure ratio %.3f %s; shroud Mach number %.3f, %s\n', f.evidence.phi, pick(f.evidence.phiInside, 'inside', 'OUTSIDE'), f.evidence.PR_stage_design, f.evidence.pressureRatio, f.evidence.M1s_rel, f.evidence.machNumber);
fprintf('  inlet           Cm1 %.2f m/s, incidence hub/mean/shroud %+.2f/%+.2f/%+.2f deg; choking loss %s\n', o.inlet.Cm1, o.inlet.incidence*d, pick(o.choking, 'included', 'LEFT OUT (diagnostic)'));
fprintf('  %-34s %8s %8s %8s %8s %8s %8s %8s %8s\n', 'impeller exit', 'lambda', 'Cm2', 'Cu2', 'I', 'PR', 'eta_p', 'losses', 'peak m');
row = @(n, r, a, b) fprintf('  %-34s %8.4f %8.2f %8.2f %8.4f %8.4f %8.4f %8s %8s\n', n, r.lambda, r.Cm2, r.Cu2, r.I, r.PR, r.eta_p, a, b);
row('package, for comparison', o.package, '', '');
lo = @(r) pick(r.root, sprintf('%.3f', sum(r.losses.points)), '');
row('entropy preserved (primary)', o.entropy, lo(o.entropy), sprintf('%.5f', o.entropy.peak.massRatio));
row('actual state (sensitivity)', o.actual, lo(o.actual), sprintf('%.5f', o.actual.peak.massRatio));
if o.entropy.root
    L = o.entropy.losses;  fprintf('  losses, points of impeller eta_p:');
    for i = 1:numel(L.name), fprintf(' %s %.3f%s', L.name{i}, L.points(i), pick(i < numel(L.name), ',', '')); end, fprintf('\n');
end
fprintf('  assumptions:\n');
for i = 1:numel(o.assumptions), a = o.assumptions(i);  fprintf('    %-15s%-16s%s\n', a.kind, a.equation, a.text); end
end

function s = answer(known, c)
if ~known, s = 'not evaluated'; elseif c, s = 'yes'; else, s = 'no'; end
end

function s = pick(c, a, b), if c, s = a; else, s = b; end, end
