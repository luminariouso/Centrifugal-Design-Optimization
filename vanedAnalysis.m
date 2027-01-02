function v = vanedAnalysis(in, g, gas, varargin)
% VANEDANALYSIS  Optional: performance of a FIXED vaned diffuser after
% Aungier (2000), section 5.5, p. 88-95, equations (5-62) to (5-88).
%
%   v = vanedAnalysis(in, g, gas)
%   v = vanedAnalysis(in, g, gas, 'Choking', false)      diagnostic, without (5-32)
%   v = vanedAnalysis(in, g, gas, 'Losses', false)       all coefficients zero (tests)
%
% OPT-IN. No function of the sizing package calls it. vanedDiffuser.m sizes
% vanes and rates them with the blockage correlation of his chapter 9. He
% calls that correlation superseded by the performance analysis of his
% chapter 5 (p. 174). This file is that analysis.
%
% INPUT
%   in   state on the full annulus at r3, as the vaneless gap hands it over:
%        m [kg/s], T0 [K], p0 [Pa], rCu = r3 Cu3 [m^2/s]
%   g    geometry, nothing is sized here:
%        r3, b3, r4, b4       radii and passage widths [m]
%        Z                    number of vanes
%        beta3, beta4         vane angles at the edges
%        betaMid              vane angle at half the camber length
%        LB                   camber length [m], (9-1)
%        t3, t4               vane thickness at the edges [m], normal to the vane
%        throat               throat width h_th [m], measured on the vane (exitGeometry.m)
%        roughness            peak-to-valley height e [m], (5-8)
%   gas  struct with gamma, R, cp
% ANGLES from the TANGENT in this file, as in the book and in vanedDiffuser.m.
%
% MODEL [P] printed, [I] interpretation, each listed in v.assumptions
%   inlet      mass through the area between the vanes, p. 90 and 177       [I]
%   choke      Cr = sqrt(A3 sin(beta3)/Ath), A* = m/(rho* C*)    (5-62)     [P]
%   stall      K + K0 = 0.39                            (5-63) to (5-66)    [P]
%   losses     friction (5-67) to (5-69), incidence (5-70) to (5-73),
%              choking (5-32), blockage from B4 (5-74) to (5-80),
%              wake mixing (5-81) to (5-83)
%   pressure   pt4 = pt3 - (pt3 - p3) sum(w)                     (5-84)     [P]
%   angle      deviation (5-85) to (5-88)
%   closure    rho4 Cm4 A4 = m                                    p. 95     [P]
%
% TWO PLACES WHERE THE PRINT CANNOT BE USED AS IT STANDS
%   1. Section 5.5 never prints how the blockage B4 of (5-79) becomes a loss.
%      Here it is the abrupt-expansion loss of the impeller, (5-36), with the
%      meridional velocity: w = ((lambda - 1) Cm4/C3)^2, lambda = 1/(1 - B4).
%      'Blockage', 'total' uses C4 instead, 'none' leaves the loss out. Both
%      are controls; docs/23 compares all three with 18 measured diffusers.
%   2. (5-85) prints 0.02 twice. Howell's rule, which he cites, has
%      0.1/50 = 0.002 (Saravanamuttoo et al. (5.29)). With 0.02 the deviation
%      would exceed the camber. 0.002 is used.
%
% WAKE MIXING IS CHARGED HERE. (5-82) mixes the flow from the area between the
% vanes to the full annulus 2 pi r4 b4. What follows takes v.out (total state,
% mass flow, angular momentum) and must not mix it a second time.
%
% OUTPUT v.status: 'complete' | 'inlet choked' | 'throat choked' | 'no exit state'
%   v.inlet     state between the vanes at r3, flow angle alpha, incidence
%   v.throat    area, contraction ratio, Cr Ath/A*, velocity
%   v.exit      state between the vanes at r4; v.out  total state and rCu for
%               the next component
%   v.loss      names, coefficients on (pt3 - p3)
%   v.cp, v.omega, v.stall, v.twoTheta, v.L, v.B4, v.deviation, v.residual
%   Without an exit state these are NaN. SI units, angles in rad.
%
% RANGE. He qualified the model "for the thin-vaned, parallel-walled diffuser
% type, only" (p. 89). Nothing here is fitted.

p = inputParser;
p.addParameter('Choking', true);
p.addParameter('Losses', true);
p.addParameter('Blockage', 'meridional');
p.parse(varargin{:});  o = p.Results;
if ~any(strcmpi(o.Blockage, {'meridional', 'total', 'none'})), error('vanedAnalysis: Blockage must be ''meridional'', ''total'' or ''none''.'); end
need = {'r3', 'b3', 'r4', 'b4', 'Z', 'beta3', 'beta4', 'betaMid', 'LB', 't3', 't4', 'throat', 'roughness'};
for i = 1:numel(need), if ~isfield(g, need{i}), error('vanedAnalysis: the geometry has no field ''%s''.', need{i}); end, end

k = gas.gamma/(gas.gamma - 1);  deg = pi/180;
s3 = sin(g.beta3);  s4 = sin(g.beta4);
w3 = 2*pi*g.r3*s3/g.Z;  w4 = 2*pi*g.r4*s4/g.Z;                      % passage widths, p. 93
A3 = g.b3*(2*pi*g.r3 - g.Z*g.t3/s3);                                % areas between the vanes
A4 = g.b4*(2*pi*g.r4 - g.Z*g.t4/s4);
Ath = g.Z*g.throat*g.b3;
v = emptyResult();
v.area = struct('A3', A3, 'Ath', Ath, 'A4', A4, 'annulus3', 2*pi*g.r3*g.b3, 'annulus4', 2*pi*g.r4*g.b4);
v.assumptions = assumptionList();
v.choking = logical(o.Choking);  v.blockageForm = lower(o.Blockage);
v.twoTheta = 2*atan(((w4 - g.t4)*g.b4/g.b3 - w3 + g.t3)/(2*g.LB))/deg;                         % (5-74) [deg]

% ---- leading edge: total state, mass flow and angular momentum are given, p. 90
try
    in3 = flowState('total', gas, in.m, in.T0, in.p0, A3, in.rCu/g.r3);
catch
    v.status = 'inlet choked';  return
end
a3 = atan2(in3.Cm, in3.Cu);  q3 = in.p0 - in3.p;
v.inlet = in3;  v.inlet.alpha = a3;  v.incidence = g.beta3 - a3;

% ---- throat and choke, (5-62)
Cr = sqrt(A3*s3/Ath);
Ts = 2*in.T0/(gas.gamma + 1);  rs = in.p0/(gas.R*in.T0)*(2/(gas.gamma + 1))^(1/(gas.gamma - 1));  cs = sqrt(gas.gamma*gas.R*Ts);
Astar = in.m/(rs*cs);  ratio = Cr*Ath/Astar;
v.throat = struct('area', Ath, 'width', g.throat, 'Cr', Cr, 'Astar', Astar, 'ratio', ratio, 'C', NaN);
if ~(ratio > 1), v.status = 'throat choked';  return, end
rho = @(C) in.p0/(gas.R*in.T0)*(1 - C^2/(2*gas.cp*in.T0))^(1/(gas.gamma - 1));
Cth = fzero(@(C) rho(C)*C*Cr*Ath/in.m - 1, [1e-6*cs, cs*(1 + 1e-9)]);
v.throat.C = Cth;
X = max(0, 11 - 10*ratio);                                                                     % (5-32)

% ---- stall, (5-63) to (5-66)
sth = Ath/A3;
if sth >= 1, error('vanedAnalysis: the throat is wider than the inlet area. Check the geometry.'); end
ath = asin(sth);  M2s = in3.M^2*s3^2;
v.stall.K  = g.r3/g.throat*(cos(a3)/cos(ath) - 1);                                             % (5-64)
v.stall.K0 = M2s*cos(g.beta3)/(1 - M2s);                                                       % (5-65)
c = cos(ath)*(1 + (0.39 - v.stall.K0)*g.throat/g.r3);                                          % (5-66) solved for alpha3
if c < 1, v.stall.alpha = acos(c); else, v.stall.alpha = 0; end                                % 0: no stall angle exists
v.stall.sum = v.stall.K + v.stall.K0;  v.stall.stalled = v.stall.sum > 0.39;
v.stall.incidenceMargin = a3 - v.stall.alpha;

% ---- incidence, (5-70) to (5-73)
Cs = in3.Cm/sqrt(s3*sth);                                                                      % C3*, (5-70)
w.incidenceMinimum = 0.8*((Cs - Cth)/in3.C)^2 + (g.Z*g.t3/(2*pi*g.r3))^2;                      % (5-71)
if v.stall.alpha > 0 && in3.C > in3.Cm/sin(v.stall.alpha)
    CS = in3.Cm/sin(v.stall.alpha);
    w.incidence = 0.8*(((in3.C/CS)^2 - 1)*Cth^2/in3.C^2 + (CS - Cs)^2/CS^2);                   % (5-73)
else
    w.incidence = 0.8*((in3.C - Cs)/in3.C)^2;                                                  % (5-72)
end
w.choking = o.Choking*0.5*(0.05*X + X^7);

% ---- deviation, (5-85) to (5-88), in degrees
th = (g.beta4 - g.beta3)/deg;
if abs(th) > 1e-9, ac = (2 - (g.betaMid - g.beta3)/(g.beta4 - g.beta3))/3; else, ac = 0.5; end
sig = g.Z*(g.r4 - g.r3)/(2*pi*g.r3*sin(g.betaMid));                                            % (5-86)
dst = th*(0.92*ac^2 + 0.002*(90 - g.beta4/deg))/(sqrt(sig) - 0.002*th);                        % (5-85), see header
ddi = exp(((1.5 - g.beta3/deg/60)^2 - 3.3)*sig);                                               % (5-87)
a4 = g.beta4 - dst*deg - ddi*(g.beta3 - a3);                                                   % (5-88)
v.deviation = struct('reference', dst*deg, 'slope', ddi, 'total', g.beta4 - a4, 'solidity', sig, 'a_c', ac);

% ---- discharge: one unknown, Cm4. Root on the side of the low velocities.
dH = 0.5*(hydraulic(g.throat, g.b3) + hydraulic(w4 - g.t4, g.b4));                             % (5-7), p. 92
Ct = max(1, v.twoTheta/11);                                                                    % (5-78)
on = logical(o.Losses);
n = 80;  x = linspace(0.02, 1.6, n)*in3.Cm;  f = NaN(1, n);
for i = 1:n, e = exitState(x(i));  f(i) = e.mass; end
j = find(f(1:n-1) < 1 & f(2:n) >= 1, 1);
if isempty(j), v.status = 'no exit state';  return, end
Cm4 = fzero(@(x) getfield(exitState(x), 'mass') - 1, [x(j), x(j+1)]);
e = exitState(Cm4);
v.status = 'complete';
v.exit = struct('T', e.T, 'p', e.p, 'rho', e.rho, 'C', e.C, 'Cm', Cm4, 'Cu', e.Cu, 'M', e.C/sqrt(gas.gamma*gas.R*e.T), 'p0', e.p0, 'alpha', a4);
v.out  = struct('m', in.m, 'T0', in.T0, 'p0', e.p0, 'rCu', g.r4*e.Cu);
nm = fieldnames(e.w);  cf = cell2mat(struct2cell(e.w));
v.loss = struct('name', {nm}, 'coefficient', on*cf);
v.L = e.L;  v.B4 = e.B4;  v.cf = e.cf;  v.Re = e.Re;  v.dH = dH;
v.cp = (e.p - in3.p)/q3;  v.omega = (in.p0 - e.p0)/q3;
v.torque = in.m*(in.rCu - g.r4*e.Cu);                                                          % on the vanes [N m]
v.residual = struct('mass', e.rho*Cm4*A4/in.m - 1, 'energy', (gas.cp*e.T + e.C^2/2)/(gas.cp*in.T0) - 1, ...
                    'losses', v.omega - sum(v.loss.coefficient));

    function s = exitState(Cm)
        Cu = Cm/tan(a4);  C = hypot(Cm, Cu);  T = in.T0 - C^2/(2*gas.cp);  r = in3.rho;
        q = w;
        for it = 1:200
            Cb = sqrt((max(in3.C, Cth)^2 + C^2)/2);                                            % as (5-33)
            Re = 0.5*(in3.rho + r)*Cb*dH/viscosity(0.5*(in3.T + T));  cfp = pipeFriction(Re, g.roughness/dH);
            bl = min(5.142*cfp*g.LB/dH, 1);                                                    % (5-68), (5-69)
            q.friction = 4*cfp*(Cb/in3.C)^2*g.LB/dH/bl^0.25;                                   % (5-67)
            dC = 2*pi*(g.r3*in3.Cu - g.r4*Cu)/(g.Z*g.LB);  L = dC/(in3.C - C);                 % (5-76), (5-75)
            CL = max(1, 3*L);                                                                  % (5-78)
            CR = 0.5*(in3.Cm*s4/(Cm*s3) + 1);                                                  % (5-80)
            K1 = 0.2*(1 - 1/(CL*Ct));  K2 = v.twoTheta/(125*Ct)*(1 - v.twoTheta/(22*Ct));
            B = min(max((K1 + K2*(CR^2 - 1))*g.LB/w4, 0), 0.95);  lam = 1/(1 - B);             % (5-79)
            switch lower(o.Blockage)
                case 'meridional', q.blockage = ((lam - 1)*Cm/in3.C)^2;                        % as (5-36)
                case 'total',      q.blockage = ((lam - 1)*C/in3.C)^2;
                otherwise,         q.blockage = 0;
            end
            Csep = max(in3.C/(1 + 2*Ct), C);                                                   % (5-81)
            q.wakeMixing = ((sqrt(max(Csep^2 - Cu^2, 0)) - A4*Cm/(2*pi*g.r4*g.b4))/in3.C)^2;   % (5-82), (5-83)
            p0 = in.p0 - q3*on*sum(cell2mat(struct2cell(q)));                                  % (5-84)
            ps = p0*(T/in.T0)^k;  rn = ps/(gas.R*T);  done = abs(rn/r - 1) < 1e-14;  r = rn;
            if ~(p0 > 0), r = NaN;  break; end                                                 % losses beyond the total pressure: no state
            if done, break; end
        end
        s = struct('mass', r*Cm*A4/in.m, 'Cu', Cu, 'C', C, 'T', T, 'p', ps, 'p0', p0, 'rho', r, 'L', L, 'B4', B, 'cf', cfp, 'Re', Re, 'w', q);
    end
end

% ======================================================================
function d = hydraulic(o, b), d = 2*o*b/(o + b); end                                           % (5-7)

function mu = viscosity(T), mu = 1.716e-5*((273.15 + 110.4)/(T + 110.4))*(T/273.15)^1.5; end   % as in vanelessDiffuser.m

function cf = pipeFriction(Re, ed)
% (5-1) to (5-6), p. 74-75. The same formulas as in impellerAnalysis.m.
cl = 16/Re;
if Re <= 2000, cf = cl; return; end
x = 8;
for i = 1:50, xn = -2*log10(2.51*x/Re);  if abs(xn - x) < 1e-15*x, break; end, x = xn; end     % (5-2)
cf = 1/(4*x^2);  Ree = (Re - 2000)*ed;                                                         % (5-4)
if Ree >= 60, cf = cf + (1/(4*(2*log10(ed/3.71))^2) - cf)*(1 - 60/Ree); end                    % (5-3), (5-5)
if Re < 4000, cf = cl + (cf - cl)*(Re/2000 - 1); end                                           % (5-6)
end

function v = emptyResult()
st = struct('T', NaN, 'p', NaN, 'rho', NaN, 'C', NaN, 'Cm', NaN, 'Cu', NaN, 'M', NaN, 'p0', NaN, 'alpha', NaN);
v = struct('status', '', 'inlet', st, 'throat', [], 'exit', st, 'out', struct('m', NaN, 'T0', NaN, 'p0', NaN, 'rCu', NaN), ...
           'incidence', NaN, 'twoTheta', NaN, 'L', NaN, 'B4', NaN, 'cf', NaN, 'Re', NaN, 'dH', NaN, 'cp', NaN, 'omega', NaN, 'torque', NaN);
v.loss = struct('name', {{}}, 'coefficient', []);  v.residual = struct('mass', NaN, 'energy', NaN, 'losses', NaN);
v.stall = struct('K', NaN, 'K0', NaN, 'sum', NaN, 'alpha', NaN, 'stalled', false, 'incidenceMargin', NaN);  v.deviation = [];
end

function a = assumptionList()
L = {'interpretation', '(5-62), (5-64)', '90, 177', 'A3 is the area between the vanes, metal included, because he defines the incidence of a vaned diffuser there.'; ...
     'interpretation', '(5-71), (5-73)', '92',      'Throat velocity from the mass flow through the contracted throat, as in the impeller analysis.'; ...
     'interpretation', '(5-67)',         '92, 83',  'Mean velocity: mean square of the larger of inlet and throat velocity and of the discharge velocity, as (5-33).'; ...
     'interpretation', '(5-79)',         '93, 84',  'Blockage loss as abrupt expansion, (5-36). Section 5.5 announces this coefficient but does not print it.'; ...
     'interpretation', '(5-71), (5-72)', '92',      'Incidence loss is the sum of the minimum loss and the off-design loss.'; ...
     'misprint',       '(5-85)',         '94',      '0.002 in place of the printed 0.02, twice. Howell''s rule has 0.1/50.'; ...
     'evidence',       'range',          '89',      'Qualified by the source for thin vanes between parallel walls only.'};
a = struct('kind', L(:,1), 'equation', L(:,2), 'page', L(:,3), 'text', L(:,4));
end
