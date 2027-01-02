function c = cascadeAnalysis(in, row, gas)
% CASCADEANALYSIS  Optional: performance of a FIXED axial vane row after
% Aungier (2000), section 5.2, p. 76-78, equations (5-9) to (5-21).
%
%   c = cascadeAnalysis(in, row, gas)
%
% He prints this section for inlet guide vanes and describes it as "basic
% axial flow compressor methods transformed into the more general meridional
% stream surface" (p. 76). Here the vanes stand in an axial annulus and take
% the swirl out ahead of the combustor. deswirlCascade.m SIZES such a row for
% one inlet angle; this function rates a given row at any inlet angle.
%
% INPUT
%   in   m [kg/s], T0 [K], p0 [Pa], rCu [m^2/s] ahead of the row
%   row  rMean, hIn, hOut [m], Z, chord [m], bladeIn, bladeOut, bladeMid
%   gas  gamma, R, cp
% ANGLES from the AXIAL direction here (his kappa), positive with the swirl.
%
% MODEL
%   camber, stagger, solidity                (5-13);  point of maximum camber (5-14)
%   deviation, Howell                        (5-15), 0.002 for the printed 0.02, see vanedAnalysis.m
%   incidence of minimum loss and of stall   (5-17) to (5-19)
%   equivalent diffusion factor, Lieblein    (5-20)
%   loss coefficient on (pt - p) at inlet    (5-21)
%   discharge from mass conservation         p. 78
% As he does, (5-20) and (5-21) take the density as constant across the row.
%
% NOT COVERED. Metal blockage of the vanes: the sizing gives them no
% thickness. The chord Reynolds number is reported and not corrected for;
% the cascade data behind (5-17) to (5-21) were taken at higher values than
% those of vanes of a few millimetres chord.
%
% OUTPUT c.status: 'complete' | 'inlet choked' | 'outlet choked'
%   c.inlet, c.exit, c.out (for the next component), c.incidence, c.optimum,
%   c.stallIncidence, c.chokeIncidence, c.X (1 at stall), c.Deq, c.omega,
%   c.deviation, c.solidity, c.Re, c.residual. SI units, rad.

deg = pi/180;  nan = struct('T', NaN, 'p', NaN, 'rho', NaN, 'C', NaN, 'Cm', NaN, 'Cu', NaN, 'M', NaN, 'p0', NaN, 'alpha', NaN);
c = struct('status', '', 'inlet', nan, 'exit', nan, 'out', struct('m', NaN, 'T0', NaN, 'p0', NaN, 'rCu', NaN), 'incidence', NaN, 'optimum', NaN, ...
           'stallIncidence', NaN, 'chokeIncidence', NaN, 'X', NaN, 'Deq', NaN, 'omega', NaN, 'cp', NaN, 'deviation', NaN, 'solidity', NaN, 'Re', NaN, ...
           'torque', NaN, 'residual', struct('mass', NaN, 'energy', NaN));
Ain = 2*pi*row.rMean*row.hIn;  Aout = 2*pi*row.rMean*row.hOut;
try
    a = flowState('total', gas, in.m, in.T0, in.p0, Ain, in.rCu/row.rMean);
catch
    c.status = 'inlet choked';  return
end
c.inlet = a;  c.inlet.alpha = atan2(a.Cu, a.Cm);

% ---- geometry, in degrees as printed
k1 = row.bladeIn/deg;  k2 = row.bladeOut/deg;  km = row.bladeMid/deg;  K = sign(k1 - k2);
if K == 0, error('cascadeAnalysis: the row has no camber.'); end
k1 = K*k1;  k2 = K*k2;  km = K*km;                                  % (5-9) to (5-12): positive camber
th = k1 - k2;  gm = (k1 + km + k2)/3;                               % (5-13)
sg = row.Z*row.chord/(2*pi*row.rMean);
ac = (2 - abs(km - k2)/th)/3;                                       % (5-14)
if ~(sqrt(sg) > 0.002*th), error('cascadeAnalysis: the solidity is too low for (5-15).'); end
d  = th*(0.92*ac^2 + 0.002*k2)/(sqrt(sg) - 0.002*th);               % (5-15)
i  = K*c.inlet.alpha/deg - k1;                                      % (5-20)
is = (3.6 + th/3.42)*sqrt(sg) + gm - k1;                            % (5-17)
ip = is + 4*ac^2*(10 + 0.36*th);                                    % (5-18)
in_ = is - 2*ac*(9 - 0.06*th);                                      % (5-19)
if i >= is, X = (i - is)/(ip - is); else, X = (is - i)/(is - in_); end
ca = cos((k1 + i)*deg);  cb = cos((k2 + d)*deg);  cs = cos((k1 + is)*deg);
G  = (tan((k1 + i)*deg) - Aout*tan((k2 + d)*deg)/Ain)/sg;           % (5-20), equal radii
De = (1.12 + 0.61*G*ca^2)*Aout*cb/(Ain*ca);
om = 0.018*sg*(1 + X^3)/cb*(Ain*cs/(Aout*cb))^2*De^2;               % (5-21)

p0 = in.p0 - om*(in.p0 - a.p);
try
    b = flowState('angle', gas, in.m, in.T0, p0, Aout, K*(k2 + d)*deg);
catch
    c.status = 'outlet choked';  return
end
c.status = 'complete';
c.exit = b;  c.exit.alpha = K*(k2 + d)*deg;
c.out = struct('m', in.m, 'T0', in.T0, 'p0', p0, 'rCu', row.rMean*b.Cu);
c.incidence = i*deg;  c.optimum = is*deg;  c.stallIncidence = ip*deg;  c.chokeIncidence = in_*deg;  c.X = X*sign(i - is + (i == is));
c.Deq = De;  c.omega = om;  c.cp = (b.p - a.p)/(in.p0 - a.p);  c.deviation = d*deg;  c.solidity = sg;
c.Re = a.rho*a.C*row.chord/(1.716e-5*((273.15 + 110.4)/(a.T + 110.4))*(a.T/273.15)^1.5);
c.torque = in.m*(in.rCu - c.out.rCu);
c.residual = struct('mass', b.rho*b.Cm*Aout/in.m - 1, 'energy', (gas.cp*b.T + b.C^2/2)/(gas.cp*in.T0) - 1);
end
