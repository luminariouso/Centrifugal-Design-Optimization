function t = vanedDiffuserTable(varargin)
% VANEDDIFFUSERTABLE  Two rating methods against 18 MEASURED vaned diffusers.
%
%   t = vanedDiffuserTable();               prints the comparison
%   t = vanedDiffuserTable('Quiet', true);
%
% DATA. Aungier (2000), Table 9-1, p. 172: radius ratio R, area ratio AR,
% discharge blockage B4, LB/W3, 2 theta_c, loading L and measured pressure
% recovery cp. VD-1 to VD-16 are from Yoshinaga et al. (1980), J. Fluids Eng.
% 102, 486-493; VD-17 and VD-18 from Aungier (1988a), nearly incompressible.
% He quotes a test uncertainty of 0.03 in cp (Fig. 9-6, p. 175).
%
% WHAT THE TABLE DOES NOT GIVE, and how it is filled
%   M3          follows from AR, B4 and cp, because he computed B4 from the
%               measured cp "assuming isentropic flow and perfect guidance"
%               (p. 171). All sixteen give 0.500, which confirms the reading.
%   beta3,beta4 follow from L, AR and R with the INCOMPRESSIBLE form of (9-5),
%               (9-6). The compressible form has no regular solution.
%   Z           follows from LB/W3 with the camber line (9-22). Not rounded.
%   size, passage width, vane thickness, roughness, incidence: unknown.
%               Assumed below, and varied to show what they are worth.
%
% METHODS
%   chapter 9   blockage correlation (9-9) to (9-16), as vanedDiffuser.m uses it
%   section 5.5 the loss system in vanedAnalysis.m
% The correlation was made from these data, so its agreement checks the
% programming and is no independent validation. Section 5.5 was made from
% stage tests and has no such tie to the table.

p = inputParser;
p.addParameter('Quiet', false);
p.addParameter('r3', 0.15);              % [m] assumed
p.addParameter('width', 0.08);           % b3/r3, assumed
p.addParameter('thickness', 0.01);       % tMax/r3, assumed; half of it at the nose
p.addParameter('incidence_deg', 0);      % assumed, between the vanes
p.addParameter('roughness', 5e-6);       % [m] assumed
p.addParameter('Blockage', 'meridional');
p.parse(varargin{:});  o = p.Results;

%        R     AR    B4     LB/W3 2thc   L      cp
T = [1.350 1.54 0.0722 6.05  5.11 0.1455 0.56
     1.350 1.77 0.1752 5.43  8.11 0.2483 0.58
     1.350 1.92 0.1832 6.15  8.56 0.2745 0.64
     1.350 1.89 0.2665 3.88 13.09 0.4070 0.53
     1.350 1.89 0.1592 4.79 10.62 0.3297 0.65
     1.350 1.89 0.1909 5.70  8.93 0.2770 0.62
     1.350 2.07 0.1993 5.48 11.15 0.3271 0.68
     1.350 2.17 0.3483 4.31 15.46 0.4394 0.55
     1.350 2.17 0.3119 5.14 13.00 0.3684 0.60
     1.420 2.05 0.2630 6.14  9.77 0.2562 0.61
     1.420 2.18 0.2897 5.16 13.05 0.3326 0.63
     1.350 1.79 0.1658 5.12  8.82 0.2710 0.60
     1.450 1.89 0.2099 7.03  7.24 0.1777 0.60
     1.450 2.17 0.2953 6.43 10.40 0.2503 0.62
     1.600 2.19 0.3101 8.88  7.67 0.1427 0.61
     1.600 2.40 0.3628 8.43  9.49 0.1774 0.62
     1.442 2.70 0.3918 7.17 13.50 0.3258 0.63
     1.395 2.50 0.3518 6.41 13.35 0.3565 0.62];
n = size(T, 1);  gas = gasProperties('air');  deg = pi/180;  q = NaN(n, 1);
t = struct('data', T, 'M3', q, 'twoTheta', q, 'beta3', q, 'beta4', q, 'Z', q, 'D', q, 'B4_chapter9', q, 'cp_chapter9', q, 'cp_section55', q, 'omega_section55', q, 'B4_section55', q, 'loss', NaN(n, 6));
for i = 1:n
    R = T(i,1);  AR = T(i,2);  B = T(i,3);  LW = T(i,4);  L = T(i,6);  cp = T(i,7);
    t.twoTheta(i) = 2*atan((AR - 1)/(2*LW))/deg;                                               % (9-3)
    f = @(M) recovery(M, AR*(1 - B)) - cp;
    if f(0.02) < 0, t.M3(i) = fzero(f, [0.02 0.95]); else, t.M3(i) = 0; end                    % incompressible tests
    M = max(t.M3(i), 0.1*(i > 16));

    % ---- chapter 9
    [~, pr] = recovery(M, AR);  D = (pr + 1)^2/4;  CL = max(1, 3*L);  Ct = max(1, T(i,5)/11);  th = T(i,5);      % (9-7), (9-10), (9-15), (9-16)
    K1 = 0.005 + (1 - 1/(CL*Ct))/5;  K2 = th*(1 - th/(22*Ct))/(125*Ct);                        % (9-13), (9-14)
    t.D(i) = D;  t.B4_chapter9(i) = (K1 + K2*(D - 1))*LW/AR;                                   % (9-9)
    t.cp_chapter9(i) = recovery(M, AR*(1 - t.B4_chapter9(i)));

    % ---- vane angles from L, incompressible
    h = @(b) (cot(b) - cot(asin(AR*sin(b)/R)))/(LW*(1 - 1/AR)) - L;
    bs = linspace(10*deg, asin(0.9999*R/AR), 400);  v = arrayfun(h, bs);  j = find(v(1:end-1).*v(2:end) < 0, 1);
    b3 = fzero(h, [bs(j), bs(j+1)]);  b4 = asin(AR*sin(b3)/R);  t.beta3(i) = b3/deg;  t.beta4(i) = b4/deg;

    % ---- section 5.5 on that vane
    s = struct('r2', o.r3/1.1, 'b2', o.width*o.r3, 'r3', o.r3, 'b3', o.width*o.r3, 'r4', R*o.r3, 'b4', o.width*o.r3, 'Z', 20, 'beta3', b3, 'beta4', b4, ...
               'tLE', o.thickness*o.r3/2, 'tMax', o.thickness*o.r3, 'Rch', o.width*o.r3, 'b5', o.width*o.r3, 'rows', struct([]), 'roughness', o.roughness);
    g = exitGeometry([], 'Fixed', s);  s.Z = LW*2*pi*o.r3*sin(b3)/g.vane.LB;  t.Z(i) = s.Z;
    g = exitGeometry([], 'Fixed', s);
    T0 = 330;  p0 = 1.5e5;  Ts = T0/(1 + 0.2*M^2);  ps = p0*(Ts/T0)^3.5;  C = M*sqrt(gas.gamma*gas.R*Ts);  a = b3 - o.incidence_deg*deg;
    in = struct('m', ps/(gas.R*Ts)*C*sin(a)*s.b3*(2*pi*s.r3 - s.Z*s.tLE/sin(b3)), 'T0', T0, 'p0', p0, 'rCu', s.r3*C*cos(a));
    x = vanedAnalysis(in, g.vane, gas, 'Blockage', o.Blockage);
    t.cp_section55(i) = x.cp;  t.omega_section55(i) = x.omega;  t.B4_section55(i) = x.B4;  t.loss(i,:) = x.loss.coefficient';  t.lossNames = x.loss.name;
end
t.cp = T(:,7);
if ~o.Quiet
    fprintf('\n18 measured vaned diffusers, Aungier (2000) Table 9-1. cp measured, by the chapter 9 correlation and by section 5.5\n');
    fprintf('  diffuser   M3     beta3  beta4    Z       D      B4 table  ch. 9     cp meas  ch. 9    diff     5.5     diff\n');
    for i = 1:n
        fprintf('  VD-%-6d %5.3f  %5.2f  %5.2f  %5.2f   %5.3f   %6.4f   %6.4f     %4.2f    %5.3f   %+6.3f   %5.3f   %+6.3f\n', i, t.M3(i), t.beta3(i), t.beta4(i), t.Z(i), t.D(i), T(i,3), ...
                t.B4_chapter9(i), T(i,7), t.cp_chapter9(i), t.cp_chapter9(i) - T(i,7), t.cp_section55(i), t.cp_section55(i) - T(i,7));
    end
    in = T(:,6) <= 1/3 & T(:,5) <= 11;
    sumUp('chapter 9, all', t.cp_chapter9 - t.cp);  sumUp('section 5.5, all', t.cp_section55 - t.cp);
    sumUp('section 5.5, inside L <= 1/3 and 2 theta_c <= 11', t.cp_section55(in) - t.cp(in));  sumUp('section 5.5, outside', t.cp_section55(~in) - t.cp(~in));
end
end

function [cp, PR] = recovery(M, A)
% Isentropic flow through the area ratio A along the vane: recovery, and PR of (9-7).
g = 1.4;  t3 = 1/(1 + (g - 1)/2*M^2);  e = 1 - t3;                  % velocity head at 3 over cp T0
if M < 1e-6, x = 1/A;  cp = 1 - x^2;  PR = A;  return, end
f = @(x) ((1 - e*x^2)/t3)^(1/(g - 1))*x*A - 1;
x = fzero(f, [1e-3, 1]);  p3 = t3^3.5;  p4 = (1 - e*x^2)^3.5;
cp = (p4 - p3)/(1 - p3);  PR = sqrt((1 - p3)/(1 - p4));
end

function sumUp(name, d)
fprintf('  %-52s mean %+.3f  rms %.3f  largest %.3f  within 0.03: %d of %d\n', name, mean(d), sqrt(mean(d.^2)), max(abs(d)), sum(abs(d) <= 0.0300001), numel(d));
end
