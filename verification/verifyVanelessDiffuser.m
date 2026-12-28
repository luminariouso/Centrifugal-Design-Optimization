function verifyVanelessDiffuser(outFile)
% VERIFYVANELESSDIFFUSER  vanelessDiffuser.m against Johnston & Dean (1966),
% J. Eng. Power 88(1):49-60.
%
%   verifyVanelessDiffuser()            print
%   verifyVanelessDiffuser('out.txt')   write to a file
%
% PART A, code verification. Their one-dimensional friction equations (13)
%   and (14), p. 52, are for incompressible flow. Our march is
%   compressible, so the two must agree as the Mach number goes to zero.
%   The equations are integrated here with the same friction law,
%   Cf = k*(1.8e5/Re)^0.2, at the same Reynolds number.
%     dG/dR  = -(ri/b)*cf*G*sqrt(G^2*Li^2 + 1)
%     (Li^2+1)/2 * dCp/dR = (G^2*Li^2 + 1)/R^3 - (ri/b)*cf*sqrt(G^2*Li^2+1)/R^2
%   for constant width. G = r*Cu/(ri*Cui), Li = Cui/Cmi, R = r/ri.
%   Loss coefficient xi = 1 - Cp - (C/Ci)^2.
% PART B, comparison with experiment. Their test stage (Fig 10, p. 57):
%   ri = 8.88 in, b = 0.555 in, parallel walls to R = 1.8, air at standard
%   conditions, Ci about 250 ft/s, Re about 7.5e4 (p. 58). Swirl Li from
%   Fig 12 (p. 58) and the loss coefficients from the total-pressure
%   traverses in Fig 14 (p. 59), which the authors call their most reliable
%   measurements. Both were read by eye: about +-0.1 in Li, +-0.01 in xi.
%   The axis of Fig 14 is in doubt: its theory curves lie 0.10 to 0.11 above
%   the paper's own equations (jd_fig14_check.py). Both readings are given:
%   as printed, and shifted down by one axis division (0.1). The second one
%   agrees with the authors' statement that cf slightly below 0.005 fits.
%
% Units SI. Uses only the public interface of vanelessDiffuser.

here = fileparts(mfilename('fullpath'));  addpath(fileparts(here));
fid = 1;  if nargin > 0, fid = fopen(outFile, 'w'); end
g = 1.4;  Rg = 287;  cp = 1005;
ri = 8.88*0.0254;  b = 0.555*0.0254;  Ro = 1.8;
Tatm = 288;  patm = 101325;

fprintf(fid, 'PART A  low-Mach limit against Johnston & Dean eqs (13), (14); swirl 2.1, k = 0.010, Re = 7.5e4\n');
fprintf(fid, '%8s %12s %12s %12s %12s\n', 'Mach', 'Cp code', 'Cp J&D', 'xi code', 'xi J&D');
for M = [0.4 0.22 0.1 0.05]
    [Cp, xi, Re] = march(M*sqrt(g*Rg*Tatm), 2.1, 0.010, 7.5e4);
    [CpJ, xiJ] = jd(2.1, 0.010, Re);
    fprintf(fid, '%8.2f %12.5f %12.5f %12.5f %12.5f\n', M, Cp, CpJ, xi, xiJ);
end

fprintf(fid, '\nPART B  measured total-pressure loss of the test stage, R = 1 to 1.8\n');
phi  = [0.158 0.252 0.388 0.463];                 % flow factor of the traverses, Fig 14
Li   = [6.35  3.45  2.10  1.72];                  % Fig 12 mean curve
xiM  = [0.412 0.317 0.232 0.249];                 % Fig 14, filled squares
ks   = [0.0025 0.0050 0.0056 0.0075 0.0100 0.0250];
fprintf(fid, '%8s %7s %9s |', 'flow', 'swirl', 'measured');  fprintf(fid, ' k=%.4f', ks);  fprintf(fid, ' | k (cf) as printed | k (cf) shifted 0.1\n');
for q = 1:numel(phi)
    fprintf(fid, '%8.3f %7.2f %9.3f |', phi(q), Li(q), xiM(q));
    for k = ks, [~, x] = march(76.2, Li(q), k, 7.5e4);  fprintf(fid, ' %8.3f', x); end
    kf = fzero(@(k) lossErr(k, Li(q), xiM(q)), [1e-4 0.05]);
    ks_ = fzero(@(k) lossErr(k, Li(q), xiM(q) - 0.1), [1e-4 0.05]);
    fprintf(fid, ' | %.4f (%.4f) | %.4f (%.4f)\n', kf, kf*(1.8e5/7.5e4)^0.2, ks_, ks_*(1.8e5/7.5e4)^0.2);
end
if fid > 1, fclose(fid); end

    function e = lossErr(k, L, target)
        [~, x_] = march(76.2, L, k, 7.5e4);  e = x_ - target;
    end
    function [Cp, xi, Re] = march(C, L, k, ReWanted)
        % viscosity scaled so that Re = rho*C*b/mu has the wanted value
        T = Tatm;  p = patm;  a = atan(L);  T0 = T + C^2/(2*cp);  P0 = p*(T0/T)^(g/(g-1));
        mu = p/(Rg*T)*C*b/ReWanted;
        muRef = mu*(T + 110.4)/(273.15 + 110.4)*(273.15/T)^1.5;
        o = struct('C2', C, 'alpha2', a, 'T2', T, 'P2', p, 'T02', T0, 'P02', P0, 'b2', b);
        d = vanelessDiffuser(o, ri, T, p, 'b2', b, 'r3_r2', 1.10, 'b3_b2', 1, 'b5_b3', 1, 'r5_r2', Ro, ...
                             'k', k, 'muRef', muRef, 'ExportDir', '');
        q0 = 0.5*p/(Rg*T)*C^2;  p5 = d.p(end);  M5 = d.M(end);
        Cp = (p5 - p)/q0;  xi = (P0 - p5*(1 + (g-1)/2*M5^2)^(g/(g-1)))/q0;  Re = ReWanted;
    end
    function [Cp, xi] = jd(L, k, Re)
        n = 4000;  h = (Ro - 1)/n;  y = [1; 0];  R = 1;
        f = @(R, y) rhs(R, y, L, k, Re);
        for i = 1:n
            k1 = f(R, y);  k2 = f(R+h/2, y+h/2*k1);  k3 = f(R+h/2, y+h/2*k2);  k4 = f(R+h, y+h*k3);
            y = y + h/6*(k1 + 2*k2 + 2*k3 + k4);  R = R + h;
        end
        Cp = y(2);  xi = 1 - Cp - (y(1)^2*L^2 + 1)/(R^2*(L^2 + 1));
    end
    function dy = rhs(R, y, L, k, Re)
        s = sqrt(y(1)^2*L^2 + 1);  cr = s/(R*sqrt(L^2 + 1));       % C/Ci
        cf = k*(1.8e5/(Re*cr))^0.2;  A = cf*ri/b;
        dy = [-A*y(1)*s;  2/(L^2 + 1)*(s^2/R^3 - A*s/R^2)];
    end
end
