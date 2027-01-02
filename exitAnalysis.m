function x = exitAnalysis(tip, g, gas, varargin)
% EXITANALYSIS  Optional: performance of a FIXED radial-to-axial exit system,
% from the impeller tip to the combustor inlet. Nothing is sized here.
%
%   x = exitAnalysis(tip, g, gas)
%
%   tip  state handed over by the impeller on the full annulus 2 pi r2 b2:
%        m [kg/s], T0 [K], p0 [Pa], rCu [m^2/s], and T01, P01 for the ratios
%   g    geometry from exitGeometry.m
%   gas  gas struct of the design
%
% CHAIN (station, component, model)
%   2  -> 3    vaneless gap       vanelessDiffuser.m, as in exitSystem.m
%   3  -> 4    radial vanes       vanedAnalysis.m, Aungier 5.5
%   4  -> 4b   vaneless annulus   vanelessDiffuser.m, only if the bend starts later
%   4b -> 5    90 degree bend     radialAxialBend.m, Aungier 5.4 without (5-48) to (5-55)
%   5  -> 6    axial vane rows    cascadeAnalysis.m, Aungier 5.2
%
% INTERFACES. Every component receives mass flow, total temperature, total
% pressure and angular momentum r Cu, and finds its own velocities and static
% state from continuity on its own area. This is Aungier's rule: these data
% behind one component are the starting data of the next (p. 102, also p. 90).
% Mixing is charged once: behind the impeller in (5-36) and (5-39), behind the
% radial vanes in (5-82) and (5-83). No component mixes again at its inlet.
%
% OPTIONS  'Friction' (k of the wall friction, default 0.010), 'Steps' (400),
%          'Choking' (true), 'Blockage' (see vanedAnalysis.m)
%
% OUTPUT
%   x.status     'complete', or the first component that failed and why. Then
%                no later station and no pressure ratio is given.
%   x.station    struct array, one entry per station: name, r, b, area, T, p,
%                T0, p0, rho, C, Cm, Cu, M, alpha (from meridional), residuals
%                of mass and energy. "between vanes" stands on the net area.
%   x.component  struct array: name, omega and cp on (p0 - p) at its inlet,
%                share of the total-pressure loss, torque, angular-momentum
%                residual
%   x.PR, x.PRts, x.M6, x.swirl6, x.cpTotal, x.checks
% ANGLES in the station table from the MERIDIONAL direction. SI units.

p = inputParser;
p.addParameter('Friction', 0.010);
p.addParameter('Steps', 400);
p.addParameter('Choking', true);
p.addParameter('Blockage', 'meridional');
p.parse(varargin{:});  o = p.Results;

x = struct('status', '', 'message', '', 'PR', NaN, 'PRts', NaN, 'M6', NaN, 'swirl6', NaN, 'cpTotal', NaN, 'omegaTotal', NaN, 'vanes', [], 'rows', []);
S = [];  K = [];  f = tip;  f.cp = gas.cp;                                          % f: what travels from component to component
march = @(a, r, rb, re, b, br, aC) vanelessDiffuser(a, r, tip.T01, tip.P01, 'alphaC2h', aC, 'b2', b, 'r3_r2', rb/r, 'b3_b2', br, 'r5_r2', re/r, ...
        'b5_b3', 1, 'k', o.Friction, 'Nstep', o.Steps, 'muRef', gas.muRef, 'TRef', gas.TRef, 'Cs', gas.Cs, 'gamma', gas.gamma, 'R', gas.R, 'cp', gas.cp, 'ExportDir', '');
v = g.vane;  b = g.bend;

% ---- 2: impeller tip
[a, ok] = annulus(gas, f, g.r2, g.b2);
if ~ok, x = stop(x, S, K, 'tip: meridional choke', '');  return, end
S = add(S, '2 impeller tip', g.r2, g.b2, 1, a, f);

% ---- 2 -> 3: vaneless gap
try
    d = march(vaneless(a, f), g.r2, g.gap.rBlend, g.gap.r3, g.b2, g.gap.b3/g.b2, g.gap.alphaC2h);
catch e
    x = stop(x, S, K, 'gap: failed', e.message);  return
end
if d.choked, x = stop(x, S, K, 'gap: incomplete', '');  return, end
n = f;  n.p0 = d.P05;  n.rCu = g.gap.r3*d.C5*sin(d.alpha5);
[q, ok] = annulus(gas, n, g.gap.r3, g.gap.b3);
if ~ok, x = stop(x, S, K, 'vane inlet: meridional choke', '');  return, end
K = comp(K, 'vaneless gap', a, q, f, n, wallTorque(f.m, d.r, d.r.*d.Cf.*d.C.*d.Ctheta./(d.b.*d.Cm.*sin(d.alphaC))));
S = add(S, '3 vane inlet', g.gap.r3, g.gap.b3, 1, q, n);  f = n;  a = q;

% ---- 3 -> 4: radial vanes
w = vanedAnalysis(f, v, gas, 'Choking', o.Choking, 'Blockage', o.Blockage);  x.vanes = w;
if ~isnan(w.inlet.C), S = add(S, '3 between vanes', v.r3, v.b3, w.area.A3/w.area.annulus3, w.inlet, f); end
if ~strcmp(w.status, 'complete'), x = stop(x, S, K, ['vanes: ' w.status], '');  return, end
n = f;  n.p0 = w.out.p0;  n.rCu = w.out.rCu;
S = add(S, '4 between vanes', v.r4, v.b4, w.area.A4/w.area.annulus4, w.exit, n);
[q, ok] = annulus(gas, n, v.r4, v.b4);
if ~ok, x = stop(x, S, K, 'vane exit: meridional choke', '');  return, end
K = comp(K, 'radial vanes', a, q, f, n, w.torque);
S = add(S, '4 vane exit', v.r4, v.b4, 1, q, n);  f = n;  a = q;

% ---- 4 -> 4b: vaneless annulus up to the bend
if b.rIn > v.r4*(1 + 1e-6)
    try
        d = march(vaneless(a, f), v.r4, 0.5*(v.r4 + b.rIn), b.rIn, v.b4, 1, pi/2);
    catch e
        x = stop(x, S, K, 'annulus: failed', e.message);  return
    end
    if d.choked, x = stop(x, S, K, 'annulus: incomplete', '');  return, end
    n = f;  n.p0 = d.P05;  n.rCu = b.rIn*d.C5*sin(d.alpha5);
    [q, ok] = annulus(gas, n, b.rIn, b.bIn);
    if ~ok, x = stop(x, S, K, 'bend inlet: meridional choke', '');  return, end
    K = comp(K, 'vaneless annulus', a, q, f, n, wallTorque(f.m, d.r, d.r.*d.Cf.*d.C.*d.Ctheta./(d.b.*d.Cm.*sin(d.alphaC))));
    S = add(S, '4b bend inlet', b.rIn, b.bIn, 1, q, n);  f = n;  a = q;
end

% ---- 4b -> 5: bend
try
    d = radialAxialBend(struct('T0', f.T0, 'p0', f.p0, 'Cu', f.rCu/b.rIn), b.rIn, b.zHub - b.bIn/2, b.bIn, b.bOut, b.Rch, f.m, gas, struct('Nstep', o.Steps, 'k', o.Friction));
catch e
    x = stop(x, S, K, 'bend: failed', e.message);  return
end
n = f;  n.p0 = d.exit.p0;  n.rCu = d.rMeanExit*d.exit.Cu;  h = d.hist;
K = comp(K, '90 degree bend', a, d.exit, f, n, wallTorque(f.m, h.m, d.rM.*h.cf.*h.C.*h.Cu./(d.b.*h.Cm)));
q = d.exit;  q.alpha = atan2(q.Cu, q.Cm);
S = add(S, '5 axial annulus', d.rMeanExit, b.bOut, 1, q, n);  f = n;  a = q;  bendOK = d.areaCheckOK;

% ---- 5 -> 6: axial rows
for i = 1:numel(g.rows)
    c = cascadeAnalysis(f, g.rows(i), gas);
    if i == 1, x.rows = c; else, x.rows(i) = c; end
    if ~strcmp(c.status, 'complete'), x = stop(x, S, K, sprintf('axial row %d: %s', i, c.status), '');  return, end
    n = f;  n.p0 = c.out.p0;  n.rCu = c.out.rCu;
    K = comp(K, sprintf('axial row %d', i), a, c.exit, f, n, c.torque);
    if i == numel(g.rows), t = '6 combustor inlet'; else, t = sprintf('5.%d between rows', i); end
    S = add(S, t, g.rows(i).rMean, g.rows(i).hOut, 1, c.exit, n);  f = n;  a = c.exit;
end

x.status = 'complete';  x.station = S;  x.component = share(K);
x.PR = f.p0/tip.P01;  x.PRts = a.p/tip.P01;  x.M6 = a.M;  x.swirl6 = atan2(a.Cu, a.Cm);
x.cpTotal = (a.p - S(1).p)/(S(1).p0 - S(1).p);  x.omegaTotal = (S(1).p0 - f.p0)/(S(1).p0 - S(1).p);
x.checks = struct('combustorMach', x.M6 <= 0.25, 'combustorSwirl', abs(x.swirl6) <= 20*pi/180, 'vaneStall', ~w.stall.stalled, ...
                  'rowStall', isempty(x.rows) || all(abs([x.rows.X]) < 1), 'bendArea', bendOK);  % Casey and Robinson p. 17; (5-66); (5-21); (5-54)
end

% ======================================================================
function [a, ok] = annulus(gas, f, r, b)
% State on the full annulus from mass flow, total state and angular momentum.
ok = true;
try
    a = flowState('total', gas, f.m, f.T0, f.p0, 2*pi*r*b, f.rCu/r);  a.alpha = atan2(a.Cu, a.Cm);
catch
    ok = false;  a = [];
end
end

function s = vaneless(a, f)
s = struct('C2', a.C, 'alpha2', a.alpha, 'T2', a.T, 'P2', a.p, 'T02', f.T0, 'P02', f.p0);
end

function S = add(S, name, r, b, open, a, f)
% open: share of the annulus that is not metal. alpha always from the meridional direction.
A = 2*pi*r*b*open;
e = struct('name', name, 'r', r, 'b', b, 'area', A, 'T', a.T, 'p', a.p, 'T0', f.T0, 'p0', f.p0, 'rho', a.rho, 'C', a.C, 'Cm', a.Cm, 'Cu', a.Cu, ...
           'M', a.M, 'alpha', atan2(a.Cu, a.Cm), 'rCu', r*a.Cu, 'massResidual', a.rho*a.Cm*A/f.m - 1, 'energyResidual', (a.T + a.C^2/(2*f.cp))/f.T0 - 1);
if isempty(S), S = e; else, S(end+1) = e; end
end

function K = comp(K, name, a, q, f, n, torque)
% Coefficients on the velocity pressure at the inlet of the component. torque: taken out of the flow by walls or vanes.
e = struct('name', name, 'omega', (f.p0 - n.p0)/(f.p0 - a.p), 'cp', (q.p - a.p)/(f.p0 - a.p), 'dp0', f.p0 - n.p0, 'share', NaN, ...
           'torque', torque, 'momentumResidual', (f.m*(f.rCu - n.rCu) - torque)/(f.m*f.rCu), 'T0change', n.T0/f.T0 - 1);
if isempty(K), K = e; else, K(end+1) = e; end
end

function K = share(K)
s = sum([K.dp0]);
for i = 1:numel(K), K(i).share = K(i).dp0/s; end
end

function T = wallTorque(m, x, k)
% Integral of the wall shear on both walls, m d(r Cu)/dm = -m r cf C Cu/(b Cm), (5-45), over equal steps of x. It uses the
% velocities of the march but not its angular momentum, so it is a check of that march.
T = m*simpson(x, k);
end

function s = simpson(x, y)
% Composite Simpson rule for an even number of equal steps, else trapezoids.
n = numel(x) - 1;  h = (x(end) - x(1))/n;
if mod(n, 2) == 0, s = h/3*(y(1) + y(end) + 4*sum(y(2:2:n)) + 2*sum(y(3:2:n-1))); else, s = trapz(x, y); end
end

function x = stop(x, S, K, status, msg)
x.status = status;  x.message = msg;  x.station = S;
if ~isempty(K), K = share(K); end
x.component = K;
end
