function g = exitGeometry(design, varargin)
% EXITGEOMETRY  Optional: the GEOMETRY of a radial-to-axial exit system,
% and nothing else. Sizing happens here once. Performance is a separate step
% (exitAnalysis.m), so that several flow states can be rated on one geometry.
%
%   g = exitGeometry(design);                    sized for the primary exit state
%   g = exitGeometry(design, 'State', 'actual'); sized for the sensitivity state
%   g = exitGeometry(design, 'rmax', 0.0860);    with a bound on the gas-path radius [m]
%   g = exitGeometry(design, 'Fixed', s);        no sizing: a measured or chosen geometry
%
% SIZING is the existing exitSystem.m, unchanged, called once with the exit
% state of the fixed impeller (impellerAnalysis.m) and the transition
% 'massAngMom'. Its performance numbers are dropped. The wheel is not touched.
% Aungier (2000), p. 177, warns of this use: when a vaned diffuser is put
% behind a wheel made for a vaneless one "it may not be possible to obtain a
% good vaned diffuser design". Whether the wheel was sized for vanes stands in
% g.wheelSizedFor.
%
% FIXED GEOMETRY. s needs r2, b2, r3, b3, r4, b4, Z, beta3, beta4 (from the
% tangent), tLE, tMax, Rch, b5, and rows (struct array with Z, chord, bladeIn,
% bladeOut from axial, hIn, hOut). Optional: K3, K4 (1), rBend (r4), rBlend
% (middle of the gap), roughness. This is the way in for a measured diffuser.
%
% ADDED TO THE SIZING: what a fixed-geometry analysis needs and the sizing
% does not compute
%   throat     shortest distance between the nose of one vane and the facing
%              side of the vane ahead (Fig. 5-10, p. 91; p. 182 asks for the
%              constructed vane). The sizing estimates it as W3 - tLE.
%   betaMid    camber angle at half the camber length, for (5-86)
%   LB         camber length, (9-1), from the closed camber line (9-22)
%
% OUTPUT fields: r2 b2 | gap | vane | bend | rows | rOuter | criteria | fits
%   g.criteria lists every source criterion with value, limit and verdict.
%   No criterion is relaxed and none stops the function.
% Angles of the radial vanes from the TANGENT, of the axial rows from AXIAL.
% SI units, rad.

p = inputParser;
p.addParameter('State', 'entropy');
p.addParameter('rmax', NaN);
p.addParameter('Fixed', []);
p.addParameter('Impeller', []);
p.parse(varargin{:});  o = p.Results;

if ~isempty(o.Fixed)
    g = fixedGeometry(o.Fixed);  g.wheelSizedFor = 'not stated';
    g = finish(g, o.rmax, NaN);  return
end

c = design.cfg;
if ischar(o.State) && any(strcmpi(o.State, {'entropy', 'actual'}))
    a = o.Impeller;  if isempty(a), a = impellerAnalysis(design); end
    s = a.(lower(o.State));
    if ~s.root, error('exitGeometry:noState', 'exitGeometry: the %s reading has no exit state for this wheel, so there is nothing to size for.', lower(o.State)); end
    txt = sprintf('fixed impeller, %s reading of (5-25)', lower(o.State));
elseif ischar(o.State) && strcmpi(o.State, 'package')
    s = design.outer;  txt = 'exit state of the sizing package';
elseif isstruct(o.State)
    s = o.State;  txt = 'state given by the caller';
else
    error('exitGeometry: State must be ''entropy'', ''actual'', ''package'' or a struct.');
end
q = struct('Cm2', s.Cm2, 'Cu2', s.Cu2, 'T2', s.T2, 'P2', s.P2, 'rho2', s.rho2, 'T02', s.T02, 'P02', s.P02);
q.C2 = hypot(s.Cm2, s.Cu2);  q.alpha2 = atan2(s.Cu2, s.Cm2);

c.opts.compat.diffuserInlet = 'massAngMom';  c.opts.exit.axial = true;  c.opts.casing.rmax = o.rmax;
e = exitSystem(q, design.geom, c, round(design.outer.ZI_round));

g.source = ['exitSystem.m, sized once for: ' txt];
g.wheelSizedFor = lower(c.diffuserType);
g.r2 = c.r2;  g.b2 = design.geom.b2geo;  g.Zimpeller = round(design.outer.ZI_round);
g.gap = struct('r3', e.vd.r3, 'b3', e.b3, 'rBlend', 0.5*(c.r2 + e.vd.r3), 'alphaC2h', design.geom.alphaC2h);
g.vane = struct('r3', e.vd.r3, 'b3', e.b3, 'r4', e.vd.r4, 'b4', e.vd.b4, 'Z', e.Z_VD, 'beta3', e.vd.beta3, 'beta4', e.vd.beta4, ...
                'K3', c.opts.vaned.K3, 'K4', c.opts.vaned.K4, 'tLE', e.vd.tLE, 'tMax', e.vd.tMax, 'roughness', pi*c.opts.corr.Ra);
g.bend = struct('rIn', e.rBendIn, 'bIn', e.b3, 'bOut', e.b5, 'Rch', e.Rch, 'zHub', e.zHub);
for i = 1:numel(e.deswirl.rows)
    w = e.deswirl.rows(i);
    g.rows(i) = struct('rMean', e.deswirl.rMean, 'hIn', rowHeight(w.in, e, c.m_dot), 'hOut', rowHeight(w.exit, e, c.m_dot), 'Z', w.Z, 'chord', w.chord, ...
                       'bladeIn', w.bladeIn, 'bladeOut', w.bladeOut, 'bladeMid', (w.bladeIn + w.bladeOut)/2, 'stagger', w.stagger, 'axialLength', w.axialLength);
end
g.sizing = struct('L', e.vd.L, 'twoTheta', e.vd.twoTheta, 'AR', e.vd.AR, 'incidence', e.vd.i3, 'alpha3', e.vd.alpha3, 'feasible', e.vd.sizingFeasible, ...
                  'DF', [e.deswirl.rows.DF], 'throatRatio', e.vd.CrRatio, 'PR_dropped', e.PR_stage);
g = finish(g, o.rmax, max([e.deswirl.rows.DF]));
end

% ======================================================================
function h = rowHeight(s, e, m)
h = m/(s.rho*s.Cm*2*pi*e.deswirl.rMean);                            % annulus height from the state of the sizing
end

function g = fixedGeometry(s)
need = {'r2', 'b2', 'r3', 'b3', 'r4', 'b4', 'Z', 'beta3', 'beta4', 'tLE', 'tMax', 'Rch', 'b5', 'rows'};
for i = 1:numel(need), if ~isfield(s, need{i}), error('exitGeometry: the fixed geometry has no field ''%s''.', need{i}); end, end
get = @(f, d) pick(isfield(s, f), s, f, d);
g.source = 'given by the caller, not sized';
g.r2 = s.r2;  g.b2 = s.b2;  g.Zimpeller = get('Zimpeller', NaN);
g.gap  = struct('r3', s.r3, 'b3', s.b3, 'rBlend', get('rBlend', 0.5*(s.r2 + s.r3)), 'alphaC2h', get('alphaC2h', pi/2));
g.vane = struct('r3', s.r3, 'b3', s.b3, 'r4', s.r4, 'b4', s.b4, 'Z', s.Z, 'beta3', s.beta3, 'beta4', s.beta4, 'K3', get('K3', 1), 'K4', get('K4', 1), ...
                'tLE', s.tLE, 'tMax', s.tMax, 'roughness', get('roughness', pi*1.6e-6));
g.bend = struct('rIn', get('rBend', s.r4), 'bIn', s.b4, 'bOut', s.b5, 'Rch', s.Rch, 'zHub', get('zHub', 0));
g.rows = s.rows;
for i = 1:numel(g.rows)
    if ~isfield(g.rows, 'bladeMid') || isempty(g.rows(i).bladeMid), g.rows(i).bladeMid = (g.rows(i).bladeIn + g.rows(i).bladeOut)/2; end
    if ~isfield(g.rows, 'rMean') || isempty(g.rows(i).rMean), g.rows(i).rMean = g.bend.rIn + s.Rch + (s.b4 + s.b5)/4; end
end
g.sizing = struct('L', NaN, 'twoTheta', NaN, 'AR', NaN, 'incidence', NaN, 'alpha3', NaN, 'feasible', false, 'DF', NaN, 'throatRatio', NaN, 'PR_dropped', NaN);
end

function v = pick(c, s, f, d), if c, v = s.(f); else, v = d; end, end

function g = finish(g, rmax, DF)
% Derived vane geometry, outer radius, criteria.
v = g.vane;  deg = 180/pi;
if ~(v.r4 > v.r3 && v.r3 > g.r2), error('exitGeometry: the radii must rise, r2 < r3 < r4.'); end
cb = camberLine(v, 4001);
v.camber = struct('r', cb.r, 'theta', cb.theta, 'beta', cb.beta, 'thickness', cb.t);
v.LB = cb.s(end);  v.betaMid = interp1(cb.s, cb.beta, 0.5*v.LB);
v.t3 = v.tLE;  v.t4 = cb.t(end);
v.W3 = 2*pi*v.r3*sin(v.beta3)/v.Z;  v.W4 = 2*pi*v.r4*sin(v.beta4)/v.Z;
[v.throat, v.throatPosition] = throatWidth(v, cb);
v.solidity = v.Z*(v.r4 - v.r3)/(2*pi*v.r3*sin(v.betaMid));
R = v.r4/v.r3;  AR = v.r4*sin(v.beta4)*v.b4/(v.r3*sin(v.beta3)*v.b3);
v.effectiveness = R^2*(AR^2 - 1)/(AR^2*(R^2 - 1));                  % E, (9-20)
v.twoThetaThin = 2*atan((v.W4 - v.W3)/(2*v.LB));                    % (9-3)
g.vane = v;

b = g.bend;  bm = 0.5*(b.bIn + b.bOut);  b.Rm = b.Rch + bm/2;
b.rMeanOut = b.rIn + b.Rm;  b.rOuter = b.rMeanOut + b.bOut/2;  b.radialExtent = b.rOuter - b.rIn;  b.b_R = bm/b.Rm;
g.bend = b;  g.rOuter = b.rOuter;  g.diameter = 2*g.rOuter;

q = @(name, value, unit, limit, ok, source) struct('name', name, 'value', value, 'unit', unit, 'limit', limit, 'ok', ok, 'source', source);
k = q('vaneless gap r3/r2', v.r3/g.r2, '', '1.06 to 1.12', v.r3/g.r2 >= 1.06 - 1e-9 && v.r3/g.r2 <= 1.12 + 1e-9, 'Aungier p. 178');
k(end+1) = q('vane inlet angle', v.beta3*deg, 'deg from tangent', '16 to 22', v.beta3*deg >= 16 && v.beta3*deg <= 22, 'Aungier p. 177');
k(end+1) = q('passage width b3/b2', g.gap.b3/g.b2, '', '<= 1', g.gap.b3/g.b2 <= 1 + 1e-9, 'Aungier (6-14), p. 116, 177');
k(end+1) = q('vane count', v.Z, '', '10 to 20', v.Z >= 10 && v.Z <= 20, 'Aungier p. 122');
k(end+1) = q('divergence 2 theta_c', v.twoThetaThin*deg, 'deg', '<= 11', v.twoThetaThin*deg <= 11 + 1e-9, 'Aungier (9-11), p. 172');
k(end+1) = q('loading L at sizing', g.sizing.L, '', '<= 1/3', g.sizing.L <= 1/3 + 1e-9, 'Aungier (9-12), p. 172');
k(end+1) = q('effectiveness E', v.effectiveness, '', '1.5 to 1.7', v.effectiveness >= 1.5 && v.effectiveness <= 1.7, 'Aungier (9-20), p. 179, recommended');
k(end+1) = q('bend b/R, mean line', b.b_R, '', '< 0.8', b.b_R < 0.8, 'Aungier p. 193, average; local < 1');
k(end+1) = q('deswirl diffusion factor', DF, '', '<= 0.65', DF <= 0.65 + 1e-9, 'Lieblein after Casey and Robinson 7.5.10');
g.criteria = k;
g.rmax = rmax;  g.fits = ~isfinite(rmax) || g.rOuter <= rmax*(1 + 1e-9);
end

function c = camberLine(v, n)
% Closed camber line (9-22) with (9-26) to (9-29), p. 180-181. Thickness as vanedDiffuser.m: taper over the first 20 %.
R = v.r4/v.r3;  c3 = cot(v.beta3);  c4 = cot(v.beta4);  d = c4 - c3;
D = d*(v.K3 + v.K4 - 2)/(3*(R - 1)^3);  C = d*(v.K4 - v.K3)/(4*(R - 1)^2) - 9*D*(R + 1)/4;  B = v.K3*d/(R - 1) - 4*C - 9*D;  A = c3 - B - 2*C - 3*D;
e = linspace(1, R, n)';  c.r = v.r3*e;
c.theta = A*log(e) + B*(e - 1) + C*(e.^2 - 1) + D*(e.^3 - 1);
c.beta = atan2(1, A + B*e + 2*C*e.^2 + 3*D*e.^3);
f = 1./sin(c.beta);  c.s = [0; cumsum((f(1:n-1) + f(2:n))/2.*diff(c.r))];
c.t = v.tMax - (v.tMax - v.tLE)*max(0, 1 - c.s/c.s(end)/0.2);
end

function [h, pos] = throatWidth(v, c)
% The vanes wind with the flow, so the vane behind starts under the vane ahead.
phi = 2*pi/v.Z;  P = v.r3*[cos(phi), sin(phi)];
f = @(s) hypot(interp1(c.s, c.r.*cos(c.theta), s) - P(1), interp1(c.s, c.r.*sin(c.theta), s) - P(2)) - interp1(c.s, c.t, s)/2 - v.tLE/2;
x = hypot(c.r.*cos(c.theta) - P(1), c.r.*sin(c.theta) - P(2)) - c.t/2 - v.tLE/2;
[~, i] = min(x);  n = numel(x);
if i == n, error('exitGeometry: the vanes do not overlap, so there is no throat (low-solidity diffuser). Section 5.5 does not cover it.'); end
if i == 1, h = x(1);  pos = 0;  return, end
s = fminbnd(f, c.s(max(i-2, 1)), c.s(min(i+2, n)), optimset('TolX', 1e-10));  h = f(s);  pos = s/c.s(end);
end
