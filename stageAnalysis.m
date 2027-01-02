function st = stageAnalysis(design, varargin)
% STAGEANALYSIS  Optional: carries the exit state of the fixed impeller into
% the stationary parts behind it.
%
%   design = meanlineSolve(cfg);
%   st = stageAnalysis(design);                    vaneless diffuser, station 5
%   g  = exitGeometry(design);                     one fixed exit geometry
%   st = stageAnalysis(design, 'Exit', g);         the same, and the vaned
%                                                  radial-to-axial system, station 6
%   st = stageAnalysis(design, 'Exit', g, 'Verbose', true);
%
% OPT-IN. meanlineSolve does not call it and the design is not changed. Both
% readings of Aungier (2000) (5-25) are always carried, on the same geometry.
% docs/22: interface and vaneless diffuser. docs/23: radial-to-axial system.
%
% THE INTERFACE. impellerAnalysis.m returns two kinds of numbers:
%   passage     static state and velocities BETWEEN the blades. They close
%               the mass flow on the net area A2, metal taken out.
%   totals      T02, P02 BEHIND the blades, parasitic work included, (5-43).
% They are not one state. Here the totals, the mass flow and r2 Cu2 go across,
% and the velocities are found again on the full annulus 2 pi r2 b2
% ('massAngMom' in impellerTipTransition.m). That is the rule of the source,
% p. 90 and 102. It adds no loss, because (5-36) and (5-39) have charged the
% mixing of distortion and wakes already, down to the full annulus (5-38).
% 'mixedOut' would charge it again. It stays selectable as a control only.
%
% STATUS. A station value is given only if everything ahead of it is complete.
%   impeller    'complete' | 'throat screen failed' | 'no exit state'
%   vaneless    'complete' | 'not evaluated' | 'inlet choked' | 'march incomplete' | 'numerical failure'
%   exit        'complete' | 'not evaluated' | '<component>: <reason>'
%   'inlet choked': the full annulus behind the wheel cannot pass the flow at
%   the given total state. 'march incomplete': the meridional Mach number
%   reached 1 on the way. 'numerical failure': any other error, with message.
%
% OPTIONS
%   'Exit'            geometry from exitGeometry.m                       ([])
%   'Impeller'        result of impellerAnalysis(design), to save time   ([])
%   'Interface'       'massAngMom' | 'mixedOut' | 'legacy'               ('massAngMom')
%   'Friction'        k of the vaneless walls            (NaN: as in the design)
%   'Steps'           steps of the vaneless march        (NaN: as in the design)
%   'ConsistentGas'   cp = gamma R/(gamma - 1) downstream of the impeller (false)
%   'Blockage'        see vanedAnalysis.m                          ('meridional')
%   'Verbose'         print                                              (false)
%
% OUTPUT st.entropy (primary) and st.actual (sensitivity), each with
%   status, passage, totals, interface, vaneless, exit. interface.balance
%   lists mass flow, total temperature, angular momentum and total pressure
%   right before and behind the transition. st.design holds the numbers of
%   the design itself, kept apart. SI units, angles in rad from the meridional
%   direction. Nothing here has been compared with a measurement of this
%   compressor.

p = inputParser;
p.addParameter('Exit', []);
p.addParameter('Impeller', []);
p.addParameter('Interface', 'massAngMom');
p.addParameter('Friction', NaN);
p.addParameter('Steps', NaN);
p.addParameter('ConsistentGas', false);
p.addParameter('Blockage', 'meridional');
p.addParameter('Verbose', false);
p.parse(varargin{:});  o = p.Results;

a = o.Impeller;  if isempty(a), a = impellerAnalysis(design); end
c = design.cfg;  gas = design.gas;  df = c.opts.diffuser;
if isnan(o.Friction), o.Friction = df.k; end
if isnan(o.Steps), o.Steps = df.Nstep; end
if o.ConsistentGas, gas.cp = gas.gamma*gas.R/(gas.gamma - 1); end
b2 = design.geom.b2geo;

st.impeller = a;  st.flags = a.flags;  st.interfaceMode = o.Interface;  st.gasUsed = struct('gamma', gas.gamma, 'R', gas.R, 'cp', gas.cp);
st.design = struct('note', 'numbers of the sizing, not of this analysis', 'PR_impeller', design.tipTransition.P02/c.P0_1, 'PR_stage', design.stage.PR_stage, 'diffuserType', c.diffuserType, 'P01', c.P0_1, 'T01', c.T0_1);
st.vanelessGeometry = struct('r3_r2', df.r3_r2, 'b3_b2', df.b3_b2, 'r5_r2', df.r5_r2, 'b5_b3', df.b5_b3, 'k', o.Friction, 'steps', o.Steps, ...
                             'partOfDesign', strcmpi(c.diffuserType, 'vaneless'));
st.exitGeometry = o.Exit;
for name = {'entropy', 'actual'}
    st.(name{1}) = onePath(a.(name{1}), a, design, c, gas, b2, df, o);
end
st.assumptions = assumptionList();
if o.Verbose, show(st); end
end

% ======================================================================
function r = onePath(s, a, design, c, gas, b2, df, o)
r = struct('status', '', 'message', '', 'passage', [], 'totals', [], 'interface', [], ...
           'vaneless', struct('status', 'not evaluated', 'PR', NaN, 'station', []), 'exit', struct('status', 'not evaluated', 'PR', NaN, 'station', []));
if strcmp(a.flags.throatScreen, 'fail'), r.status = 'throat screen failed';  return, end
if ~s.root, r.status = 'no exit state';  return, end
r.status = 'complete';

% ---- the two kinds of numbers, apart
cp = design.gas.cp;  C = hypot(s.Cm2, s.Cu2);  U2 = design.duty.U2;
r.passage = struct('area', a.blade.A2, 'T', s.T2, 'p', s.P2, 'rho', s.rho2, 'Cm', s.Cm2, 'Cu', s.Cu2, 'C', C, 'M', C/sqrt(gas.gamma*gas.R*s.T2), ...
                   'T0', s.T2 + C^2/(2*cp), 'alpha', atan2(s.Cu2, s.Cm2), 'note', 'between the blades, without parasitic work');
r.totals  = struct('T0', s.T02, 'p0', s.P02, 'parasiticT', s.T02 - r.passage.T0, 'note', 'behind the blades, with parasitic work, (5-43)');

% ---- transition to the full annulus
q = struct('Cm2', s.Cm2, 'Cu2', s.Cu2, 'C2', C, 'alpha2', r.passage.alpha, 'T2', s.T2, 'P2', s.P2, 'rho2', s.rho2, 'T02', s.T02, 'P02', s.P02);
try
    t = impellerTipTransition(q, b2, c.r2, c.m_dot, gas, o.Interface);
catch e
    r.vaneless.status = 'inlet choked';  r.vaneless.message = e.message;  r.exit.status = 'tip: meridional choke';  return
end
r.interface = struct('area', t.A, 'T', t.T2, 'p', t.P2, 'rho', t.rho, 'Cm', t.Cm, 'Cu', t.Cu, 'C', t.C2, 'M', t.M, 'alpha', t.alpha2, 'T0', t.T02, 'p0', t.P02);
r.interface.balance = struct('name', {{'mass flow'; 'total temperature'; 'angular momentum'; 'total pressure'}}, 'unit', {{'kg/s'; 'K'; 'm^2/s'; 'Pa'}}, ...
      'before', [s.rho2*s.Cm2*a.blade.A2; s.T02; c.r2*s.Cu2; s.P02], 'after', [t.rho*t.Cm*t.A; t.T2 + t.C2^2/(2*gas.cp); c.r2*t.Cu; t.P2*((t.T2 + t.C2^2/(2*gas.cp))/t.T2)^(gas.gamma/(gas.gamma - 1))]);
r.interface.residual = struct('mass', t.Q_out - 1, 'energy', (t.T2 + t.C2^2/(2*gas.cp))/s.T02 - 1, 'angularMomentum', t.Cu/s.Cu2 - 1, ...
      'totalPressure', t.P02/s.P02 - 1, 'parasitic', r.totals.parasiticT/(design.coeff.I_par*U2^2/cp) - 1, 'massIfVelocitiesWereCopied', t.Q_in - 1);

% ---- vaneless diffuser of the design, station 5
v = struct('status', 'complete', 'message', '', 'PR', NaN, 'PRts', NaN, 'eta_p', NaN, 'cp', NaN, 'omega', NaN, 'station', [], 'march', []);
try
    d = vanelessDiffuser(t, c.r2, c.T0_1, c.P0_1, 'alphaC2h', design.geom.alphaC2h, 'b2', b2, 'r3_r2', df.r3_r2, 'b3_b2', df.b3_b2, 'r5_r2', df.r5_r2, ...
        'b5_b3', df.b5_b3, 'k', o.Friction, 'Nstep', o.Steps, 'muRef', gas.muRef, 'TRef', gas.TRef, 'Cs', gas.Cs, 'gamma', gas.gamma, 'R', gas.R, 'cp', gas.cp, 'ExportDir', '');
    if d.choked, v.status = 'march incomplete'; end
catch e
    d = [];  v.message = e.message;
    if ~isempty(strfind(e.message, 'choked')), v.status = 'inlet choked'; else, v.status = 'numerical failure'; end %#ok<STREMP>
end
if strcmp(v.status, 'complete') && ~isfinite(d.P05), v.status = 'numerical failure';  v.message = 'the march returned no finite pressure'; end
if strcmp(v.status, 'complete')
    k = gas.gamma/(gas.gamma - 1);  p0 = d.p.*(1 + (gas.gamma - 1)/2*d.M.^2).^k;
    v.PR = d.P05/c.P0_1;  v.PRts = d.p5/c.P0_1;  v.eta_p = log(v.PR)/(k*log(s.T02/c.T0_1));  v.cp = (d.p5 - t.P2)/(t.P02 - t.P2);  v.omega = (t.P02 - d.P05)/(t.P02 - t.P2);
    i = [1, find(d.r >= df.r3_r2*c.r2*(1 - 1e-9), 1), numel(d.r)];
    v.station = struct('name', {{'2 impeller tip', '3 end of the pinch', '5 vaneless exit'}}, 'r', d.r(i), 'b', d.b(i), 'T', d.T(i), 'p', d.p(i), 'T0', d.T(i) + d.C(i).^2/(2*gas.cp), ...
                       'p0', p0(i), 'rho', d.rho(i), 'C', d.C(i), 'Cm', d.Cm(i), 'Cu', d.Ctheta(i), 'M', d.M(i), 'alpha', d.alpha(i));
    m = d.rho.*d.Cm.*(2*pi*d.r.*d.b);  T0 = d.T + d.C.^2/(2*gas.cp);
    y = d.r.*d.Cf.*d.C.*d.Ctheta./(d.b.*d.Cm.*sin(d.alphaC));  n = numel(y) - 1;  h = (d.r(end) - d.r(1))/n;
    if mod(n, 2) == 0, w = h/3*(y(1) + y(end) + 4*sum(y(2:2:n)) + 2*sum(y(3:2:n-1))); else, w = trapz(d.r, y); end
    v.residual = struct('mass', max(abs(m/c.m_dot - 1)), 'energy', max(abs(T0/s.T02 - 1)), 'angularMomentum', (d.r(1)*d.Ctheta(1) - d.r(end)*d.Ctheta(end) - w)/(d.r(1)*d.Ctheta(1)), ...
                        'totalPressureGain', max([0; p0/t.P02 - 1]));
    v.march = d;
end
r.vaneless = v;

% ---- radial-to-axial system on a fixed geometry, station 6
if ~isempty(o.Exit)
    g = o.Exit;
    if abs(g.r2/c.r2 - 1) > 1e-9 || abs(g.b2/b2 - 1) > 1e-9, error('stageAnalysis: the exit geometry belongs to another wheel (r2 or b2 differs).'); end
    tip = struct('m', c.m_dot, 'T0', s.T02, 'p0', t.P02, 'rCu', c.r2*t.Cu, 'T01', c.T0_1, 'P01', c.P0_1);
    r.exit = exitAnalysis(tip, g, gas, 'Friction', o.Friction, 'Steps', o.Steps, 'Blockage', o.Blockage);
    if strcmp(r.exit.status, 'complete'), r.exit.eta_p = log(r.exit.PR)/(gas.gamma/(gas.gamma - 1)*log(s.T02/c.T0_1)); else, r.exit.eta_p = NaN; end
end
end

function a = assumptionList()
L = {'rule',           'p. 90, 102',      'Totals, mass flow and angular momentum go from component to component. Every component solves its own velocities.'; ...
     'rule',           '(5-36) to (5-39)', 'Mixing behind the impeller is charged in the impeller analysis and nowhere else.'; ...
     'approximation',  '(5-43)',          'Parasitic work is heat added at the static pressure of the passage. It raises T02 and does not raise the velocity.'; ...
     'approximation',  '(5-44) to (5-61)', 'Vaneless parts use the existing diffuser: wall friction with a constant k, no diffusion loss, no blockage growth. docs/22 lists the differences.'; ...
     'approximation',  'gas',             'cp = 1005 with gamma = 1.4 and R = 287, as in the package. gamma R/(gamma - 1) is 1004.5. ConsistentGas shows the effect.'; ...
     'evidence',       'none',            'Not compared with a measurement of this compressor.'};
a = struct('kind', L(:,1), 'source', L(:,2), 'text', L(:,3));
end

% ======================================================================
function show(st)
deg = 180/pi;  nm = {'entropy', 'actual'};  tx = {'entropy preserved (primary)', 'actual state (sensitivity)'};
fprintf('\nSTAGE ANALYSIS, fixed impeller. Optional; the design itself is unchanged. Interface: %s\n', st.interfaceMode);
fprintf('  the sizing says: impeller %.4f, stage %.4f (%s). Not comparable one to one.\n', st.design.PR_impeller, st.design.PR_stage, st.design.diffuserType);
for i = 1:2
    r = st.(nm{i});  fprintf('\n  %s: impeller %s\n', upper(tx{i}), upper(r.status));
    if ~strcmp(r.status, 'complete'), continue, end
    z = r.interface.residual;
    fprintf('    interface   Cm %.2f between the blades -> %.2f m/s on the annulus; parasitic work %.3f K; residuals mass %.1e, energy %.1e, r Cu %.1e, p0 %.1e\n', ...
            r.passage.Cm, r.interface.Cm, r.totals.parasiticT, z.mass, z.energy, z.angularMomentum, z.totalPressure);
    v = r.vaneless;
    fprintf('    vaneless    %s', upper(v.status));
    if strcmp(v.status, 'complete'), fprintf(': PR %.4f -> %.4f at station 5, eta_p %.4f, cp %.3f, loss %.3f', r.totals.p0/st.design.P01, v.PR, v.eta_p, v.cp, v.omega); end
    fprintf('\n');
    x = r.exit;
    if strcmp(x.status, 'not evaluated'), continue, end
    fprintf('    axial exit  %s', upper(x.status));
    if strcmp(x.status, 'complete'), fprintf(': PR %.4f, PR t-s %.4f at station 6, eta_p %.4f, M6 %.3f, swirl %.1f deg', x.PR, x.PRts, x.eta_p, x.M6, x.swirl6*deg); end
    fprintf('\n');
    if ~isempty(x.vanes) && strcmp(x.vanes.status, 'complete')
        w = x.vanes;
        fprintf('    radial vanes: incidence %+.2f deg, K + K0 %.3f (limit 0.39: %s), Cr Ath/A* %.3f (1: choked; choking loss below 1.1), L %.3f, 2 theta_c %.1f deg\n', ...
                w.incidence*deg, w.stall.sum, pick(w.stall.stalled, 'STALLED', 'not stalled'), w.throat.ratio, w.L, w.twoTheta);
        fprintf('    vane losses: ');  for k = 1:numel(w.loss.name), fprintf(' %s %.4f ', w.loss.name{k}, w.loss.coefficient(k)); end,  fprintf('\n');
    end
    if ~isempty(x.station)
        fprintf('    %-20s %8s %7s %9s %8s %8s %8s %7s %7s %7s %6s %7s\n', 'station', 'r mm', 'b mm', 'area mm2', 'p kPa', 'p0 kPa', 'T K', 'Cm', 'Cu', 'C', 'M', 'alpha');
        for s = x.station
            fprintf('    %-20s %8.3f %7.3f %9.2f %8.2f %8.2f %8.2f %7.2f %7.2f %7.2f %6.3f %7.2f\n', s.name, 1e3*s.r, 1e3*s.b, 1e6*s.area, s.p/1e3, s.p0/1e3, s.T, s.Cm, s.Cu, s.C, s.M, s.alpha*deg);
        end
        for q = x.component
            fprintf('    %-20s loss coefficient %7.4f  recovery %7.4f  share of the loss %5.1f %%  torque %8.4f N m  momentum residual %.1e\n', q.name, q.omega, q.cp, 100*q.share, q.torque, q.momentumResidual);
        end
    end
end
if ~isempty(st.exitGeometry)
    g = st.exitGeometry;  fprintf('\n  EXIT GEOMETRY  %s. Wheel sized for: %s. Outer gas-path diameter %.2f mm\n', g.source, g.wheelSizedFor, 1e3*g.diameter);
    for q = g.criteria, fprintf('    %-26s %9.4f  %-14s %-12s %s\n', q.name, q.value, q.limit, pick(q.ok, 'met', 'NOT MET'), q.source); end
end
end

function s = pick(c, a, b), if c, s = a; else, s = b; end, end
