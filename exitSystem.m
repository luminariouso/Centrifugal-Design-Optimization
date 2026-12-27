function ex = exitSystem(outer, geo, cfg, ZI)
% EXITSYSTEM  Radial-to-axial diffusion system of a micro gas turbine
% compressor: impeller tip (2) -> vaneless gap -> vane leading edge (3) ->
% vaned diffuser -> vane exit (4) -> [vaneless extension to the bend] ->
% 90 deg bend -> axial annulus (5) -> deswirl vanes -> combustor inlet (6).
% Design beyond station 6 (combustor) is out of scope.
%
% Stations and sources (details in each module's header):
%   2->3  vaneless gap, thesis ch. 6 march (vanelessDiffuser.m); r3 from
%         Aungier (6-25); b3 <= b2 (6-14) set for the target alpha3 (6-13)
%   3->4  vaned diffuser (vanedDiffuser.m): Aungier sec 6.7 and ch. 9
%   4->4b optional vaneless extension out to the bend inlet radius when a
%         casing radius is given -- Aungier sec 6.7: "When the maximum
%         (casing) radius is specified, it may exceed the value of r4
%         computed here. In that case, a vaneless passage is inserted after
%         the vaned diffuser."
%   4b->5 90 deg bend (radialAxialBend.m): Aungier sec 5.4 / 6.8
%   5->6  axial deswirl row (deswirlCascade.m): C&R 13.8, Saravanamuttoo
%         sec 5.6-5.9
%
% Vane count (Aungier sec 6.7): "The preferred choices are Z_VD = Z_I +- 1.
% Since low values of Z_VD will improve the stall incidence range,
% 10 <= Z_VD <= 20 is required. If the preferred choices of Z_VD are not
% in this range, |Z_VD - Z_I| >= 8 is required."
%
% Angle conventions: outer.alpha2 and the vaneless march use the angle
% from the MERIDIONAL direction; the vaned diffuser uses Aungier's angle
% from TANGENT (alpha_t = 90 deg - alpha_m); the deswirl row uses the
% angle from AXIAL.
%
% INPUTS    outer (impellerOuterLoop), geo (impellerGeometry), cfg, ZI.
% OUTPUT    struct with one field per component (gap, vd, ext, bend,
%           deswirl), the station-6 state, tipTransition, and the flags
%           marchesComplete, choked, chokeTargetMet, fitsCasing.  SI units.
% NUMERICS
%   vane incidence  raised from i3 to at most i3max in steps until
%                   Cr*A_th/A* >= CrMin (Aungier 5-31, 5-32); the flag
%                   chokeTargetMet records the outcome
%   pinch b3/b2     fzero on [0.5, 1] for the target alpha3
%   marches         RK4 (vanelessDiffuser); a march that chokes sets
%                   marchesComplete = false
%   vane sizing     exhaustive scan of the 2*theta_c and AR grids: the
%                   constraints make the feasible set irregular
% ASSUMPTIONS AND LIMITS
%   One-dimensional, adiabatic, steady. Losses between components are
%   added; blade-row interaction and wake unsteadiness are not modelled.
%   The impeller tip state has the open question described in
%   impellerTipTransition.m. No experimental validation (docs/06).

deg = pi/180;
gas = cfg.gas;  mdot = cfg.m_dot;  r2 = cfg.r2;
ov = cfg.opts.vaned;  oe = cfg.opts.exit;  od = cfg.opts.deswirl;
T0 = outer.T02;
b2 = geo.b2geo;

% ---------------- 2 -> 3 : target alpha3, r3, b3 ----------------
a2t = pi/2 - outer.alpha2;                                % from tangent
if a2t/deg <= 18
    a3target = (18 + (a2t/deg - 18)/4)*deg;               % Aungier (6-13)
else
    a3target = 18*deg;
end
M2 = outer.C2/sqrt(gas.gamma*gas.R*outer.T2);
if isnan(ov.r3_r2)
    r3r2 = 1 + (a3target/deg)/360 + M2^2/15;              % Aungier (6-25)
else
    r3r2 = ov.r3_r2;
end
r3 = r3r2*r2;
ex.r3r2 = r3r2;  ex.r3r2InGuideline = r3r2 >= 1.06 && r3r2 <= 1.12;   % Aungier sec 9.4
ex.alpha2_t = a2t;  ex.alpha3_target = a3target;  ex.M2 = M2;

% Impeller tip -> gap inlet on the geometric area (ER-08, REQ-033); the
% same transition as the vaneless branch of meanlineSolve.
tt = impellerTipTransition(outer, b2, r2, mdot, gas, cfg.opts.compat.diffuserInlet);
ex.tipTransition = tt;
gap = @(pinch) vanelessDiffuser(tt, r2, cfg.T0_1, cfg.P0_1, ...
          'alphaC2h', geo.alphaC2h, 'b2', b2, 'r3_r2', 0.5*(1 + r3r2), ...
          'b3_b2', pinch, 'r5_r2', r3r2, 'b5_b3', 1.0, 'k', cfg.opts.diffuser.k, ...
          'Nstep', 200, 'muRef', gas.muRef, 'TRef', gas.TRef, 'Cs', gas.Cs, ...
          'gamma', gas.gamma, 'R', gas.R, 'cp', gas.cp, 'ExportDir', '', 'Verbose', false);
% Vane leading-edge state. With opts.compat.diffuserInlet = 'legacy' the
% march carries the BLOCKED impeller-tip velocities through the gap; with
% the corrected transition it starts on the full area. Either way, at
% the vane leading edge the state is re-established on the GEOMETRIC area
% from conservation of mass and angular momentum (Aungier sec 9.4:
% "Conservation of mass and angular momentum ... will basically determine
% all other fluid dynamics and geometrical data at the leading edge"),
% i.e. rCu and p0 from the march, Cm from continuity on 2*pi*r3*b3.
leState = @(d, pinch) flowState('total', gas, mdot, T0, d.P05, 2*pi*r3*pinch*b2, ...
                                d.C5*sin(d.alpha5));
aLE = @(pinch) atan2(getfield(leState(gap(pinch), pinch), 'Cm'), ...
                     getfield(leState(gap(pinch), pinch), 'Cu'));   % from tangent
pinch = 1.0;
if aLE(1.0) < a3target - 1e-6
    % flow too tangential: pinch the passage (b3 < b2) to raise alpha3
    fp = @(x) aLE(x) - a3target;
    if fp(0.5) > 0
        pinch = fzero(fp, [0.5 1.0]);
    else
        pinch = 0.5;
    end
end
gp = gap(pinch);
x3 = leState(gp, pinch);
ex.b3_b2 = pinch;  ex.b3 = pinch*b2;
ex.b3Binds = pinch == 1.0 && atan2(x3.Cm, x3.Cu) > a3target + 1e-6;  % (6-14) overrides alpha3
ex.gap = gp;
st3.T0 = T0;  st3.p0 = x3.p0;  st3.p = x3.p;  st3.T = x3.T;
st3.rho = x3.rho;  st3.C = x3.C;  st3.Cm = x3.Cm;  st3.Cu = x3.Cu;
st3.alpha_t = atan2(x3.Cm, x3.Cu);  st3.M = x3.M;
ex.st3 = st3;

% ---------------- vane count ----------------
if isnan(ov.Z)
    cand = [ZI + 1, ZI - 1];
    cand = cand(cand >= 10 & cand <= 20);
    if ~isempty(cand)
        Zvd = cand(1);
    else
        pool = 10:20;
        pool = pool(abs(pool - ZI) >= 8);
        if isempty(pool), Zvd = 17; else, [~, j] = min(abs(pool - 17)); Zvd = pool(j); end
    end
else
    Zvd = ov.Z;
end
ex.Z_VD = Zvd;  ex.Z_I = ZI;

% ---------------- casing radius and bend allowance ----------------
b5 = oe.b5_b4*ex.b3;
if isnan(oe.Rch), Rch = (ex.b3 + b5)/2; else, Rch = oe.Rch; end      % Aungier (6-30)
Rm = Rch + 0.5*(ex.b3 + b5)/2;
bendRadial = Rm + b5/2;                    % radial extent from bend inlet to outer wall
rmax = cfg.opts.casing.rmax;
if isfinite(rmax)
    rBendMax = rmax - bendRadial;          % bend must start inside this radius
    r4max = rBendMax;
    ex.r4maxSource = 'casing radius minus bend';
else
    r4max = (1.55 + outerPhi(cfg))*r2;     % Aungier (6-23)
    rBendMax = NaN;
    ex.r4maxSource = 'Aungier (6-23), no casing radius given';
end
if oe.axial == false && isfinite(rmax)
    r4max = rmax;
end
ex.r4max = r4max;  ex.Rch = Rch;  ex.Rm = Rm;  ex.b5 = b5;

% ---------------- 3 -> 4 : vaned diffuser ----------------
vo = ov;  vo.r4max = r4max;
if isnan(vo.tLE),  vo.tLE  = 0.01*r2; end
if isnan(vo.tMax), vo.tMax = 0.02*r2; end
% Incidence for choke margin. Aungier sec 6.3: "it is useful to impose a
% constraint on the incidence angles to obtain a reasonable range from
% design flow to choke flow. Otherwise, preliminary designs for higher
% rotational Mach number stages may yield a configuration that is choked
% at the design flow"; sec 9.4: incidence around -1 deg "except as
% compromises are required to obtain ... for higher Mach number levels,
% the desired flow range to choke". Here i3 is raised from its preliminary
% value in 0.25 deg steps (up to ov.i3max_deg) until the throat clears
% Aungier's choking-loss onset, C_r*A_th/A* >= ov.CrMin (5-32 form).
i3list = ov.i3_deg:0.25:max(ov.i3_deg, ov.i3max_deg);
vd = [];  bestCr = -Inf;
for i3 = i3list
    vo.i3_deg = i3;
    v = vanedDiffuser(st3, r3, ex.b3, Zvd, mdot, gas, vo);
    if v.CrRatio > bestCr, vd = v; bestCr = v.CrRatio; end
    if v.CrRatio >= ov.CrMin, vd = v; break; end
end
ex.i3Raised = vd.i3 > ov.i3_deg*deg + 1e-12;
ex.chokeTargetMet = vd.CrRatio >= ov.CrMin;
ex.vd = vd;

% ---------------- 4 -> 4b : vaneless extension to the bend ----------------
rb = vd.r4;
ex.ext = [];
if oe.axial && isfinite(rmax) && oe.fillToCasing && rBendMax > vd.r4*(1 + 1e-4)
    rb = rBendMax;
    po.C2 = vd.exit.C;  po.alpha2 = vd.exit.alpha;  po.T2 = vd.exit.T;
    po.P2 = vd.exit.p;  po.T02 = T0;  po.P02 = vd.p04;  po.b2 = vd.b4;
    ext = vanelessDiffuser(po, vd.r4, cfg.T0_1, cfg.P0_1, 'alphaC2h', pi/2, ...
              'b2', vd.b4, 'r3_r2', 0.5*(1 + rb/vd.r4), 'b3_b2', 1.0, ...
              'r5_r2', rb/vd.r4, 'b5_b3', 1.0, 'k', cfg.opts.diffuser.k, 'Nstep', 200, ...
              'muRef', gas.muRef, 'TRef', gas.TRef, 'Cs', gas.Cs, 'gamma', gas.gamma, ...
              'R', gas.R, 'cp', gas.cp, 'ExportDir', '', 'Verbose', false);
    ex.ext = ext;
    stb.T0 = T0;  stb.p0 = ext.P05;  stb.Cu = ext.C5*sin(ext.alpha5);
else
    stb.T0 = T0;  stb.p0 = vd.p04;   stb.Cu = vd.exit.Cu;
end
ex.rBendIn = rb;

% ---------------- 4b -> 5 -> 6 : bend and deswirl ----------------
zHub = geo.hub_z(end);
ex.zHub = zHub;
if oe.axial
    bo.Nstep = 200;  bo.k = cfg.opts.diffuser.k;
    bd = radialAxialBend(stb, rb, zHub - ex.b3/2, ex.b3, b5, Rch, mdot, gas, bo);
    ex.bend = bd;
    dwo = od;
    dw = deswirlCascade(struct('T0', T0, 'p0', bd.exit.p0, 'Cu', bd.exit.Cu, ...
                               'Cm', bd.exit.Cm), bd.rMeanExit, b5, mdot, gas, dwo);
    ex.deswirl = dw;
    ex.P0out = dw.p06;  ex.stationOut = '6 (deswirl exit)';
    ex.rOuterMax = bd.rOutExit;
    ex.Mout = dw.M6;  ex.swirlOut = dw.alpha6;
else
    ex.bend = [];  ex.deswirl = [];
    ex.P0out = stb.p0;  ex.stationOut = '4 (vaned diffuser exit)';
    ex.rOuterMax = rb;
    ex.Mout = vd.exit.M;  ex.swirlOut = NaN;
end
ex.fitsCasing = ~isfinite(rmax) || ex.rOuterMax <= rmax*(1 + 1e-9);
ex.PR_stage = ex.P0out/cfg.P0_1;
ex.PR_vd = vd.p04/cfg.P0_1;
% Choke and march completion (external review ER-19: ex.choked used to be
% hard-set false). The vane throat is choked when the aerodynamic
% (contracted) throat cannot pass the flow, C_r*A_th = A*, Aungier eqs
% (5-31)/(5-32). Choking-loss onset (C_r*A_th/A* < CrMin) is reported
% separately as chokeTargetMet. A vaneless march (gap, extension) that
% reached meridional Mach 1 stopped short of its exit radius.
ex.choked = ~(vd.CrRatio > 1);
gapOK = ~ex.gap.choked;
extOK = isempty(ex.ext) || ~ex.ext.choked;
ex.marchesComplete = gapOK && extOK;
end

function phi = outerPhi(cfg)
U2 = 2*pi*cfg.N/60*cfg.r2;
phi = cfg.m_dot/(cfg.rho_1*pi*cfg.r2^2*U2);
end
