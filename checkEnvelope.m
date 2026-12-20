function env = checkEnvelope(design)
% CHECKENVELOPE  Flag where a design sits outside the range in which the
% correlations, rules of thumb and 1D models used by this package were
% established. Nothing here stops a run: every item is reported with its
% value, its limit, a status and the source of the limit, so the report
% says plainly which numbers are extrapolations.
%
% Status: 'ok' | 'warn' (outside the stated range) | 'info' (reported,
% no hard limit in the sources).
%
% Limits and sources
%   D2 >= 200 mm             C&R sec 10.7.1: below this, size/Re/clearance
%                            corrections are required (applied here if
%                            opts.corr.enabled)
%   0.01 <= phi <= 0.15      approx. range of Aungier's qualified stage
%                            designs (Aungier 2000 sec 6.10, Figs 6-11/6-12);
%                            vaned diffuser procedure not recommended
%                            below 0.01
%   Mu2 <= 1.0 (Aungier)     C&R sec 10.7.1: Aungier's correlations give
%                            "no information on losses due to high Mach
%                            numbers" -> use stageTarget 'caseyRobinson'
%   stage PR <= 3.5          single-stage range of the industrial data
%                            behind the Aungier targets (proxy for Mu2)
%   M_w1,shroud <= 1.3       C&R sec 11.2 ("limited to a maximum value of
%                            about 1.3"); > 1.0 reported as transonic
%   0.5 <= r1s/r2 <= 0.73    C&R sec 11.2 (trim D1c/D2 <= ~0.73);
%                            design guideline 0.5-0.8 (Korpela 2011)
%   0.3 <= r1h/r1s <= 0.7    design guideline (Japikse 1996)
%   0.05 <= b2/r2 <= 0.15    design guideline (Korpela 2011)
%   W2/W1 >= 0.6             de Haller criterion (thesis/Aungier)
%   Re_chord >= 2e5          C&R sec 10.3.4: lower critical Reynolds
%                            number; below it the blade flow is laminar
%   eps/b2                   reported (info); C&R eq (8.57) exchange rate
%                            applied when corrections are on
%   diffuser inlet M2 < 1    1D vaneless march at its validity edge above 1
%   throat margin > 0        impellerThroat (C&R 11.30-11.34)
%   b/Rc <= 0.5, rake <= 15  Aungier sec 6.5

cfg = design.cfg;  o = design.outer;  in = design.inlet;  g = design.geom;
env.items = struct('name', {}, 'value', {}, 'limit', {}, 'status', {}, 'source', {});

D2  = 2*cfg.r2;
a01 = sqrt(cfg.gas.gamma*cfg.gas.R*cfg.T0_1);
Mu2 = design.duty.U2/a01;
corrOn = isfield(design, 'corr') && design.corr.enabled;

add('D2 [mm]', 1e3*D2, '>= 200', ...
    pick(D2 >= 0.2, 'ok', pick(corrOn, 'info', 'warn')), ...
    'C&R 10.7.1 (size corrections applied when opts.corr.enabled)');
phi = design.coeff.phi;
add('phi (Aungier)', phi, '0.01-0.15', pick(phi >= 0.01 && phi <= 0.15, 'ok', 'warn'), ...
    'Aungier 2000 sec 6.10, Figs 6-11/6-12 (approx.)');
tgt = 'aungier';
if isfield(cfg.opts.loss, 'stageTarget'), tgt = lower(cfg.opts.loss.stageTarget); end
add('Mu2', Mu2, '<= 1.0 for Aungier target', ...
    pick(Mu2 <= 1.0 || ~strcmp(tgt, 'aungier'), 'ok', 'warn'), ...
    'C&R 10.7.1: Aungier has no Mach loss; use stageTarget caseyRobinson');
if isfield(design, 'stage') && isfield(design.stage, 'PR_stage')
    add('stage PR', design.stage.PR_stage, '<= 3.5', ...
        pick(design.stage.PR_stage <= 3.5, 'ok', 'warn'), 'industrial single-stage data (proxy)');
end
if isfield(in, 'state') && isfield(in.state, 'M1s_rel')
    M = in.state.M1s_rel;
    add('M_w1 shroud', M, '<= 1.3 (>1 transonic)', ...
        pick(M <= 1.0, 'ok', pick(M <= 1.3, 'info', 'warn')), 'C&R 11.2');
end
add('r1s/r2', in.r1s/cfg.r2, '0.5-0.73', ...
    pick(in.r1s/cfg.r2 >= 0.5 && in.r1s/cfg.r2 <= 0.73, 'ok', 'warn'), 'C&R 11.2; Korpela 2011');
add('r1h/r1s', in.r1h/in.r1s, '0.3-0.7', ...
    pick(in.r1h/in.r1s >= 0.3 && in.r1h/in.r1s <= 0.7, 'ok', 'warn'), 'Japikse 1996 (design guideline)');
b2r2 = g.b2geo/cfg.r2;
add('b2/r2', b2r2, '0.05-0.15', pick(b2r2 >= 0.05 && b2r2 <= 0.15, 'ok', 'warn'), 'Korpela 2011 (design guideline)');
add('de Haller W2/W1', o.deHaller, '>= 0.6', pick(o.deHaller >= 0.6, 'ok', 'warn'), 'de Haller criterion');
if isfield(design, 'corr') && isfield(design.corr, 'Re')
    add('Re chord', design.corr.Re, '>= 2e5', pick(design.corr.Re >= 2e5, 'ok', 'warn'), 'C&R 10.3.4');
    if design.corr.epsb2 > 0
        add('eps/b2', design.corr.epsb2, '(exchange rate -0.3)', 'info', 'C&R eq 8.57');
    end
end
if ~isempty(design.diffuser)
    M2 = design.diffuser.M(1);
    add('diffuser inlet M2', M2, '< 1', pick(M2 < 1, 'ok', 'warn'), '1D vaneless march validity');
end
if isfield(design, 'throat') && ~isempty(design.throat)
    add('throat choke margin', design.throat.margin_geo, '> 0', ...
        pick(design.throat.margin_geo > 0, 'ok', 'warn'), 'C&R 11.30-11.34');
end
if isfield(design, 'exitSys') && ~isempty(design.exitSys)
    e = design.exitSys;  v = e.vd;
    add('vane beta3 [deg]', v.beta3*180/pi, '16-22', pick(v.beta3InWindow, 'ok', 'warn'), 'Aungier 9.4');
    add('r3/r2', e.r3r2, '1.06-1.12', pick(e.r3r2InGuideline, 'ok', 'warn'), 'Aungier 9.4');
    add('vaned 2theta_c [deg]', v.twoTheta, '<= 11', pick(v.twoTheta <= 11, 'ok', 'warn'), 'Aungier (9-11)');
    add('vaned loading L', v.L, '<= 1/3', pick(v.L <= 1/3 + 1e-9, 'ok', 'warn'), 'Aungier (9-12)');
    add('blockage D', v.D, '<= 3.5 (Fig 9-2 data)', pick(v.D <= 3.5, 'ok', 'warn'), 'Aungier Fig 9-2');
    add('vane throat Cr*Ath/A*', v.CrRatio, '>= 1.1', ...
        pick(v.CrRatio >= 1.1, 'ok', pick(v.CrRatio >= 1, 'info', 'warn')), 'Aungier 5-32, 5-62');
    if ~isempty(e.bend)
        add('bend area growth', double(e.bend.areaCheckOK), '(5-54) limit', ...
            pick(e.bend.areaCheckOK, 'ok', 'warn'), 'Aungier (5-54)');
        w = e.deswirl;
        add('deswirl max DF', max([w.rows.DF]), '<= 0.65', pick(w.allRowsDFok, 'ok', 'warn'), 'C&R 7.5.10');
        add('deswirl min DH', min([w.rows.DH]), '>= 0.72 (s/c~1)', ...
            pick(min([w.rows.DH]) >= 0.72, 'ok', 'info'), 'de Haller; C&R 7.5.4, 13.8');
        add('combustor M6', w.M6, '<= 0.25', pick(w.M6 <= cfg.opts.deswirl.M6max, 'ok', 'warn'), 'C&R 1.5.1');
    end
    if isfinite(cfg.opts.casing.rmax)
        add('gas-path radius [mm]', 1e3*e.rOuterMax, sprintf('<= %.1f', 1e3*cfg.opts.casing.rmax), ...
            pick(e.fitsCasing, 'ok', 'warn'), 'opts.casing.rmax');
    end
end
add('b/Rc', g.bRc, '<= 0.5', pick(g.bRc <= 0.5, 'ok', 'warn'), 'Aungier 6.5');
rk = max(abs([g.rakeLE g.rakeTE]))*180/pi;
add('|rake| [deg]', rk, '<= 15', pick(rk <= 15, 'ok', 'warn'), 'Aungier 6.5');

st = {env.items.status};
env.nWarn = sum(strcmp(st, 'warn'));
env.nInfo = sum(strcmp(st, 'info'));
env.ok    = env.nWarn == 0;

    function add(name, value, limit, status, source)
        k = numel(env.items) + 1;
        env.items(k).name = name;     env.items(k).value  = value;
        env.items(k).limit = limit;   env.items(k).status = status;
        env.items(k).source = source;
    end
end

function s = pick(c, a, b), if c, s = a; else, s = b; end, end
