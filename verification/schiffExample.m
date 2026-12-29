function R = schiffExample(outFile, varargin)
% SCHIFFEXAMPLE  Repeat the preliminary impeller example of Schiff (2013),
% figs 8.8 (inputs, p. 105) and 8.9 (results, p. 106), with the package.
%
%   R = schiffExample()                    print
%   R = schiffExample('results/12_schiff_example.txt')
%   R = schiffExample('', 'opts.geom.Npts', 401)      extra options
%
% INPUTS are only those printed in fig 8.8. Nothing is fitted to fig 8.9.
%   gas R = 287, cp = 1005 J/kgK, gamma = 1.4;  1.01325 bar, 288 K
%   uncovered impeller, vaneless diffuser;  17500 rpm;  1.000 kg/s
%   r2 = 0.13 m;  r1h/r2 = 0.35;  alpha1 = 0;  mean alpha1' = -60 deg
%   mean incidence 0;  tB1/r2 = 0.0055, tB/r2 = 0.011 (made dimensionless
%   with r2: p. 29-30);  BLmax = 0.9
% SETTINGS SHARED BY BOTH COLUMNS OF THE FIRST TABLE, which make this a
%   REPRODUCTION OF A PRINTED EXAMPLE and not an ordinary package run:
%     opts.loss.headRelation = 'thesis'   tip total pressure from Schiff eq
%         (3.17), p02 = p01 (1 + eta_I I_B U2^2/(cp T01))^(gamma/(gamma-1))
%     opts.corr.enabled = false           no size, Reynolds or clearance
%         correction (Schiff has none)
%   The columns differ only in the formulation: published forms D1 to D4
%   ('thesis'), or the legacy forms. Both are named in every run
%   (sourceOptions.m), so a change of the package defaults moves no column.
% SECOND TABLE: the same physical inputs with the ORDINARY package settings
%   (true polytropic relation, size correction on, with the package's own
%   clearance 0.2 mm and roughness 1.6 um, which are not Schiff's inputs).
%   It shows what the package gives by itself, not how well it reproduces.
% NEITHER IS PHYSICAL VALIDATION: fig 8.9 is program output, not a test.
% NOT PUBLISHED, so not reproducible (p. 34): the straight shroud segment at
%   the tip ("the same relative length" as on the hub "until too lengthy
%   line segments are encountered"), and the shroud end slopes, which are
%   "tuned for the specific design". Here: no segment, slopes 0 and 90 deg.
%   The rake rule that sets K is also not given for the program.
%
% The figures are screenshots. Fig 8.8 and 8.9 were read from the open copy
% at Lund University (lup.lub.lu.se, record 3920370) on 2026-12-27, all
% digits legible. Fig 8.10 was read by eye, +-0.4 mm.

here = fileparts(mfilename('fullpath'));  addpath(fileparts(here));  addpath(here);
fid = 1;  if nargin > 0 && ~isempty(outFile), fid = fopen(outFile, 'w'); end
r2 = 0.13;  deg = 180/pi;
base = {'caseName', 'Schiff fig 8.8', 'm_dot', 1.0, 'PR', 1.5, 'r2', r2, 'r1h', 0.35*r2, ...
        'N', 17500, 'alpha1_deg', 0, 'T0_1', 288, 'P0_1', 101325, ...
        'opts.inlet.alpha1p_bar_deg', 60, 'opts.inlet.i1_bar_deg', 0, ...
        'opts.inlet.tB1', 0.0055*r2, 'opts.geom.tB2', 0.011*r2, 'opts.outer.BLmax', 0.9, ...
        'opts.corr.enabled', false, 'opts.loss.headRelation', 'thesis', ...
        'opts.export.writeCSV', false, 'opts.export.writeBladeGen', false, ...
        'opts.export.writeSurfaces', false};
src = sourceOptions('thesis');  old = sourceOptions('legacy');               % all five fields named in every run
own = {'opts.corr.enabled', true, 'opts.loss.headRelation', 'polytropic'};     % ordinary settings
ws = warning('off', 'all');  d0 = [];  d = [];  p0 = [];  p1 = [];
evalc('d0 = meanlineSolve(meanlineConfig(2, base{:}, old{:}, varargin{:}));');
evalc('d  = meanlineSolve(meanlineConfig(2, base{:}, src{:}, varargin{:}));');
evalc('p0 = meanlineSolve(meanlineConfig(2, base{:}, own{:}, old{:}, varargin{:}));');
evalc('p1 = meanlineSolve(meanlineConfig(2, base{:}, own{:}, src{:}, varargin{:}));');
warning(ws);

rows = { ... % name, unit, printed, digits, extractor
 'Inlet flow coefficient',        '-',   0.0644928, @(d) d.coeff.phi
 'Inlet absolute velocity',       'm/s', 68.2936,   @(d) d.inlet.state.C1
 'Inlet mean relative velocity',  'm/s', 136.588,   @(d) d.inlet.state.W1m
 'Inlet width hub to shroud',     'm',   0.0335517, @(d) d.inlet.r1s - d.inlet.r1h
 'Tip width hub to shroud',       'm',   0.0122069, @(d) d.geom.b2geo
 'Tip total pressure',            'bar', 1.52861,   @(d) d.outer.P02/1e5
 'Tip total temperature',         'K',   327.855,   @(d) d.outer.T02
 'Tip absolute flow angle',       'deg', 65.6067,   @(d) d.outer.alpha2*deg
 'Tip relative flow angle',       'deg', -46.7541,  @(d) d.outer.alpha2p*deg
 'Tip blade angle',               'deg', -34.1733,  @(d) d.outer.beta2*deg
 'Tip absolute velocity',         'm/s', 176.495,   @(d) d.outer.C2
 'Tip relative velocity',         'm/s', 106.391,   @(d) d.outer.W2
 'Tip speed',                     'm/s', 238.237,   @(d) d.duty.U2
 'Zero flow slip factor',         '-',   0.888231,  @(d) d.outer.sigma
 'Impeller internal efficiency',  '-',   0.942247,  @(d) d.outer.etaI
 'Number of blades',              '-',   20,        @(d) d.outer.ZI_round
 'Blade loading',                 '-',   0.880673,  @(d) d.outer.BL
 'Blade aspect ratio b2/L_B',     '-',   0.0994747, @(d) d.geom.b2geo/d.outer.LB
 'Mean streamline length',        'm',   0.122714,  @(d) d.outer.LB
 'Power required',                'kW',  40.0543,   @(d) d.cfg.m_dot*d.gas.cp*(d.outer.T02 - d.cfg.T0_1)/1e3 };

fprintf(fid, ['SCHIFF (2013) FIG 8.8 INPUTS -> FIG 8.9 RESULTS: reproduction of a printed example, not validation\n' ...
              'both columns: headRelation = thesis (Schiff 3.17), size correction OFF\n' ...
              'difference = package - printed, in percent of the printed value (angles in deg)\n\n']);
fprintf(fid, '%-32s %-4s %11s | %11s %9s | %11s %9s\n', 'quantity', 'unit', 'printed', ...
        'D1 to D4', 'diff', 'legacy form', 'diff');
R.printed = [];  R.value = [];  R.legacy = [];
for k = 1:size(rows, 1)
    p = rows{k,3};  v = rows{k,4}(d);  v0 = rows{k,4}(d0);
    if strcmp(rows{k,2}, 'deg'), e = [v v0] - p;  u = ' deg'; else, e = 100*([v v0]/p - 1);  u = ' %  '; end
    fprintf(fid, '%-32s %-4s %11.6g | %11.6g %+8.3f%s | %11.6g %+8.2f%s\n', rows{k,1}, rows{k,2}, p, v, e(1), u, v0, e(2), u);
    R.printed(end+1) = p;  R.value(end+1) = v;  R.legacy(end+1) = v0;
end
R.names = rows(:,1);  R.design = d;  R.legacy_design = d0;
fprintf(fid, ['\nTHE SAME PHYSICAL INPUTS WITH THE ORDINARY PACKAGE SETTINGS\n' ...
              'both columns: headRelation = polytropic, size correction ON (clearance 0.2 mm, Ra 1.6 um: package values, not Schiff''s)\n']);
fprintf(fid, '%-32s %-4s %11s | %11s %9s | %11s %9s\n', 'quantity', 'unit', 'printed', 'D1 to D4', 'diff', 'legacy form', 'diff');
R.ordinary = [];  R.ordinaryLegacy = [];
for k = 1:size(rows, 1)
    p = rows{k,3};  v = rows{k,4}(p1);  v0 = rows{k,4}(p0);
    if strcmp(rows{k,2}, 'deg'), e = [v v0] - p;  u = ' deg'; else, e = 100*([v v0]/p - 1);  u = ' %  '; end
    fprintf(fid, '%-32s %-4s %11.6g | %11.6g %+8.3f%s | %11.6g %+8.2f%s\n', rows{k,1}, rows{k,2}, p, v, e(1), u, v0, e(2), u);
    R.ordinary(end+1) = v;  R.ordinaryLegacy(end+1) = v0;
end
R.ordinary_design = p1;  R.ordinaryLegacy_design = p0;
fprintf(fid, 'size correction applied to the impeller efficiency: %+.4f (D1 to D4), %+.4f (legacy form)\n', p1.corr.applied, p0.corr.applied);

% --- what the printed numbers themselves say about the formulation
U2 = 238.237;  Cu2 = d.coeff.I_B*U2;  Cm2 = Cu2/tan(65.6067/deg);
T2 = 327.855 - 176.495^2/2010;  P2 = 1.52861e5*(T2/327.855)^3.5;  rho2 = P2/(287*T2);
A2 = 1/(rho2*Cm2);  tB = 0.011*r2;  bt = 34.1733/deg;
wid = @(A) A/(2*pi*r2 - 20*tB/cos(bt));
lamP = (1 - d.coeff.I_B/0.888231)*U2/(Cm2*tan(bt));
fprintf(fid, '\nFORMULATION TEST, printed values only (hand calculation, no package result except I_B(phi))\n');
fprintf(fid, '  W2 from the triangle %.3f m/s, along the blade %.3f m/s; printed 106.391\n', hypot(Cm2, U2-Cu2), Cm2/cos(bt));
fprintf(fid, '  blade loading with L_B = 0.122714 m: %.6f, with L_B = r2: %.4f; printed 0.880673\n', ...
        2*4*pi*r2*Cu2/(20*0.122714)/(136.588+106.391), 2*4*pi*r2*Cu2/(20*r2)/(136.588+106.391));
fprintf(fid, '  lambda needed by the printed blade angle in the work equation: %.4f\n', lamP);
fprintf(fid, '  blade angle that returns the printed slip factor, acos((1-sigma)^2 Z^1.4): %.4f deg; that returns the printed width: %.4f deg; printed -34.1733\n', ...
        -deg*acos(((1 - 0.888231)*20^0.7)^2), -deg*acos(20*tB/(2*pi*r2 - A2/0.0122069)));
fprintf(fid, '  tip width, A2 = m/(rho2 Cm2): %.6f m;  A2 = lambda m/(rho2 Cm2): %.6f m; printed 0.0122069\n', wid(A2), wid(lamP*A2));
o = d.outer;
fprintf(fid, '  lambda of the package: %.4f (K_lambda %.4f); with the thesis coefficient 0.22 in (3.20): %.4f\n', ...
        o.lambda, o.Klam, 1.02*(o.Klam + (0.00175/d.coeff.phi)^2 + 0.0015/d.coeff.phi - 0.22*log(d.coeff.phi)));
R.lambdaPrinted = lamP;

c = d.checks.camber;
fprintf(fid, '\nMEAN STREAMLINE  App. C %.6f m; same line on the ruled 3D surface %.6f m; printed 0.122714 m\n', c.LB, c.LB3D);
cA = meanStreamline(d.geom, o.ZI_round, 'Split', 'annulus');
fprintf(fid, '  halving the annulus area instead of the passage area: %.6f m\n', cA.LB);

% --- fig 8.10 shroud contour, read by eye
Fz = [0 0.0099 0.0200 0.0257 0.0294 0.0316 0.0327 0.0340 0.0350];
Fr = [0.0790 0.0807 0.0851 0.0902 0.0963 0.1037 0.1116 0.1219 0.1300];
gz = d.geom.shr_z;  gr = d.geom.shr_r;
% distance along the normal of the generated contour (the axial difference
% alone exaggerates where the contour is nearly radial or nearly axial)
s = [0; cumsum(hypot(diff(gz), diff(gr)))];  sf = linspace(0, s(end), 20001).';
zf = interp1(s, gz, sf);  rf = interp1(s, gr, sf);  dn = zeros(size(Fz));
for q = 1:numel(Fz)
    [dn(q), j] = min(hypot(zf - Fz(q), rf - Fr(q)));
    j1 = max(j-1, 1);  j2 = min(j+1, numel(zf));
    side = (zf(j2)-zf(j1))*(Fr(q)-rf(j)) - (rf(j2)-rf(j1))*(Fz(q)-zf(j));   % > 0: printed point lies left of the flow, away from the hub
    dn(q) = sign(side)*dn(q);
end
fprintf(fid, '\nSHROUD CONTOUR, fig 8.10 (read by eye, +-0.4 mm)\n');
fprintf(fid, '  z [mm]   r [mm]   normal distance of the printed point from the package contour [mm], + = passage wider in the figure\n');
fprintf(fid, '  %6.1f  %7.1f   %+6.2f\n', [Fz; Fr; dn]*1e3);
R.contourNormal = dn;
fprintf(fid, '\nFig 8.11 (read by eye): incidence hub / shroud printed -2.3 / -0.57 deg, package %.2f / %.2f deg\n', ...
        d.inlet.i1h*deg, d.inlet.i1s*deg);
fprintf(fid, '  blade angle hub / shroud at inlet printed -53 / -65.3 deg, package %.1f / %.1f deg\n', d.inlet.beta1h*deg, d.inlet.beta1s*deg);
z = d.geom.zeta;
fprintf(fid, '  passage area [1e-3 m^2] at 0, 0.2, 0.42, 0.68, 0.88, 1: printed 6.05 7.75 8.5 7.8 7.97 7.87, package');
fprintf(fid, ' %.2f', 1e3*interp1(z, c.A_pass, [0 0.2 0.42 0.68 0.88 1]));
fprintf(fid, '\n');
le = d.checks.leadingEdge.station(2);
fprintf(fid, '  mean incidence of the generated ruled blade: requested %.2f, realized %.2f deg\n', le.i_req*deg, le.i_real*deg);
cd = d.bladeCount.candidates;
fprintf(fid, '\nBLADE COUNTS TESTED (each converged on its own)\n');
for q = 1:numel(cd)
    fprintf(fid, '  Z %2d  converged %d in %d passes  L_B %.6f m  BL %.6f  %s\n', cd(q).Z, cd(q).converged, cd(q).iters, cd(q).LB, cd(q).BL, pick(cd(q).selected, '<- selected', ''));
end
if fid > 1, fclose(fid); end
end

function s = pick(c, a, b), if c, s = a; else, s = b; end, end
