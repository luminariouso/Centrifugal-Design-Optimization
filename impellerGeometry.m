function geo = impellerGeometry(inletDesign, outer, r2, r1h, phi, varargin)
% IMPELLERGEOMETRY  Generate CAD-rebuildable impeller geometry per the
% Schiff/LURC preliminary design procedure (thesis secs. 3.1-3.2).
%
% Produces, from the converged inlet sizing (impellerDesign.m) and outer
% loop (impellerOuterLoop.m):
%   * Impeller axial length            (eq 3.40 == Aungier 2000 eq 6-3,
%                                       denominator verified as d2 = 2*r2,
%                                       measured from the impeller eye)
%   * Hub contour: circular arc + optional straight exit segment
%                                      (eqs 3.41-3.45; alphaC1h = 0,
%                                       alphaC2h = 90 deg, reduced if the
%                                       segment length L2 would go negative)
%   * Shroud contour: AREA-LAW OFFSET CONSTRUCTION (replaces eqs 3.46-3.51)
%     ============== SHROUD CONSTRUCTION: TWO METHODS ======================
%     'ShroudMethod','spline'  (DEFAULT -- Aungier's literal method)
%     Made the default 2026-11-11 on CAD evidence: the 'offset' contour
%     REVERSES in z at two stations on the shroud layer (dz < 0), i.e. the
%     meridional curve folds back on itself, and BladeGen renders the fold
%     as a spike. The step length collapses to 0.095 mm against a 0.57 mm
%     median at the reversal. 'spline' has zero reversals on all five
%     exported layers and was confirmed to import cleanly.
%     Aungier (2000) sec. 6.5: "Shroud contours are constructed to match
%     their end-point coordinates and slopes as well as the coordinates of
%     one intermediate point. This can be accomplished using a three-point
%     cubic spline curve... By using this construction the passage area at
%     three locations can be directly controlled. The selected areas set
%     are at the blade leading and trailing edges and at the impeller eye.
%     For full-inducer stages, where two of these locations are identical,
%     the third location is set at midpassage."  So the single interior
%     area control is BY DESIGN in the source, not a simplification here.
%     This mode also applies the obliquity correction Aungier requires of
%     any quasi-normal area calculation (eq. 7-34, eps = alpha_QN -
%     alpha_c): "All gas path calculations and other analyses using these
%     quasi-normals should recognize and correct for the fact that usually
%     eps will not be zero."  The earlier code omitted that factor.
%
%     'ShroudMethod','offset'  (the refinement Aungier calls for; NOT the
%     default -- see the CAD note above. Use it to verify the area law,
%     not to export geometry.)
%     The three-point spline is known to pinch the passage through the
%     axial-to-radial knee: area runs ~10% below the intended linear
%     schedule at midpassage, then diffuses abruptly.  This is not a bug in
%     the transcription -- Aungier documents the limitation himself (Ch. 7
%     exercises): "Normally, it is found that the three-point spline curve
%     used to model the shroud contour serves to define the basic contour
%     needed, but it is not sufficiently smooth or produces unacceptable
%     passage area distributions for a final, detailed impeller design."
%     His prescribed remedy is to refit a smooth curve that approximates
%     the preliminary contour but improves the area distribution.  The
%     'offset' mode is that refinement, enforcing Aungier's own stated
%     design constraint ("Passage area varies linearly from inlet to
%     discharge", sec. 6.5) at EVERY station rather than at three: for each
%     hub point the shroud point lies along the local hub normal at gap g
%     solved from the blocked-area relation
%        g * ( 2*pi*(r_h + g*n_r/2)  -  ZI*tB(f)/cos(betaBar(f)) )
%            = A1eff + (A2 - A1eff)*f
%     (a quadratic in g per station).  Verified consequences: inlet anchors
%     exactly at (0, r1s); exit gap reproduces eq (3.60) identically; the
%     area schedule holds everywhere; the pinch disappears.
%     The blockage blend tB(f) uses a C1 smoothstep over the first 10% of
%     meridional length INSIDE THIS AREA SOLVE ONLY (exported blade
%     thickness keeps the thesis's piecewise-linear law); this removes a
%     ~3.4 deg contour tangency kink at f = 0.1 for <0.5% local area
%     deviation.  Residual ~1 deg tangency step near f = 0.85 is inherited
%     from the hub's own arc-to-line curvature jump (inherent to eqs
%     3.41-3.45).
%     ======================================================================
%   * Blade camberline angle distributions:
%       shroud:  beta_s(z) = beta1s + (beta2-beta1s)*(3z^2-2z^3)   (eq 3.34)
%       hub:     beta_h(z) = beta1h + A*z + B*z^2 + C*z^3          (eq 3.35)
%     ================== COEFFICIENT CORRECTION (eq 3.36) =================
%     The printed eq (3.36), A = -4*(beta2 - betaBarH + beta1h), FAILS the
%     cubic's own boundary conditions (it gives beta_h(1) != beta2 and
%     beta_h(0.5) != betaBarH). Re-deriving A,B,C from the four conditions
%     the thesis states -- beta_h(0)=beta1h, beta_h(1)=beta2,
%     beta_h(0.5)=betaBarH, beta_h'(1)=0 -- gives
%         A = -4*(beta2 - 2*betaBarH + beta1h)
%     with B (eq 3.37) and C (eq 3.38) then matching the printed forms
%     exactly. The corrected A is used here; endpoint conditions are
%     asserted numerically at runtime as a guard.
%     CONFIRMED BY SOURCE: Aungier (2000) eq. (6-17) prints exactly
%       A = -4*(beta2 - 2*betaBarH + beta1h)
%     i.e. the thesis's eq (3.36) carries a typo and Aungier's original is
%     the corrected form used here. Aungier also gives the rationale: the
%     coefficients "constrain the gradient of the blade angles, with
%     respect to m, to be zero at the trailing edge, which reduces
%     uncertainty with respect to work input prediction"; the shroud
%     distribution's inlet gradient is likewise zeroed "to reduce blade
%     loading near the higher Mach number shroud leading edge".
%     ======================================================================
%       betaBarH = K*(pi/2) + (1-K)*(beta2+beta1h)/2               (eq 3.39)
%     where K ("rake parameter") biases the mid-hub blade angle toward
%     radial. Aungier sec. 6.5: "The parameter, K, adjusts the hub blade
%     angle at midpassage to permit control over the blade rake angles.
%     The leading and trailing edge rake angles are set equal and opposite
%     in sign. If possible, these rake angles are held to less than 15 deg,
%     subject to limiting K to a maximum of 1."
%     'Krake','auto' bisects K for Aungier's equal-and-opposite criterion
%     (LE rake + TE rake = 0), over K in [-0.4, 1] per his K <= 1 limit,
%     skipping K values for which |beta_h| exceeds 85 deg. Because both
%     camberlines are anchored at theta = 0 at the leading edge in this
%     construction, the LE rake is identically zero, so the criterion
%     reduces to zero TE rake here. Achieved rake angles are reported and
%     checked against Aungier's 15 deg guidance.
%   * Blade wrap angles theta(zeta) on hub and shroud from the camberline
%     relation tan(beta) = r*dtheta/dm, integrated along each contour with
%     the blade angle taken at the same index zeta (thesis: blades are
%     straight-line elements connecting equal-zeta points on hub/shroud).
%     CORRECTED STATEMENT, 2026-12-27: this header used to claim equal
%     fractional meridional distance. That holds on the hub only; see F1.
%   * Blade thickness distribution: tB1 at the leading edge, growing
%     linearly to tB over the first 10% of meridional length, constant
%     after (thesis sec 3.1) -- exported as-is, see smoothstep note above.
%   * 3D camber curves (x,y,z) for one blade on hub and shroud; the blade
%     surface is the ruled surface between them (+/- half thickness normal
%     to camber for pressure/suction sides).
%
% IMPORTANT NOTE ON BLADE THICKNESS: inletDesign.tB1 is the thickness the
% blockage iteration CONVERGED on to match mass flow -- in 'blockage' mode
% it is a numerical matching variable, not a manufacturable thickness (it
% can come out fractions of a mm). For CAD, override 'tB1'/'tB2' with real
% design thicknesses; the defaults below use the converged value only so
% the geometry is self-consistent with the mass-flow match.
%
% Inputs
%   inletDesign  struct from impellerDesign.m
%   outer        struct from impellerOuterLoop.m
%   r2, r1h      tip / inlet hub radius [m]
%   phi          flow coefficient [-]
% Options (name/value)
%   'Krake'   rake parameter K in eq 3.39, numeric or 'auto'   (default 0)
%   'tB1'     LE blade thickness [m]     (default inletDesign.tB1 -- see note)
%   'tB2'     main blade thickness [m]   (default 2*tB1)
%   'Npts'    points per curve                                  (default 101)
%   'ExportDir' folder for CSV/txt export; '' disables export   (default 'CAD_export')
%   'Verbose'                                                    (default false)
%   'Stations' shroud points: 'rotatedX' (5 Dec) | 'arcLength'   (if omitted: 'rotatedX')
%              'arcLength' = equal fractions of meridional length on hub AND
%              shroud, Schiff App. B; the mid-passage area then uses the
%              shroud position and tangent at the same station (D1, F1)
%   'MidArea'  area held at mid passage: 'gross' (5 Dec) | 'net' (if omitted: 'gross')
%              The package always passes both (geometryArgs.m, cfg.opts.source).
%              'net' = Schiff eq (3.61), local blade metal removed with the
%              local blade angle, radius and thickness in Nchi steps (D1, F6)
%   'Nchi'     steps of (3.61) along the quasi-normal            (default 40)
%   'Flanks'   'normal' (default) or 'ruled'; only noted in geo.flanks, which
%              bladeSurface, impellerThroat and leadingEdgeIncidence read.
%              Contours, camber and thickness at hub and shroud do not change
%   'Quiet'    no console note                                   (default false)
%
% Output struct "geo": dzI, RC, L2, alphaC2h, b2geo, K, betaBarH,
%   hub_z/hub_r, shr_z/shr_r [m], gap [m], A_net/A_target [m^2] per station,
%   zeta, beta_h/beta_s [rad], theta_h/theta_s [rad], thick [m],
%   camber3D_hub/camber3D_shr (Npts x 3), s_hub/s_shr, TEwrapDiff [rad],
%   splineKnots (kept for compatibility: shroud start/mid/end points),
%   files (exported list)
%
% ITERATIONS
%   Shroud control point ('spline'): the distance d of the interior spline
%     point from the hub, moved until the area on the mid quasi-normal is
%     0.5*(A1 + A2). Start d = half the inlet height. Residual: area error,
%     tolerance 1e-10 m^2 (about 5e-6 %). Update: Newton-like step with an
%     approximate slope reduced by 1.2 for stability. At most 80 steps
%     (23 and 39 used). Reported in geo.shroudFit and, since the audit, in
%     design.converged.geom.
%   Rake parameter K ('auto'): 29-point scan of K in [-0.4, 1], then 60
%     bisections, on LE rake + TE rake = 0. Bisection because the function
%     is undefined where |beta_h| > 85 deg. If no bracket exists, K = 0,
%     geo.rakeFound = false and the gate rejects the design.
%
%   Hub angle at mid passage (only 'MidArea','net'): (3.61) needs it, it
%     follows from K, and K needs the shroud. Fixed point, start K = 0,
%     tolerance 1e-10 rad, at most 30 passes. geo.shroudFit.coupling.
%
% DEPARTURES FROM THE SOURCES FOUND IN THE 2026-12-27 AUDIT. These are the
% DEFAULTS; the source forms are the options 'Stations' and 'MidArea' above
% (decisions in docs/08, results in docs/11):
%   F1  With 'spline' the shroud points are NOT at equal meridional
%       fractions, although zeta labels them so (see clampedSpline3).
%       Index zeta = 0.10 is at 13.2 % of the shroud length. The blade
%       angle, the thickness ramp and the ruled lines all use zeta, so the
%       blade is built differently from Schiff p. 28, 33-34. It costs 6 to 11
%       points of throat margin. Hub points are equally spaced.
%   F5  tB2 = 2*tB1 and tB1 = 0.02*r2 have no published source. They are
%       engineering assumptions, and thicker than the published values
%       found (Casey & Robinson p. 649; NASA CR-134782 Fig 22).
%   F6  A_mid averages the inlet area WITHOUT blade metal and the exit area
%       WITH it; Schiff (3.61), p. 34, includes the metal at mid passage.
%       The passage is built too low; alone this costs 8 points of margin.

p = inputParser;
p.addParameter('Krake', 0);
p.addParameter('ShroudMethod', 'spline');   % 'spline' (default, Aungier literal) or 'offset'
p.addParameter('tB1', inletDesign.tB1);
p.addParameter('tB2', NaN);
p.addParameter('ThicknessLaw', 'schiff');   % 'schiff'|'tapered'|'naca66' -- see bladeThickness.m
p.addParameter('TaperRatio', 0.40);         % t_shroud/t_hub ('tapered')
p.addParameter('SplineM2', 'corrected');     % 'legacy' = 5 Dec spline (ER-17)
p.addParameter('LEfrac', 0.10);             % LE blend fraction
p.addParameter('TEfrac', 0);                % TE blend fraction ('tapered')
p.addParameter('Npts', 101);
p.addParameter('Stations', 'rotatedX');      % 'arcLength' = Schiff App. B (D1/F1)
p.addParameter('MidArea', 'gross');          % 'net' = Schiff eq (3.61)     (D1/F6)
p.addParameter('Nchi', 40);                  % increments of (3.61) along the quasi-normal
p.addParameter('Flanks', 'normal');          % 'ruled' = Aungier p. 146, Schiff p. 46
p.addParameter('Quiet', false);              % suppress the 'spline' note inside loops
p.addParameter('ExportDir', 'CAD_export');
p.addParameter('Verbose', false);
p.parse(varargin{:});
K_in   = p.Results.Krake;
shMeth = lower(p.Results.ShroudMethod);
tB1    = p.Results.tB1;
tB2    = p.Results.tB2;   if isnan(tB2), tB2 = 2*tB1; end
splineVar = p.Results.SplineM2;
thLaw  = p.Results.ThicknessLaw;
taperR = p.Results.TaperRatio;
LEfrac = p.Results.LEfrac;
TEfrac = p.Results.TEfrac;
Npts   = p.Results.Npts;
expDir = p.Results.ExportDir;
chatty = p.Results.Verbose;
stations = lower(p.Results.Stations);
midArea  = lower(p.Results.MidArea);
deg = pi/180;
if ~any(strcmp(stations, {'rotatedx','arclength'})) || ~any(strcmp(midArea, {'gross','net'}))
    error('impellerGeometry: Stations must be rotatedX|arcLength and MidArea gross|net.');
end
if strcmpi(shMeth, 'offset') && ~(strcmp(stations,'rotatedx') && strcmp(midArea,'gross'))
    error('impellerGeometry: Stations and MidArea apply to ShroudMethod = ''spline'' only.');
end

beta1h = inletDesign.beta1h;
beta1s = inletDesign.beta1s;
beta2  = outer.beta2;
ZI     = outer.ZI_round;
A2     = outer.A2;                       % geometric exit area (incl. lambda)
r1s    = inletDesign.r1s;

% ---------- 1) axial length (eq 3.40 / Aungier 6-3) ----------
dzI = 2*r2*(0.014 + 0.023*r2/r1h + 1.58*phi);

% ---------- 2) hub contour: circular arc (+ straight exit) ----------
% alphaC measured from the axial (z) direction; L1 = 0, alphaC1h = 0.
dX = dzI; dY = r2 - r1h;
alphaC2h = 90*deg;
% eq (3.43) with L1=0, alphaC1=0:  L2 = dY*sin(a2)/(1-cos(a2)) - dX
L2 = dY*sin(alphaC2h)/(1 - cos(alphaC2h)) - dX;
if L2 < 0
    % reduce alphaC2h until L2 = 0:  cot(a/2) = dX/dY  (mixed-flow impeller)
    alphaC2h = 2*atan(dY/dX);
    L2 = 0;
end
RC = (dX - L2*cos(alphaC2h))/sin(alphaC2h);       % from eq (3.41)
XC = 0;                                            % eq (3.44), L1=0, aC1=0
YC = r1h + RC;                                     % eq (3.45)
s_hub = RC*alphaC2h + L2;

hub_z = zeros(Npts,1); hub_r = zeros(Npts,1);
nrm_z = zeros(Npts,1); nrm_r = zeros(Npts,1);      % hub unit normal toward shroud
for i = 1:Npts
    s = s_hub*(i-1)/(Npts-1);
    if s <= RC*alphaC2h
        t = s/RC;
        hub_z(i) = XC + RC*sin(t);
        hub_r(i) = YC - RC*cos(t);
        nrm_z(i) = -sin(t);
        nrm_r(i) =  cos(t);
    else
        ds = s - RC*alphaC2h;
        hub_z(i) = XC + RC*sin(alphaC2h) + ds*cos(alphaC2h);
        hub_r(i) = YC - RC*cos(alphaC2h) + ds*sin(alphaC2h);
        nrm_z(i) = -sin(alphaC2h);
        nrm_r(i) =  cos(alphaC2h);
    end
end
% endpoint guard
assert(abs(hub_z(end)-dzI) < 1e-9 && abs(hub_r(end)-r2) < 1e-9, ...
    'impellerGeometry: hub contour endpoint mismatch -- construction bug.');

% ---------- 2b) blade thickness distribution ----------
% Computed BEFORE the shroud contour because the passage blockage terms
% below consume it. See bladeThickness.m for the laws, their sources and
% the documented Casey & Robinson example discrepancy.
zeta = linspace(0,1,Npts).';
thDist = bladeThickness(zeta, thLaw, ...
                        'tB1',        tB1, ...
                        'tB2',        tB2, ...
                        'TaperRatio', taperR, ...
                        'LEfrac',     LEfrac, ...
                        'TEfrac',     TEfrac, ...
                        'r1h',        r1h, ...
                        'r1s',        r1s);
% Span-effective thickness drives every blockage term: for a linear
% spanwise taper the metal area across a gap g is exactly g*(t_h+t_s)/2.
tB_eff = thDist.eff;
tB1_eff = tB_eff(1);
tB2_eff = tB_eff(end);

% ---------- 3) shroud contour ----------
betaBar1 = 0.5*(beta1h + beta1s);
g0 = r1s - r1h;
A1eff = pi*(r1s^2 - r1h^2) - ZI*tB1_eff*g0/cos(betaBar1);  % blocked inlet area
A1geo = pi*(r1s^2 - r1h^2);
b2_360 = A2/(2*pi*r2 - ZI*tB2_eff/cos(beta2));            % eq (3.60)

shr_z = zeros(Npts,1); shr_r = zeros(Npts,1);
gap   = zeros(Npts,1); A_target = zeros(Npts,1);

shroudFit = struct('converged', true, 'iters', 0, 'residual', 0);   % 'offset' is closed form
switch shMeth
case 'offset'
    % Linear net-area law enforced at EVERY hub-normal station (see header).
    for i = 1:Npts
        f = (i-1)/(Npts-1);
        A_lin = A1eff + (A2 - A1eff)*f;
        betaBar_f = betaBar1 + f*(beta2 - betaBar1);
        if strcmpi(thLaw,'schiff')
            % Preserve the original C1 smoothstep blend here: the thesis's
            % piecewise-linear ramp has a slope break at zeta = LEfrac which
            % otherwise imprints a ~3.4 deg tangency kink on the contour.
            % 'tapered' needs no such patch -- its elliptical LE blend is
            % already smooth, so the law's own thickness is used directly.
            x = min(f/LEfrac, 1);
            tB_f = 0.5*(1 + thDist.taperRatio) * ...
                   (tB1 + (tB2 - tB1)*(3*x^2 - 2*x^3));
        else
            tB_f = tB_eff(i);
        end
        aq = pi*nrm_r(i);
        bq = 2*pi*hub_r(i) - ZI*tB_f/cos(betaBar_f);
        cq = -A_lin;
        if bq <= 0
            error('impellerGeometry: blade metal blockage exceeds local circumference -- check ZI/tB2.');
        end
        if abs(aq) < 1e-12
            g = -cq/bq;
        else
            g = (-bq + sqrt(bq^2 - 4*aq*cq))/(2*aq);
        end
        gap(i) = g;
        shr_z(i) = hub_z(i) + g*nrm_z(i);
        shr_r(i) = hub_r(i) + g*nrm_r(i);
        A_target(i) = A_lin;
    end
    b2geo = gap(end);
    assert(abs(b2geo - b2_360) < 1e-9, ...
        'impellerGeometry: exit width does not reproduce eq 3.60 -- construction bug.');

    % Fold check. The offset construction can drive the shroud station
    % BACKWARDS in z when the hub normal rotates faster than the area
    % schedule contracts the gap. The meridional curve then doubles back on
    % itself and any CAD import renders the reversal as a spike. Warn here
    % rather than silently exporting a folded contour.
    nRev = sum(diff(shr_z) < 0);
    if nRev > 0
        warning(['impellerGeometry: ShroudMethod=''offset'' produced %d z-reversal(s) ' ...
                 'in the shroud contour -- the meridional curve folds back and will ' ...
                 'import as a spike. Use ShroudMethod=''spline'' for CAD export.'], nRev);
    end

case 'spline'
    % Aungier's literal three-point cubic spline (secs 6.5 / 7.2), with the
    % eq (7-34) obliquity correction applied to the mid-passage
    % quasi-normal area. Area is controlled at the eye, midpassage and tip
    % ONLY -- see header for Aungier's own caveat about this construction.
    P1 = [0, r1s];  P3 = [dzI - b2_360, r2];
    aC1s = 0;  aC3s = 90*deg;
    c45 = cos(45*deg);
    rotF  = @(P)[ (P(1)+P(2))*c45, (P(2)-P(1))*c45 ];
    irotF = @(Q)[ (Q(1)-Q(2))*c45, (Q(1)+Q(2))*c45 ];
    mkSpline = @(P2) clampedSpline3(P1,P2,P3,aC1s,aC3s,rotF,irotF,Npts,deg,splineVar,stations);   % ER-17, D1

    ih = round((Npts+1)/2);
    beta_sMid = beta1s + (beta2 - beta1s)*(3*zeta.^2 - 2*zeta.^3);     % eq (3.34)
    Hm = [hub_z(ih), hub_r(ih)];  nh = [nrm_z(ih), nrm_r(ih)];
    aHc = atan2(nrm_r(ih), nrm_z(ih)) - 90*deg;     % hub contour angle
    if strcmp(midArea, 'gross')
        A_mid = 0.5*(A1geo + A2);       % 5 Dec: gross inlet, net exit, gross passage
    else
        % Net areas throughout: inlet net of leading-edge metal (the area
        % the inlet march sized, m/(rho1 Cm1)), exit A2 already net of blade
        % metal, linear in between (Schiff p. 34).
        A_mid = inletDesign.state.A1_eff + (A2 - inletDesign.state.A1_eff)*zeta(ih);
    end
    % 'net' needs the hub blade angle at mid passage, which follows from the
    % rake balance (K), which needs the shroud. Fixed point on that angle.
    [~, bbMid] = hubBetaAt(0, beta1h, beta2, zeta);
    couple = struct('converged', true, 'iters', 1, 'residual', 0);
    for kp = 1:30
    d = 0.5*(r1s - r1h);
    for it = 1:80
        [pts, ~, angS] = mkSpline(Hm + d*nh);
        if strcmp(stations, 'rotatedx')
            seg = hypot(diff(pts(:,1)), diff(pts(:,2)));
            sa  = [0; cumsum(seg)];
            Sm  = interp1(sa, pts, 0.5*sa(end));
            js  = max(2, round(0.5*(Npts)));
            aSc = atan2(pts(js,2)-pts(js-1,2), pts(js,1)-pts(js-1,1));
        else
            Sm  = pts(ih,:);            % position and tangent at the SAME
            aSc = angS(ih);             % arc-length station (decision D1)
        end
        dv  = Sm - Hm;  aQN = atan2(dv(2), dv(1));
        eps_h = aQN - (aHc + 90*deg);
        eps_s = aQN - (aSc + 90*deg);
        epsb  = 0.5*(eps_h + eps_s);              % eq (7-34) obliquity
        ell   = hypot(dv(1), dv(2));
        if strcmp(midArea, 'gross')
            A_qn  = pi*(Hm(2) + Sm(2))*ell*cos(epsb); % obliquity-corrected
        else
            A_qn  = netQuasiNormalArea(Hm(2), Sm(2), ell, epsb, bbMid, beta_sMid(ih), ...
                                       thDist.hub(ih), thDist.shr(ih), ZI, p.Results.Nchi);
        end
        err   = A_qn - A_mid;
        shroudFit = struct('converged', abs(err) < 1e-10, 'iters', it, 'residual', err);
        if shroudFit.converged, break; end
        d = d - err/(pi*(Hm(2)+Sm(2))*1.2);
        d = max(d, 1e-4);
    end
    if strcmp(midArea, 'gross'), break; end
    Kp = rakeParameter(K_in, hub_z, hub_r, pts(:,1), pts(:,2), beta1h, beta2, ...
                       beta1s + (beta2 - beta1s)*(3*zeta.^2 - 2*zeta.^3), zeta);
    [bhp, ~] = hubBetaAt(Kp, beta1h, beta2, zeta);
    couple = struct('converged', abs(bhp(ih) - bbMid) < 1e-10, 'iters', kp, ...
                    'residual', bhp(ih) - bbMid);
    bbMid = bhp(ih);
    if couple.converged, break; end
    end
    shroudFit.coupling  = couple;
    shroudFit.converged = shroudFit.converged && couple.converged;
    shroudFit.A_target  = A_mid;
    shroudFit.epsMid    = epsb;
    shr_z = pts(:,1);  shr_r = pts(:,2);
    for i = 1:Npts
        f = (i-1)/(Npts-1);
        gap(i) = hypot(shr_z(i)-hub_z(i), shr_r(i)-hub_r(i));
        A_target(i) = A1geo + (A2 - A1geo)*f;
    end
    b2geo = b2_360;
    if ~p.Results.Quiet
    fprintf(['impellerGeometry: NOTE ShroudMethod=''spline'' (default) controls\n' ...
             'passage area at three stations only, per Aungier sec. 6.5. Check\n' ...
             'passage_area_distribution.csv for the area error between them;\n' ...
             '''offset'' enforces the linear law exactly but can fold (see header).\n']);
    end

otherwise
    error('impellerGeometry: ShroudMethod must be ''offset'' or ''spline''.');
end

assert(abs(shr_z(1)) < 1e-6 && abs(shr_r(1) - r1s) < 1e-6, ...
    'impellerGeometry: shroud inlet anchor check FAILED.');
if any(diff(shr_r) < -1e-12) || any(diff(shr_z) < -1e-12)
    warning('impellerGeometry: shroud contour non-monotonic -- inspect geometry.');
end
seg = hypot(diff(shr_z), diff(shr_r));
s_shr = sum(seg);

% Aungier sec. 6.5 constraint: average passage width-to-curvature-radius
% ratio b/Rc must not exceed 0.5 (else a mixed-flow design is required).
bRc = mean(gap)/RC;
if bRc > 0.5
    warning(['impellerGeometry: b/Rc = %.3f exceeds Aungier''s 0.5 limit -- ' ...
             'a mixed-flow design is indicated for this flow coefficient.'], bRc);
end

% ---------- 4) blade angle distributions (eqs 3.34-3.39, corrected A) ----------
beta_s = beta1s + (beta2 - beta1s)*(3*zeta.^2 - 2*zeta.^3); % eq (3.34)

[K, rakeFound] = rakeParameter(K_in, hub_z, hub_r, shr_z, shr_r, beta1h, beta2, beta_s, zeta);
if K > 1
    warning('impellerGeometry: K = %.3f exceeds Aungier''s maximum of 1.', K);
end
[beta_h, betaBarH] = hubBetaAt(K, beta1h, beta2, zeta);
% boundary-condition asserts (guards the corrected coefficients)
assert(abs(beta_h(1)-beta1h) < 1e-9 && abs(beta_h(end)-beta2) < 1e-9, ...
    'impellerGeometry: hub blade cubic endpoint check FAILED.');
[~,imid] = min(abs(zeta-0.5));
assert(abs(beta_h(imid)-betaBarH) < 1e-6, ...
    'impellerGeometry: hub blade cubic midpoint check FAILED.');
if max(abs(beta_h)) > 85*deg
    warning('impellerGeometry: |beta_h| exceeds 85 deg mid-span (K=%.3f) -- wrap angles unreliable.', K);
end

% ---------- 5) wrap angles ----------
theta_h = wrapAngle(hub_z, hub_r, beta_h);
theta_s = wrapAngle(shr_z, shr_r, beta_s);
TEwrapDiff = theta_h(end) - theta_s(end);
rakeLE = theta_h(1)   - theta_s(1);
rakeTE = theta_h(end) - theta_s(end);
if max(abs([rakeLE rakeTE])) > 15*deg
    warning(['impellerGeometry: rake angle %.1f deg exceeds Aungier''s 15 deg ' ...
             'guidance -- an unacceptable rake angle can invalidate the ' ...
             'preliminary design.'], max(abs([rakeLE rakeTE]))/deg);
end

% ---------- 6) thickness distribution (computed in 2b) ----------
thick     = thDist.eff;      % span-effective, kept for backward compatibility
thick_hub = thDist.hub;
thick_shr = thDist.shr;

% ---------- 7) 3D camber curves (one blade) ----------
camber3D_hub = [hub_r.*cos(theta_h), hub_r.*sin(theta_h), hub_z];
camber3D_shr = [shr_r.*cos(theta_s), shr_r.*sin(theta_s), shr_z];

% ---------- pack ----------
geo.dzI = dzI;  geo.RC = RC;  geo.L2 = L2;  geo.alphaC2h = alphaC2h;
geo.shroudFit = shroudFit;           % mid-passage area iteration [m^2]
geo.rakeFound = rakeFound;           % false: no K balances the rake, K = 0 used
geo.b2geo = b2geo;  geo.K = K;  geo.betaBarH = betaBarH;
geo.zeta = zeta;
geo.hub_z = hub_z;  geo.hub_r = hub_r;  geo.s_hub = s_hub;
geo.shr_z = shr_z;  geo.shr_r = shr_r;  geo.s_shr = s_shr;
geo.gap = gap;  geo.A_target = A_target;  geo.A1eff = A1eff;
geo.beta_h = beta_h;  geo.beta_s = beta_s;
geo.theta_h = theta_h;  geo.theta_s = theta_s;
geo.TEwrapDiff = TEwrapDiff;
geo.rakeLE = rakeLE;  geo.rakeTE = rakeTE;  geo.bRc = bRc;
geo.shroudMethod = shMeth;  geo.stations = stations;  geo.midArea = midArea;
geo.ZI = ZI;  geo.beta1h = beta1h;  geo.beta1s = beta1s;
geo.thick = thick;  geo.tB1 = tB1;  geo.tB2 = tB2;
geo.thick_hub = thick_hub;  geo.thick_shr = thick_shr;
geo.thickness = thDist;      % full law struct: law, taperRatio, A, FtFu, dU2
geo.camber3D_hub = camber3D_hub;  geo.camber3D_shr = camber3D_shr;
% kept for backward compatibility with existing prints: start/mid/end
imidc = round((Npts+1)/2);
geo.splineKnots = [shr_z(1), shr_r(1); shr_z(imidc), shr_r(imidc); shr_z(end), shr_r(end)];
geo.files = {};

% ---------- export ----------
if ~isempty(expDir)
    if ~exist(expDir, 'dir'), mkdir(expDir); end
    geo.files{end+1} = writeCSV(fullfile(expDir,'hub_contour.csv'), ...
        {'z_mm','r_mm'}, [hub_z, hub_r]*1000);
    geo.files{end+1} = writeCSV(fullfile(expDir,'shroud_contour.csv'), ...
        {'z_mm','r_mm'}, [shr_z, shr_r]*1000);
    % achieved area alongside the target, so a schedule violation is visible
    A_ach = zeros(Npts,1);
    for kk = 1:Npts
        A_ach(kk) = pi*(hub_r(kk) + shr_r(kk))*gap(kk);
    end
    geo.files{end+1} = writeCSV(fullfile(expDir,'passage_area_distribution.csv'), ...
        {'frac','gap_mm','A_target_mm2','A_achieved_mm2','dev_pct'}, ...
        [zeta, gap*1000, A_target*1e6, A_ach*1e6, 100*(A_ach-A_target)./A_target]);
    geo.files{end+1} = writeCSV(fullfile(expDir,'blade_camber_hub.csv'), ...
        {'zeta','z_mm','r_mm','beta_deg','theta_deg','x_mm','y_mm','thickness_mm'}, ...
        [zeta, hub_z*1000, hub_r*1000, beta_h/deg, theta_h/deg, ...
         camber3D_hub(:,1)*1000, camber3D_hub(:,2)*1000, thick_hub*1000]);
    geo.files{end+1} = writeCSV(fullfile(expDir,'blade_camber_shroud.csv'), ...
        {'zeta','z_mm','r_mm','beta_deg','theta_deg','x_mm','y_mm','thickness_mm'}, ...
        [zeta, shr_z*1000, shr_r*1000, beta_s/deg, theta_s/deg, ...
         camber3D_shr(:,1)*1000, camber3D_shr(:,2)*1000, thick_shr*1000]);

    fpar = fullfile(expDir,'impeller_CAD_parameters.txt');
    fid = fopen(fpar,'w');
    fprintf(fid,'IMPELLER CAD PARAMETERS (Schiff/LURC preliminary design)\n');
    fprintf(fid,'Units: mm, deg unless noted. z measured from impeller eye.\n');
    fprintf(fid,'Angle convention: beta from meridional, NEGATIVE = backsweep;\n');
    fprintf(fid,'theta wrap NEGATIVE = against rotation direction.\n\n');
    fprintf(fid,'Blade count ZI            : %d\n', ZI);
    fprintf(fid,'Tip radius r2             : %.4f mm\n', r2*1000);
    fprintf(fid,'Inlet hub radius r1h      : %.4f mm\n', r1h*1000);
    fprintf(fid,'Inlet shroud radius r1s   : %.4f mm\n', r1s*1000);
    fprintf(fid,'Axial length dzI (eye-tip): %.4f mm\n', dzI*1000);
    fprintf(fid,'Tip width b2 (geometric)  : %.4f mm  (== eq 3.60 by construction)\n', b2geo*1000);
    fprintf(fid,'Hub arc radius RC         : %.4f mm, center (z,r) = (%.4f, %.4f)\n', RC*1000, XC*1000, YC*1000);
    fprintf(fid,'Hub exit segment L2       : %.4f mm at %.2f deg from axial\n', L2*1000, alphaC2h/deg);
    fprintf(fid,'Shroud construction       : %s\n', shMeth);
    fprintf(fid,'  (''spline'' = Aungier 3-pt cubic, area set at eye/mid/tip;\n');
    fprintf(fid,'   ''offset'' = linear net-area law enforced at every station)\n');
    fprintf(fid,'Rake LE / TE              : %.3f / %.3f deg (Aungier: |rake| < 15)\n', rakeLE/deg, rakeTE/deg);
    fprintf(fid,'b/Rc                      : %.3f (Aungier limit 0.5)\n', bRc);
    fprintf(fid,'                            A1eff = %.1f mm^2 -> A2 = %.1f mm^2\n', A1eff*1e6, A2*1e6);
    fprintf(fid,'                            (use shroud_contour.csv points directly)\n');
    fprintf(fid,'Passage gap               : %.3f mm inlet -> %.3f mm exit (min %.3f mm)\n', ...
        gap(1)*1000, gap(end)*1000, min(gap)*1000);
    fprintf(fid,'beta1h / beta1s / beta2   : %.3f / %.3f / %.3f deg\n', beta1h/deg, beta1s/deg, beta2/deg);
    fprintf(fid,'Rake parameter K          : %.4f  (betaBarH = %.3f deg)\n', K, betaBarH/deg);
    fprintf(fid,'TE wrap difference        : %.3f deg (hub minus shroud)\n', TEwrapDiff/deg);
    fprintf(fid,'Wrap: hub %.2f deg, shroud %.2f deg (LE -> TE)\n', theta_h(end)/deg, theta_s(end)/deg);
    fprintf(fid,'Thickness law             : %s\n', thDist.law);
    fprintf(fid,'  LE tB1 / main tB2       : %.4f / %.4f mm (LE blend over %.0f%% of meridional length)\n', ...
            tB1*1000, tB2*1000, thDist.LEfrac*100);
    if thDist.taperRatio < 1
        fprintf(fid,'  Spanwise taper          : t_shroud/t_hub = %.2f (Casey & Robinson eq 19.1)\n', thDist.taperRatio);
        fprintf(fid,'  Hub  thickness LE -> TE : %.4f -> %.4f mm\n', thDist.hub(1)*1000, thDist.hub(end)*1000);
        fprintf(fid,'  Shr  thickness LE -> TE : %.4f -> %.4f mm\n', thDist.shr(1)*1000, thDist.shr(end)*1000);
        if ~isnan(thDist.FtFu)
            fprintf(fid,'  Root force Ft/Fu        : %.3f (eq 19.3; taper gradient A = %+.4f)\n', ...
                    thDist.FtFu, thDist.A);
            fprintf(fid,'  Tip-speed margin gain   : %+.1f%% at fixed root stress (eq 19.6)\n', thDist.dU2*100);
        end
    else
        fprintf(fid,'  Spanwise                : UNIFORM hub to shroud\n');
    end
    fprintf(fid,'  NOTE thickness columns in blade_camber_hub.csv and\n');
    fprintf(fid,'  blade_camber_shroud.csv are per-section and may differ.\n');
    fprintf(fid,'\nBlade surfaces: ruled between equal-zeta points of the hub and\n');
    fprintf(fid,'shroud camber curves (blade_camber_*.csv); offset +/- thickness/2\n');
    fprintf(fid,'normal to camber for pressure/suction sides. Pattern ZI blades\n');
    fprintf(fid,'circularly about the z axis.\n');
    fclose(fid);
    geo.files{end+1} = fpar;
end

if ~any(strcmp(p.Results.Flanks, {'normal','ruled'})), error('impellerGeometry: Flanks must be normal or ruled.'); end
if strcmp(p.Results.Flanks, 'ruled'), geo.flanks = 'ruled'; end     % no field in the default case: same struct as before

if chatty
    fprintf('impellerGeometry: dzI=%.2f mm RC=%.2f mm L2=%.2f mm b2geo=%.3f mm K=%.4f TEwrap=%.2f deg gap %.2f->%.2f mm\n', ...
        dzI*1000, RC*1000, L2*1000, b2geo*1000, K, TEwrapDiff/deg, gap(1)*1000, gap(end)*1000);
end

% ---------- helpers ----------
    function fn = writeCSV(fn, headers, data)
        fidc = fopen(fn,'w');
        fprintf(fidc,'%s', strjoin(headers,','));
        fprintf(fidc,'\n');
        fmt = [repmat('%.6f,',1,size(data,2)-1) '%.6f\n'];
        fprintf(fidc, fmt, data.');
        fclose(fidc);
    end
end

% ======================================================================
function [bh, bbh] = hubBetaAt(K, beta1h, beta2, zeta)
% Hub blade angle, eqs (3.35)-(3.39) with the corrected A (see header).
bbh = K*(pi/2) + (1-K)*(beta2 + beta1h)/2;          % eq (3.39)
Ac = -4*(beta2 - 2*bbh + beta1h);                   % CORRECTED (3.36)
Bc = 11*beta2 - 16*bbh + 5*beta1h;                  % eq (3.37)
Cc = -6*beta2 + 8*bbh - 2*beta1h;                   % eq (3.38)
bh = beta1h + Ac*zeta + Bc*zeta.^2 + Cc*zeta.^3;    % eq (3.35)
end

% ======================================================================
function [K, found] = rakeParameter(K_in, hub_z, hub_r, shr_z, shr_r, beta1h, beta2, beta_s, zeta)
% Rake parameter K: given, or 'auto' = LE rake + TE rake = 0 (Aungier 2000
% sec 6.5: equal and opposite). Rake is measured as the tangential (wrap)
% offset between the hub and shroud camberlines.
found = true;
if ~(ischar(K_in) || isstring(K_in)), K = K_in; return; end
th_s = wrapAngle(shr_z, shr_r, beta_s);
f = @(K) rakeSum(K, hub_z, hub_r, th_s, beta1h, beta2, zeta);
Ks = linspace(-0.4, 1.0, 29);      % Aungier: K limited to a max of 1
vals = arrayfun(f, Ks);
idx = find(~isnan(vals(1:end-1)) & ~isnan(vals(2:end)) & ...
           vals(1:end-1).*vals(2:end) <= 0, 1);
if isempty(idx)
    warning('impellerGeometry: no valid K in [-0.4,1] balances LE/TE rake; using K = 0.');
    K = 0;  found = false;
    return
end
lo = Ks(idx); hi = Ks(idx+1);
for it = 1:60
    mid = 0.5*(lo+hi);
    if f(lo)*f(mid) <= 0, hi = mid; else, lo = mid; end
end
K = 0.5*(lo+hi);
end

% ======================================================================
function s = rakeSum(K, hub_z, hub_r, th_s, beta1h, beta2, zeta)
bh = hubBetaAt(K, beta1h, beta2, zeta);
if max(abs(bh)) > 85*pi/180, s = NaN; return; end
th_h = wrapAngle(hub_z, hub_r, bh);
s = (th_h(1) - th_s(1)) + (th_h(end) - th_s(end));
end

% ======================================================================
function th = wrapAngle(cz, cr, bspan)
% theta(zeta) = int tan(beta)/r dm, trapezoid on the contour points.
dm = hypot(diff(cz), diff(cr));
rm = 0.5*(cr(2:end) + cr(1:end-1));
bm = 0.5*(bspan(2:end) + bspan(1:end-1));
th = [0; cumsum(tan(bm)./rm.*dm)];
end

% ======================================================================
function A = netQuasiNormalArea(rh, rs, ell, epsb, bh, bs, th, ts, Z, n)
% Annulus area net of blade metal on one quasi-normal, Schiff eqs (3.61),
% (3.62), (3.63), p. 34-35:
%   A = sum (chi_i+1 - chi_i) (2 pi r_i - Z t/cos(beta_i)) cos(eps)
% with radius, blade angle and thickness at the middle of each increment.
f = ((1:n) - 0.5)/n;
A = sum(2*pi*(rh + (rs - rh)*f) - Z*(th + (ts - th)*f)./cos(bh + (bs - bh)*f))*ell/n*cos(epsb);
end
