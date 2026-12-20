function th = bladeThickness(zeta, law, varargin)
% BLADETHICKNESS  Blade thickness distribution laws for the impeller.
%
% Returns thickness normal to the camber line at the hub and shroud
% sections, plus the span-effective thickness used for passage blockage,
% and (where geometry is supplied) the root-force reduction the taper buys.
%
%   th = bladeThickness(zeta, 'tapered', 'tB1',0.4e-3, 'tB2',1.2e-3, ...
%                       'TaperRatio',0.4, 'r1h',0.012, 'r1s',0.0318)
%
% ===================== WHICH LAW, AND WHY =============================
% Three laws are provided. The default is 'schiff' so existing results are
% reproduced bit-for-bit; 'tapered' is the RECOMMENDED law for new work.
%
% 'schiff'  (default -- backward compatible)
%     Streamwise: t = tB1 at the leading edge rising linearly to tB2 over
%     the first LEfrac of meridional length, constant thereafter.
%     Spanwise:   UNIFORM hub to shroud.
%     Source: Schiff thesis sec. 3.1 -- "the blade thickness are assumed to
%     be equally thick in the hub to shroud direction, but have a thinner
%     leading edge than trailing edge. The leading edge thickness is set to
%     increase linearly until 10% of the meridional passage length, from
%     which point the thickness are held constant."
%     Endorsed in general form by Aungier (2000) sec. 7.5: "it is best to
%     provide the capability to impose a leading edge taper on the base tb
%     distribution supplied by one of the curve forms over a specified
%     distance."
%     WEAKNESS: the spanwise-uniform assumption is the structurally wrong
%     choice for a rotating blade -- see 'tapered'. The linear ramp also
%     has a slope discontinuity at zeta = LEfrac, which propagates into the
%     contour when the thickness feeds the area-law shroud construction.
%
% 'tapered'  (RECOMMENDED)
%     Streamwise: elliptical leading-edge blend over LEfrac (C1-continuous,
%     so no slope break), constant through the mid-passage, optional
%     elliptical trailing-edge blend over TEfrac down to TEfrac_t*tB2 --
%     never to zero, because a rotating blade needs a finite trailing edge
%     and because the tip blockage term of eq (3.60) depends on it.
%     Spanwise:   LINEAR taper, thick at the hub, thin at the shroud, per
%     Casey & Robinson (2021) eq (19.1):
%           t = t_h + A (r - r_h),   A = (t_c - t_h)/(r_c - r_h)
%     Rationale, same source sec. 19.4.1: the centrifugal root force is
%     eq (19.2) dF = rho*omega^2*r*t*h*dr, so metal carried near the shroud
%     is the most expensive -- it sits at large radius and must be held by
%     the root. Tapering therefore cuts root force and stress
%     (eq 19.6, sigma_h = Ft/(h*t_h)) at essentially no aerodynamic cost,
%     while also reducing shroud-end blockage where the relative Mach
%     number is highest. Sec. 19.9 adds the vibration lever: "the effect of
%     increasing the thickness of the blade by 10% is to increase all the
%     natural frequencies by 10%", and the thickness distribution is what
%     places the first flap mode clear of 1EO.
%     Spanwise taper is ALSO what Casey & Robinson sec. 14.5.2 describes as
%     standard practice: "the hub and shroud blade sections are defined as
%     distributions of blade camber angles and thickness normal to the
%     camber line".
%
% 'naca66'   (available, but READ THIS)
%     Aungier (2000) eqs (9-30) and (9-31), the analytic fit to the
%     NACA 66-006 profile.
%     *** SCOPE WARNING *** These equations appear in Aungier CHAPTER 9,
%     "Vaned Diffuser Design", sec. 9.6, and are presented there as one of
%     two vane thickness choices for a VANED DIFFUSER -- not for impeller
%     blades. Aungier's own impeller blade-surface construction (sec. 7.5)
%     uses a base curve-form thickness with a leading-edge taper, i.e. the
%     'schiff'/'tapered' family. Citing 9-30/9-31 for an impeller blade
%     misattributes the source. Two further objections on the physics:
%       (i)  the profile closes to ~t0 at BOTH ends, so the trailing edge
%            goes knife-thin -- wrong for a rotating blade, and it makes
%            the eq (3.60) tip blockage term collapse;
%       (ii) Aungier reports that for the diffusers he tested, airfoil vs
%            constant-thickness made no measurable performance difference,
%            so he selects on "manufacturing cost, stress levels and
%            vibration considerations" -- none of which favour it here.
%     It is implemented for completeness and comparison only, and emits a
%     warning when selected.
% ======================================================================
%
% ================== SOURCE DISCREPANCY (documented) ===================
% Casey & Robinson sec. 19.4.1 works an example: t_h/r2 = 0.03 tapering to
% t_c/r2 = 0.01, with r_h/r2 = 0.25 and r_c/r2 = 0.65. Verified here:
%   - the stated taper gradient A = -0.05 is reproduced exactly;
%   - eq (19.3) as printed is reproduced exactly by integrating eq (19.2)
%     symbolically (the printed closed form reads "2*rc^2" where "2*rc^3"
%     is required -- a typesetting/OCR artifact, confirmed by matching the
%     printed antiderivative term-by-term);
%   - BUT the printed force values (Fu = 0.285, Ft = 0.12094, "the tapered
%     blade has a radial force that is 42% of the uniform thickness blade")
%     do NOT follow from those equations with those example values. The
%     integral gives Ft/Fu = 61.7% for that geometry. The printed pair is
%     self-consistent with each other (0.12094/0.285 = 42.4%), so the
%     discrepancy sits between the example's force magnitudes and the
%     equations, not within either.
% This function therefore COMPUTES the ratio from eq (19.1)-(19.3) and
% reports it, rather than quoting 42%. The qualitative conclusion -- taper
% lowers root force -- is unaffected and holds in both readings.
% ======================================================================
%
% Inputs
%   zeta   (N x 1) dimensionless meridional distance, 0 at LE, 1 at TE
%   law    'schiff' | 'tapered' | 'naca66'
%
% Options (name/value)
%   'tB1'         leading-edge thickness [m]                (required)
%   'tB2'         main / maximum thickness [m]              (default 2*tB1)
%   'TaperRatio'  shroud thickness / hub thickness, in (0,1]
%                 ('tapered' only)                          (default 0.40,
%                 i.e. the shroud section is 40% of the hub thickness. The
%                 Casey & Robinson example uses 1/3; 0.3-0.5 is the usual
%                 band. Set 1.0 to disable spanwise taper.)
%   'LEfrac'      meridional fraction over which the LE blend acts
%                                                            (default 0.10)
%   'TEfrac'      meridional fraction of the TE blend, 0 disables
%                 ('tapered' only)                           (default 0)
%   'TEthick'     TE thickness as a fraction of tB2, if TEfrac > 0
%                                                            (default 0.70)
%   't0'          LE/TE radius influence in eq (9-30), 'naca66' only
%                                                            (default 0.05)
%   'r1h','r1s'   inducer hub and shroud radii [m] -- supply to get the
%                 root-force metrics (eq 19.3-19.6)          (default NaN)
%
% Output struct "th"
%   hub, shr   (N x 1) thickness normal to camber at each section [m]
%   eff        (N x 1) span-effective thickness for passage blockage [m].
%              For a linear spanwise taper the metal area across a gap g is
%              exactly g*(t_hub + t_shr)/2, so eff is that arithmetic mean
%              -- exact, not an approximation, for 'schiff' and 'tapered'.
%   law, taperRatio, LEfrac, TEfrac
%   A          spanwise taper gradient, eq (19.1) [-]  (NaN if no taper)
%   FtFu       root force ratio Ft/Fu from eq (19.3)   (NaN if radii absent)
%   dU2        fractional tip-speed gain at fixed root stress, sqrt(Fu/Ft)-1

p = inputParser;
p.addParameter('tB1',        NaN);
p.addParameter('tB2',        NaN);
p.addParameter('TaperRatio', 0.40);
p.addParameter('LEfrac',     0.10);
p.addParameter('TEfrac',     0);
p.addParameter('TEthick',    0.70);
p.addParameter('t0',         0.05);
p.addParameter('r1h',        NaN);
p.addParameter('r1s',        NaN);
p.parse(varargin{:});
tB1    = p.Results.tB1;
tB2    = p.Results.tB2;    if isnan(tB2), tB2 = 2*tB1; end
tr     = p.Results.TaperRatio;
LEf    = p.Results.LEfrac;
TEf    = p.Results.TEfrac;
TEt    = p.Results.TEthick;
t0     = p.Results.t0;
r1h    = p.Results.r1h;
r1s    = p.Results.r1s;

if nargin < 2 || isempty(law), law = 'schiff'; end
if isnan(tB1) || tB1 <= 0
    error('bladeThickness: ''tB1'' must be a positive thickness [m].');
end
if tB2 <= 0
    error('bladeThickness: ''tB2'' must be positive.');
end
if tr <= 0 || tr > 1
    error('bladeThickness: ''TaperRatio'' must be in (0,1] (got %g).', tr);
end
if LEf <= 0 || LEf >= 1
    error('bladeThickness: ''LEfrac'' must be in (0,1) (got %g).', LEf);
end
if TEf < 0 || TEf >= 1 || (TEf > 0 && LEf + TEf >= 1)
    error('bladeThickness: ''TEfrac'' must be >= 0 with LEfrac + TEfrac < 1.');
end

zeta = zeta(:);

% ---------------- streamwise distribution, hub section ----------------
switch lower(law)

    case 'schiff'
        % thesis sec. 3.1: linear LE ramp, then constant
        tHub = tB1 + (tB2 - tB1)*min(zeta/LEf, 1);
        taperRatio = 1;                     % spanwise uniform

    case 'tapered'
        % elliptical LE blend: t = tB1 + (tB2-tB1)*sqrt(1-(1-x)^2), x=zeta/LEf
        % C1 at the LE in the sense that the surface meets the camber line
        % with finite radius; no slope break at zeta = LEfrac.
        tHub = tB2*ones(size(zeta));
        iLE = zeta < LEf;
        x = zeta(iLE)/LEf;
        tHub(iLE) = tB1 + (tB2 - tB1).*sqrt(max(1 - (1 - x).^2, 0));
        if TEf > 0
            % elliptical TE blend down to TEt*tB2 (never to zero)
            iTE = zeta > (1 - TEf);
            y = (zeta(iTE) - (1 - TEf))/TEf;
            tTE = TEt*tB2;
            tHub(iTE) = tTE + (tB2 - tTE).*sqrt(max(1 - y.^2, 0));
        end
        taperRatio = tr;

    case 'naca66'
        warning(['bladeThickness: law ''naca66'' uses Aungier eqs (9-30)/(9-31), ' ...
                 'which that source presents for VANED DIFFUSER vanes (ch. 9), ' ...
                 'not impeller blades. See the header before citing it.']);
        xc = zeta;                          % chord fraction ~ meridional fraction
        n = zeros(size(xc));
        iLo = xc <= 0.539;
        n(iLo)  = 0.755*(0.57 - xc(iLo));           % eq (9-31)
        n(~iLo) = 1.225*(xc(~iLo) - 0.52);
        % eq (9-30), with t0 the LE/TE radius influence
        tnorm = zeros(size(xc));
        iFwd = xc <= 0.5;
        tnorm(iFwd)  = t0 + (1 - t0).*(2*xc(iFwd)).^n(iFwd);
        tnorm(~iFwd) = t0 + (1 - t0).*(2 - 2*xc(~iFwd)).^n(~iFwd);
        tHub = tB2*max(tnorm, t0);
        taperRatio = tr;

    otherwise
        error(['bladeThickness: unknown law ''%s'' ' ...
               '(use schiff | tapered | naca66).'], law);
end

% ---------------- spanwise taper, Casey & Robinson eq (19.1) ----------
% Linear from hub to shroud. In the inducer the span coordinate IS radius,
% so this is eq (19.1) exactly; through the radial portion the span is the
% hub-to-shroud gap rather than radius, and the linear law is carried over
% as the natural generalisation. Stated rather than hidden.
tShr = taperRatio*tHub;

% Span-effective thickness for blockage. Metal area across a gap g with a
% linear spanwise distribution is exactly g*(t_hub + t_shr)/2.
tEff = 0.5*(tHub + tShr);

th.hub = tHub;
th.shr = tShr;
th.eff = tEff;
th.law = lower(law);
th.taperRatio = taperRatio;
th.LEfrac = LEf;
th.TEfrac = TEf;
th.tB1 = tB1;
th.tB2 = tB2;

% ---------------- root-force metrics, eqs (19.1)-(19.6) ----------------
th.A = NaN;  th.FtFu = NaN;  th.dU2 = NaN;
if ~isnan(r1h) && ~isnan(r1s) && r1s > r1h
    % Evaluate at the inducer, using the mid-passage thickness level there
    % (the LE blend has closed by zeta = LEfrac).
    [~, iref] = min(abs(zeta - min(2*LEf, 0.5)));
    t_h = tHub(iref);
    t_c = tShr(iref);
    A = (t_c - t_h)/(r1s - r1h);                             % eq (19.1)
    th.A = A;

    % eq (19.3): Ft = rho w^2 h [ t_h(rc^2-rh^2)/2
    %                             + A(rc^3-rh^3)/3 - A rh(rc^2-rh^2)/2 ]
    % Verified symbolically against the printed antiderivative; the
    % rho*omega^2*h factor cancels in the ratio below.
    dr2 = r1s^2 - r1h^2;
    dr3 = r1s^3 - r1h^3;
    Ft = t_h*dr2/2 + A*dr3/3 - A*r1h*dr2/2;
    Fu = t_h*dr2/2;                                          % eq (19.4), A = 0
    th.FtFu = Ft/Fu;
    % At fixed root stress sigma = F/(h t_h), eq (19.6), the admissible
    % tip speed scales as sqrt(1/ratio) since F ~ omega^2.
    th.dU2 = sqrt(Fu/Ft) - 1;
end
end
