function [pts, M, ang, frac] = clampedSpline3(P1, P2, P3, a1, a3, rotF, irotF, Npts, deg, variant, varargin)
% CLAMPEDSPLINE3  Three-point clamped cubic spline used for the meridional
% contours: Aungier (2000) eqs (7-15)..(7-20) / thesis eqs (3.46)-(3.51),
% built in a 45-deg-rotated frame per Aungier Fig. 7-6 to avoid the
% infinite slope at alpha_c = 90 deg.
%
%   [pts, M] = clampedSpline3(P1, P2, P3, a1, a3, rotF, irotF, Npts, deg)
%
% P1, P2, P3   [z r] points (unrotated); a1, a3 end slope angles [rad]
% rotF, irotF  rotation into / out of the spline frame
% pts          Npts x 2 contour points (unrotated)
% variant      'corrected' (default) | 'legacy' -- see CORRECTION below
% stations     'rotatedX' (if omitted) | 'arcLength' -- see STATIONS below.
%              The package always passes cfg.opts.source.shroudStations.
% M            [M1 M2 M3] knot second derivatives (rotated frame)
% ang          Npts x 1 contour angle from the axial direction at the SAME
%              points [rad], from the analytic spline slope
% frac         Npts x 1 fraction of meridional length of each point [-]
%
% STATIONS (finding F1, decision D1; added 2026-12-27)
%   'rotatedX'   points at equal steps of the rotated abscissa X, as in the
%                5 Dec package. Their arc-length fractions are not equal.
%   'arcLength'  points at equal fractions of meridional arc length, which
%                is what the blade construction assumes: quasi-normals join
%                hub and shroud "at the same dimensionless distance along
%                each line" (Schiff 2013, App. B, p. 131; also p. 28 and
%                p. 33-34; Aungier 2000, p. 131).
%   Schiff's App. B re-spaces points along the chords of a polyline and
%   calls the result approximate. Here the arc length of the spline itself
%   is integrated,
%       s(X) = int sqrt(1 + Y'(X)^2) dX      [m]  (rotation keeps length)
%   with Simpson's rule on 2000 intervals per span, and inverted for
%   s_k = L (k-1)/(Npts-1). The points then lie ON the spline, and position
%   and tangent belong to the same station. Inversion error < 1e-9 L.
%
% SECOND-DERIVATIVE FORM. On [Xa, Xb] with h = Xb - Xa,
%   y'(Xa) = (Yb - Ya)/h - h(2Ma + Mb)/6
%   y'(Xb) = (Yb - Ya)/h + h(Ma + 2Mb)/6.
% Clamped ends (y'(X1) = Y1p, y'(X3) = Y3p) and slope continuity at X2,
%   h1 M1 + 2(h1 + h2) M2 + h2 M3 = 6(s2 - s1),  s_i = (Y_{i+1} - Y_i)/h_i,
% give, after eliminating M1 and M3,
%   M2 = [6(s2 - s1) + 2(Y1p - Y3p)] / (h1 + h2),      h1 + h2 = X3 - X1
%   M1 = 3(s1 - Y1p)/h1 - M2/2
%   M3 = 3(Y3p - s2)/h2 - M2/2.
%
% CORRECTION 2026-12-20 (external review ER-17). The end-slope term of M2
% was divided by (X3 - X2) instead of (X3 - X1). The spline then still met
% both end slopes and all three points, but its slope jumped at the
% interior knot (3.25 deg on the JetCat shroud). runTests checks slope
% continuity at X2 and both end slopes to round-off.
%
% Moved out of impellerGeometry.m (where it was the nested helper
% splinePts) so that it can be unit-tested; the arithmetic is otherwise
% unchanged.
%
% UNITS AND METHOD
%   Lengths in m, angles in rad, except deg = pi/180 (rad per degree).
%   Direct solution of two linear equations; no iteration, no tolerance.
% ASSUMPTIONS AND LIMITS
%   Three knots control the contour at its ends and at one interior point
%   only. Aungier (2000, ch. 7 exercises) warns that such a contour is a
%   preliminary shape, not a finished one.
%   With 'rotatedX' (legacy) the points do NOT sit at equal fractions of
%   meridional length, which the sources need. See STATIONS and finding F1
%   in docs/04.
% SOURCE NOTE
%   M2 divisor (X3 - X1): Aungier eq (7-17), p. 137. Schiff eq (3.48), p. 27,
%   prints (X3 - X2), a typographical error. Verification: runTests checks
%   the three points, both end slopes and slope continuity at X2.

Q1 = rotF(P1); Q2 = rotF(P2); Q3 = rotF(P3);
X1 = Q1(1); X2 = Q2(1); X3 = Q3(1);
Y1 = Q1(2); Y2 = Q2(2); Y3 = Q3(2);
Y1p = tan(a1 - 45*deg);
Y3p = tan(a3 - 45*deg);
if nargin < 10 || isempty(variant), variant = 'corrected'; end
stations = 'rotatedX';
if ~isempty(varargin) && ~isempty(varargin{1}), stations = varargin{1}; end
% Written in the original package's expression form so that 'legacy'
% reproduces the 5 Dec numbers bit-for-bit; only the divisor differs.
switch lower(variant)
    case 'corrected'
        M2 = 6*(Y3-Y2)/((X3-X2)*(X3-X1)) - 6*(Y2-Y1)/((X2-X1)*(X3-X1)) ...
             + 2*(Y1p - Y3p)/(X3-X1);
    case 'legacy'   % 5 Dec package, for regression reproduction only
        M2 = 6*(Y3-Y2)/((X3-X2)*(X3-X1)) - 6*(Y2-Y1)/((X2-X1)*(X3-X1)) ...
             + 2*(Y1p - Y3p)/(X3-X2);
    otherwise
        error('clampedSpline3: variant must be ''corrected'' or ''legacy''.');
end
M1 = 3*(Y2-Y1)/(X2-X1)^2 - 3*Y1p/(X2-X1) - M2/2;
M3 = 3*Y3p/(X3-X2) - 3*(Y3-Y2)/(X3-X2)^2 - M2/2;
M  = [M1 M2 M3];

switch lower(stations)
case 'rotatedx'
    pts = zeros(Npts,2);
    for k = 1:Npts
        x = X1 + (X3-X1)*(k-1)/(Npts-1);
        if x <= X2
            Xa=X1; Xb=X2; Ya=Y1; Yb=Y2; Ma=M1; Mb=M2;
        else
            Xa=X2; Xb=X3; Ya=Y2; Yb=Y3; Ma=M2; Mb=M3;
        end
        h = Xb - Xa;
        y = Ma*(Xb-x)^3/(6*h) + Mb*(x-Xa)^3/(6*h) ...
            + (Yb/h - Mb*h/6)*(x-Xa) + (Ya/h - Ma*h/6)*(Xb-x);
        pts(k,:) = irotF([x,y]);
    end
    if nargout > 2
        xs = X1 + (X3-X1)*(0:Npts-1).'/(Npts-1);
        [~, yp] = splineAt(xs, [X1 X2 X3], [Y1 Y2 Y3], M);
        ang = atan(yp) + 45*deg;
    end
    if nargout > 3
        [xf, sf] = arcTable([X1 X2 X3], [Y1 Y2 Y3], M);
        frac = interp1(xf, sf, xs)/sf(end);
    end
case 'arclength'
    [xf, sf] = arcTable([X1 X2 X3], [Y1 Y2 Y3], M);
    frac = (0:Npts-1).'/(Npts-1);
    xs = interp1(sf, xf, frac*sf(end));
    xs(1) = X1;  xs(end) = X3;
    [ys, yp] = splineAt(xs, [X1 X2 X3], [Y1 Y2 Y3], M);
    c45 = cos(45*deg);
    pts = [(xs - ys)*c45, (xs + ys)*c45];          % irotF, vectorised
    ang = atan(yp) + 45*deg;
otherwise
    error('clampedSpline3: stations must be ''rotatedX'' or ''arcLength''.');
end
end

% ======================================================================
function [y, yp] = splineAt(x, X, Y, M)
% Spline ordinate and slope at the column vector x (rotated frame).
y = zeros(size(x));  yp = y;
for j = 1:2
    if j == 1, q = x <= X(2); else, q = x > X(2); end
    h = X(j+1) - X(j);  a = X(j+1) - x(q);  b = x(q) - X(j);
    y(q)  = M(j)*a.^3/(6*h) + M(j+1)*b.^3/(6*h) ...
            + (Y(j+1)/h - M(j+1)*h/6)*b + (Y(j)/h - M(j)*h/6)*a;
    yp(q) = -M(j)*a.^2/(2*h) + M(j+1)*b.^2/(2*h) ...
            + (Y(j+1) - Y(j))/h - (M(j+1) - M(j))*h/6;
end
end

% ======================================================================
function [xf, sf] = arcTable(X, Y, M)
% Arc length sf(xf) of the spline, Simpson on 2000 intervals per span.
n = 2000;
xf = [linspace(X(1), X(2), n+1).'; linspace(X(2), X(3), n+1).'];
xf(n+1) = [];                                      % knot kept once
xm = 0.5*(xf(1:end-1) + xf(2:end));
[~, ye] = splineAt(xf, X, Y, M);  [~, ym] = splineAt(xm, X, Y, M);
fe = sqrt(1 + ye.^2);  fm = sqrt(1 + ym.^2);
sf = [0; cumsum(diff(xf)/6.*(fe(1:end-1) + 4*fm + fe(2:end)))];
end
