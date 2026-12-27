function [pts, M] = clampedSpline3(P1, P2, P3, a1, a3, rotF, irotF, Npts, deg, variant)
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
% M            [M1 M2 M3] knot second derivatives (rotated frame)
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
%   The points are equally spaced in the ROTATED ABSCISSA, not along the
%   curve. They therefore do NOT sit at equal fractions of meridional
%   length. The source needs equal fractions (Schiff p. 33-34, App. B;
%   Aungier sec 7.1, p. 131). See finding F1 in docs/04.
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
end
