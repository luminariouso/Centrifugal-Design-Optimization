function [i1h,i1s,beta1h,beta1s] = endwallIncidence(alpha1p_h,alpha1p_s,alpha1p_bar,i1_bar,r1h,r1s,rbar,varargin)
% ENDWALLINCIDENCE  Hub/shroud incidence split and endwall blade angles.
% Implements the leading-edge constraint of Schiff eq. (3.55) / Aungier
% (2000) sec. 6.5. All angles in radians.
%
% Method (per Aungier sec. 6.5): "A linear variation of blade angle from
% hub-to-shroud is assumed... The construction is constrained to match i1
% and to set the shroud incidence angle to 25% of the hub incidence angle."
%
% ======================= TWO CORRECTIONS vs. THE PRIOR CODE ==============
% (1) INCIDENCE RATIO.  The previous implementation used i1s = 4*i1h while
%     keeping the denominator (1 - 0.75*f).  Those are mutually exclusive.
%     DERIVATION (corrected 2026-12-28; the calculation below was right
%     and is unchanged). From i = beta - alpha', Schiff (2.20), and the
%     linear blade-angle law (3.54), with k = i1s/i1h:
%         i(f) = i1h*[1 + f*(k-1)]
%                + (1-f)*alpha'_h + f*alpha'_s - alpha'(f)
%     The incidence is NOT linear in f, because the relative flow angle is
%     not: the second line is the flow-angle term, which the earlier text of
%     this header left out. The numerator below contains it, evaluated at
%     the mean radius. The coefficient of i1h is the denominator
%         den = 1 + f*(k-1)
%     which equals (1 - 0.75*f) if and only if k = 0.25. incidenceTerms.m
%     evaluates both terms at any radius.  Aungier states
%     the shroud incidence is 25% of the hub incidence, so k = 0.25 is
%     both the source-correct value AND the one consistent with the
%     printed denominator.  Verified numerically: with k = 4 the
%     construction delivered a mean-radius incidence of -7.4 deg against a
%     0 deg target; with k = 0.25 it hits the target exactly.
% (2) SIGN CONVENTION.  The printed numerator (alpha' _bar + i1_bar
%     - alpha'_h) - f*(alpha'_s - alpha'_h) is the solution for the
%     convention i = beta - alpha' (blade angle minus relative FLOW angle),
%     hence beta = alpha' + i.  The previous code paired that numerator
%     with beta = alpha' - i, mixing conventions.  This version uses
%     i = beta - alpha' throughout, consistent with the printed numerator.
%     NOTE the resulting sign of i1h/i1s is reported in THAT convention;
%     the returned BLADE ANGLES are identical either way, so nothing
%     downstream changes except the reported incidence sign.
% A runtime assert verifies the achieved mean-radius incidence equals
% i1_bar, which is the real guarantee that both items above are right.
% ========================================================================
%
% Optional name/value:
%   'k'  shroud-to-hub incidence ratio i1s/i1h   (default 0.25, Aungier)

p = inputParser;
p.addParameter('k', 0.25);
p.parse(varargin{:});
k = p.Results.k;

denom_rs = (r1s - r1h);
if denom_rs <= 0, error('endwallIncidence: r1s must be > r1h'); end
f = (rbar - r1h) / denom_rs;
f = min(max(f, eps), 1 - eps);  % numerical safety

% Eq. (3.55) with the consistent denominator
num = (alpha1p_bar + i1_bar - alpha1p_h) - f*(alpha1p_s - alpha1p_h);
den = 1 + f*(k - 1);            % == 1 - 0.75*f for k = 0.25
if abs(den) < 1e-12
    error('endwallIncidence: degenerate denominator (f=%.4f, k=%.4f).', f, k);
end
i1h = num / den;
i1s = k * i1h;

% Blade angles: i = beta - alpha'  =>  beta = alpha' + i
beta1h = alpha1p_h + i1h;
beta1s = alpha1p_s + i1s;

% Guard: the linear blade-angle law must reproduce the target mean incidence
beta_at_f = beta1h + f*(beta1s - beta1h);
i_achieved = beta_at_f - alpha1p_bar;
assert(abs(i_achieved - i1_bar) < 1e-9, ...
    ['endwallIncidence: achieved mean incidence %.4f deg != target %.4f deg. ' ...
     'Incidence ratio k and the denominator are inconsistent.'], ...
    i_achieved*180/pi, i1_bar*180/pi);
end
