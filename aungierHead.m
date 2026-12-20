function [I, I_par, I_B, mu_p, dh_aungier, eta_p, eta_I] = aungierHead(phi, U2, impellerType, diffuserType)
% AUNGIERHEAD  Aungier work-input and polytropic-head coefficients (thesis
% eqs 3.4-3.9 / Aungier eq. 6-1,6-2), plus the correlation polytropic
% efficiency eta_p = mu_p/I and the impeller internal efficiency eta_I.
%
% WHICH STATION EACH NUMBER BELONGS TO (loss bookkeeping, 2026-11-24)
%   I, I_par, I_B   impeller work: total, parasitic, blade (Euler). I sets
%                   the impeller-exit total temperature; nothing downstream
%                   adds work.
%   mu_p, eta_p     STAGE polytropic head / efficiency, Aungier eqs
%                   (6-1)/(6-2). These are Aungier's preliminary-design
%                   TARGETS for a complete stage (impeller + diffuser +
%                   downstream component); his Fig. 6-11 qualifies them on
%                   covered-impeller / vaneless-diffuser / return-channel
%                   stages. They describe the DIFFUSER EXIT, not the
%                   impeller tip.
%   eta_I           impeller INTERNAL (hydraulic) efficiency, Aungier
%                   eq (6-9) = thesis eq (3.18):
%                       eta_I = mu_p,imp / I_B = 0.95 - 0.0005/phi
%                   i.e. impeller polytropic head over BLADE work, parasitic
%                   work excluded. Aungier uses it, with I_B, to set the
%                   impeller tip total conditions (sec. 6.2), and so does
%                   Schiff sec. 3.3.2 ("combining eqs 3.14, 3.17 and 3.18").
%   The gap (eta_I*I_B - mu_p)/I is therefore not an inconsistency in the
%   correlation set: it is the efficiency the stage target expects the
%   parasitic work plus the diffuser to cost.
%
% EXTRACTED to its own file (was a local function in Meanline_V4.m) so that
% designPoint.m can sweep it along the duty locus and Meanline_V4.m can call
% the same single copy -- no duplicated correlation.
%
% The mu_p correlations are the VANED-diffuser values; for diffuserType
% 'vaneless' the eq (6-1)/(6-2) efficiency penalty is applied and mu_p is
% rescaled to stay consistent with eta_p = mu_p/I.
%
% NOTE the returned eta_p = mu_p/I is a function of phi ALONE (U2 cancels),
% so it is fixed the instant r2 and N -- hence phi -- are chosen. This is
% why efficiency cannot be an iteration variable in a fixed-(r2,N) design:
% there is nothing for a maximiser to move. designPoint.m makes phi itself
% the free variable, which is the only way efficiency becomes optimisable.
    switch lower(impellerType)
        case {'shrouded','covered','closed'}
            I     = 0.62 - (phi/0.40)^3 + 0.0014/phi;
            I_par = 0.0014/phi;
            mu_p  = 0.51 + phi - 7.6*phi^2 - 0.00025/phi;
        case {'unshrouded','open'}
            I     = 0.68 - (phi/0.37)^3 + 0.002/phi;
            I_par = 0.002/phi;
            mu_p  = 0.59 + 0.7*phi - 7.5*phi^2 - 0.00025/phi;
        otherwise
            error('aungierHead: invalid impellerType "%s".', impellerType);
    end
    I_B        = I - I_par;
    dh_aungier = I * U2^2;
    eta_I      = 0.95 - 0.0005/phi;          % Aungier eq (6-9), thesis eq (3.18)

    % ---- vaneless-diffuser correction, Aungier eqs (6-1)/(6-2) ----
    % The mu_p correlations above are the VANED-diffuser values
    % (thesis eqs 3.10/3.12, mu_p,VD). For a vaneless stage the source
    % applies a penalty to the EFFICIENCY, thesis eqs (3.11)/(3.13):
    %     eta_p,VLD = eta_p,VD - 0.017/(0.04 + 5*phi + eta_p,VD^3)
    % This was previously NOT implemented -- mu_p was returned as the vaned
    % value whatever diffuserType said. That became material once
    % 'vaneless' was made the default, because it overstated stage
    % polytropic efficiency by about 1.4 points at phi = 0.116.
    % eta_p = mu_p/I, so the corrected head coefficient follows as
    % mu_p,VLD = eta_p,VLD * I, and that is what feeds P02 downstream.
    eta_p_VD = mu_p / I;
    switch lower(diffuserType)
        case 'vaneless'
            eta_p = eta_p_VD - 0.017/(0.04 + 5*phi + eta_p_VD^3);
            mu_p  = eta_p * I;
        case 'vaned'
            eta_p = eta_p_VD;
        otherwise
            error('aungierHead: diffuserType must be ''vaned'' or ''vaneless'' (got ''%s'').', ...
                  diffuserType);
    end
end
