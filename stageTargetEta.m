function [eta, info] = stageTargetEta(model, phi, Mu2, impellerType, diffuserType)
% STAGETARGETETA  Stage total-to-total polytropic efficiency TARGET for a
% well-designed LARGE machine (D2 > 250 mm), from a global correlation.
% Size, Reynolds and clearance corrections are applied separately
% (sizeCorrection.m).
%
%   'aungier'        Aungier (1995/2000) eqs (6-1)/(6-2), = C&R (10.56)/(10.57):
%                    eta_p = f(phi) only. "Provides no information on losses
%                    due to high Mach numbers" (C&R sec 10.7.1).
%   'caseyRobinson'  Robinson et al. (2011), as published by Rusch & Casey
%                    (2012), C&R eq (10.55): eta_p = f(phi_t1, Mu2). Blends
%                    Rodgers' gas-turbine data (open impellers, PR up to 8)
%                    with Casey & Marty's industrial data, so it carries the
%                    loss increase at high tip-speed Mach number -- the
%                    trend that matters when the pressure ratio is split
%                    between an axial and a centrifugal stage.
%
%     phi_t1 < 0.08 : eta = eta_max*[1 - k1*(phi_max-phi_t1)^2 - k2*(phi_max-phi_t1)^4] + d_eta
%     phi_t1 >= 0.08: eta = eta_max*[1 - k3*(phi_t1-phi_max)^2] + d_eta
%     eta_max = 0.86, phi_max = 0.08, k1 = 27, k2 = 5000, k3 = 10
%     Mu2 < 0.8 : d_eta = 0
%     Mu2 >= 0.8: d_eta = -k4*P - k5*P^2,  P = phi_t1*(Mu2 - 0.8),
%                 k4 = 0.05, k5 = 3
%
% phi is Aungier's m/(rho01*pi*r2^2*U2); phi_t1 = (pi/4)*phi is C&R's
% V_t1/(u2*D2^2). Mu2 = U2/a01.

phiT1 = pi/4*phi;
info.phi_t1 = phiT1;  info.Mu2 = Mu2;
switch lower(model)
    case 'aungier'
        [~,~,~,~,~,eta] = aungierHead(phi, 1, impellerType, diffuserType);
        info.source = 'Aungier eqs (6-1)/(6-2)';
        info.dEtaMach = 0;
    case {'caseyrobinson','cr'}
        etaMax = 0.86;  phiMax = 0.08;
        if phiT1 < phiMax
            d = phiMax - phiT1;
            eta = etaMax*(1 - 27*d^2 - 5000*d^4);
        else
            eta = etaMax*(1 - 10*(phiT1 - phiMax)^2);
        end
        dM = 0;
        if Mu2 >= 0.8
            P  = phiT1*(Mu2 - 0.8);
            dM = -0.05*P - 3*P^2;
        end
        eta = eta + dM;
        info.dEtaMach = dM;
        info.source = 'Casey & Robinson eq (10.55)';
    otherwise
        error('stageTargetEta: model must be ''aungier'' or ''caseyRobinson''.');
end
end
