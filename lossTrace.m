function lt = lossTrace(design)
% LOSSTRACE  Where the total pressure goes, from impeller inlet (station 1,
% total state 01) to diffuser outlet (station 5), for the vaneless stage.
%
%   lt = lossTrace(design)
%
% METHOD (derivation, perfect gas, adiabatic outside the shaft work). Each
% step is measured by the entropy it creates, because entropy adds up along
% the stream while pressure losses do not:
%       ds/R = (cp/R) ln(T0b/T0a) - ln(p0b/p0a)
% The points of polytropic efficiency are the same numbers divided by the
% stage total (cp/R) ln(tau): 1 - eta_p = sum(ds)/(cp ln tau), with cp/R
% written gamma/(gamma-1) as in polytropic.m. tau = T02/T01.
%
% ROWS AND WHAT SUPPORTS THEM
%   parasitic   I_par/I. Disc friction, leakage, recirculation: work that
%               only heats. Aungier (2000) eqs (6-6), (6-8), p. 114.
%   internal    (1 - eta_I) I_B/I, eta_I = 0.95 - 0.0005/phi, eq (6-9).
%   size        -d_eta: Reynolds, roughness, clearance (sizeCorrection.m).
%   mixing      total pressure lost in impellerTipTransition ('mixedOut').
%   friction    wall-friction march of vanelessDiffuser.
%
% WHAT eta_I INCLUDES, AS FAR AS THE SOURCE SHOWS (Aungier 2000, p. 114)
%   Shown:     it relates impeller head to BLADE work, so parasitic work is
%              outside it. He calls it "internal or hydraulic" efficiency.
%   Shown:     lambda, the parasitic work and the leakage "were developed
%              using the performance analysis of Chapter 5".
%   NOT shown: eta_I itself only "has been correlated in the following
%              form". Whether that correlation contains the distortion loss
%              (5-36) and the wake mixing loss (5-39), p. 84, which that
%              analysis charges to the impeller, is not stated. Hence
%              charging 'mixedOut' on top MAY count them twice; there is no
%              proof either way.
%
% CHECK, Johnston & Dean (1966) eq (26), p. 55, INCOMPRESSIBLE:
%       dp0 = (1/2) rho Cm_i^2 [(1 - AR)/AR]^2,
%   AR jet area / diffuser inlet area, Cm_i mixed meridional velocity,
%   rho the mixed density. lt.JD compares it with the compressible balance.
%   It is a reference value: the balance tends to it as the Mach number
%   goes to zero (testSourceForms), and must be larger at transonic tip Mach.
%
% OUTPUT lt.name, lt.dsR [-], lt.points [% of eta_p], lt.P0out [Pa] (total
%   pressure after the step); lt.total; lt.closure = |sum - (1 - eta_p)|;
%   lt.JD (AR metal and total, dp0/P02 incompressible and charged)
% Vaned stages: returns empty.
lt = [];
if isempty(design.diffuser), return; end
o = design.outer;  c = design.coeff;  st = design.stage;  tt = design.tipTransition;
k = design.gas.gamma/(design.gas.gamma - 1);
sTot = k*log(st.tau);                                  % ideal: all work isentropic
P01 = design.cfg.P0_1;
if strcmp(o.impellerHead, 'etai') && strcmp(o.headRelation, 'polytropic')
    frac = [c.I_par/c.I, (1 - o.etaI)*c.I_B/c.I, -o.etaCorrection];
    lt.name = {'parasitic work (6-8)', 'impeller internal, eta_I (6-9)', ...
               'size, Reynolds, clearance'};
else                                                   % legacy bookkeeping: one lump
    frac = 1 - st.eta_p_imp;
    lt.name = {'impeller, legacy bookkeeping'};
end
sMix = -log(tt.P02/o.P02);
sFri = -log(design.diffuser.P05/tt.P02);
lt.name   = [lt.name, {['tip transition: ' tt.mode], 'vaneless wall friction'}];
lt.dsR    = [frac*sTot, sMix, sFri];
lt.points = 100*lt.dsR/sTot;
lt.P0out  = P01*exp(sTot - cumsum(lt.dsR));
lt.total  = sum(lt.points);
lt.closure = abs(lt.total/100 - (1 - st.eta_p_stage));

A  = tt.A;
AR = [o.A2/A, o.A2/A/o.lambda];                        % metal only; metal + distortion
j.AR_metal = AR(1);  j.AR_total = AR(2);
j.wake_total = 1 - AR(2);
Cmi = design.cfg.m_dot/(tt.rho*A);                     % mixed velocity
j.dP0_metal = 0.5*tt.rho*Cmi^2*((1 - AR(1))/AR(1))^2/o.P02;
j.dP0_total = 0.5*tt.rho*Cmi^2*((1 - AR(2))/AR(2))^2/o.P02;
j.dP0_charged = tt.dP0;
% area ratio the transition actually mixes over: (rho2, Cm2) on m/(rho2 Cm2)
j.AR_charged = design.cfg.m_dot/(o.rho2*o.Cm2)/A;
j.dP0_incomp = 0.5*tt.rho*Cmi^2*((1 - j.AR_charged)/j.AR_charged)^2/o.P02;
j.M2 = tt.M;  j.swirl = tt.Cu/tt.Cm;
lt.JD = j;
end
