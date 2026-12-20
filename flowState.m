function s = flowState(mode, gas, mdot, T0, varargin)
% FLOWSTATE  One-dimensional perfect-gas state from mass flow, used by the
% exit-system modules (vanedDiffuser, radialAxialBend, deswirlCascade).
%
%   s = flowState('total',  gas, mdot, T0, p0, Am, Cu)
%       Known total state (T0, p0), meridional area Am (normal to the
%       meridional velocity) and swirl Cu. Solves continuity
%           mdot = rho*Cm*Am,  T = T0 - (Cm^2+Cu^2)/(2cp),
%           p = p0*(T/T0)^(g/(g-1)),  rho = p/(R*T)
%       for the SUBSONIC-meridional root (Cm/a < 1). Error if the mass
%       flow cannot pass (meridional choke).
%
%   s = flowState('angle',  gas, mdot, T0, p0, Am, alphaFromMerid)
%       Known total state and flow ANGLE (from meridional). Subsonic root
%       of mdot = rho*C*cos(alpha)*Am; error if the flow chokes (C = a*).
%
%   s = flowState('static', gas, mdot, T0, p, Am, alphaFromMerid)
%       Known static pressure p, total temperature, flow angle from the
%       meridional direction. Solves continuity for C (unique root, since
%       rho*Cm rises monotonically with C at fixed p). Used for mixing a
%       blocked core out to the full area at constant static pressure.
%
% Returns T, p, rho, C, Cm, Cu, M, Mm, p0, alpha (from meridional, rad).

cp = gas.cp;  R = gas.R;  g = gas.gamma;  k = g/(g - 1);
switch lower(mode)
    case 'total'
        p0 = varargin{1};  Am = varargin{2};  Cu = varargin{3};
        T0s = T0 - Cu^2/(2*cp);                 % "static" ceiling for Cm
        if T0s <= 0, error('flowState: swirl kinetic energy exceeds cp*T0.'); end
        flux = @(Cm) rhoOf(Cm)*Cm*Am;
        % meridional sonic point: maximise flux over Cm in (0, Cmax)
        Cmax = sqrt(2*cp*T0s)*0.999999;
        [CmStar, fneg] = fminbnd(@(c) -flux(c), 0, Cmax);
        if -fneg < mdot
            error('flowState: meridional choke (max flux %.4g < mdot %.4g kg/s).', -fneg, mdot);
        end
        Cm = fzero(@(c) flux(c) - mdot, [1e-9, CmStar]);
        C  = hypot(Cm, Cu);
        T  = T0 - C^2/(2*cp);  p = p0*(T/T0)^k;
        s.p0 = p0;
    case 'angle'
        p0 = varargin{1};  Am = varargin{2};  aM = varargin{3};
        Cstar = sqrt(2*g*R*T0/(g + 1));
        fl = @(C) p0*((T0 - C.^2/(2*cp))/T0).^k./(R*(T0 - C.^2/(2*cp))).*C*cos(aM)*Am;
        if fl(Cstar) < mdot
            error('flowState: choked (max flux %.4g < mdot %.4g kg/s).', fl(Cstar), mdot);
        end
        C  = fzero(@(c) fl(c) - mdot, [1e-9, Cstar]);
        Cm = C*cos(aM);  Cu = C*sin(aM);
        T  = T0 - C^2/(2*cp);  p = p0*(T/T0)^k;
        s.p0 = p0;
    case 'static'
        p = varargin{1};  Am = varargin{2};  aM = varargin{3};
        f = @(C) p./(R*(T0 - C.^2/(2*cp))).*C*cos(aM)*Am - mdot;
        Cmax = sqrt(2*cp*T0)*0.999;
        C  = fzero(f, [1e-9, Cmax]);
        Cm = C*cos(aM);  Cu = C*sin(aM);
        T  = T0 - C^2/(2*cp);
        s.p0 = p*(T0/T)^k;
    otherwise
        error('flowState: mode must be ''total'' or ''static''.');
end
s.T = T;  s.p = p;  s.rho = p/(R*T);  s.C = C;  s.Cm = Cm;  s.Cu = Cu;
s.T0 = T0;  a = sqrt(g*R*T);
s.M = C/a;  s.Mm = Cm/a;  s.alpha = atan2(Cu, Cm);

    function r = rhoOf(Cm)
        TT = T0 - (Cm.^2 + Cu^2)/(2*cp);
        r  = p0*(TT/T0).^k./(R*TT);
    end
end
