function dw = deswirlCascade(st5, rMean, h5, mdot, gas, opt)
% DESWIRLCASCADE  Axial deswirl (exit guide) vanes between the 90 deg bend
% and the combustor inlet. Casey & Robinson sec 13.8.1: "Deswirl vanes are
% then used to remove the swirl in the axial exhaust duct and to diffuse
% the flow to the low velocity and swirl levels needed in the combustor
% ... The design of this blade row is similar to that of an axial
% compressor stator with large turning ... Because of the high deflection,
% a double row of vanes may sometimes be used." The combustor "requires
% low swirl velocity, typically with a swirl angle less than 20 deg, and
% low absolute Mach number, 0.25 or less" (C&R sec 1.5.1).
%
% ANGLES from the AXIAL direction in this module.
%
% PER ROW (deswirlRow below)
%   annulus      constant mean radius; height ramps linearly to h6 = AR*h5
%   de Haller    DH = C_out/C_in (de Haller 1953; 0.72 for s/c ~ 1, lower
%                acceptable at higher solidity, C&R 7.5.4 after Koch 1981;
%                C&R 13.8 quotes DH ~ 0.65 for a 50 deg inlet angle)
%   solidity     Lieblein diffusion factor (Saravanamuttoo eq 5.7, C&R 7.35)
%                  DF = 1 - C_out/C_in + |Cu_in - Cu_out|/(2*C_in)*(s/c)
%                solved for s/c at DF = opt.DF (0.45 design value, 0.65
%                "maximum value before stall", C&R 7.5.10), bounded by
%                opt.sigmaMin/opt.sigmaMax
%   pitch, count chord c = h/opt.aspect, s = (s/c)*c, Z = round(2*pi*rMean/s)
%   deviation    Carter's rule, Saravanamuttoo eq 5.29:
%                  delta = m*theta*sqrt(s/c),  m = 0.23*(2a/c)^2 + 0.1*(alpha_out/50),
%                  2a/c = 1 (circular arc), zero incidence:
%                  theta = (alpha_in - alpha_out)/(1 - m*sqrt(s/c))
%   loss         Howell, Saravanamuttoo eqs 5.33-5.38:
%                  tan(alpha_m) = (tan alpha_in + tan alpha_out)/2
%                  C_L = 2(s/c)cos(alpha_m)(tan alpha_in - tan alpha_out) - C_D tan(alpha_m)
%                  C_D = C_Dp + 0.020(s/h) + 0.018 C_L^2        (5.35)-(5.37)
%                  omega = C_D (c/s) cos^2(alpha_in)/cos^3(alpha_m)   (5.38)
%                C_Dp = opt.CDp (0.018: the zero-incidence value read from
%                Saravanamuttoo Fig. 5.29 in his worked example)
%
% ROWS. opt.rows = 1, 2 or 'auto'. 'auto' uses one row if Lieblein's DF
% target can be met within sigmaMax, otherwise two (C&R 13.8). For two rows the
% intermediate angle gives both rows the same de Haller number at constant
% axial velocity: cos(alpha_mid) = sqrt(cos(alpha5)*cos(alpha6)) (this
% implementation's split).

deg = pi/180;
a5 = atan2(st5.Cu, st5.Cm);
a6 = opt.alpha6_deg*deg;
h6 = opt.AR*h5;
nRows = opt.rows;
if ischar(nRows)
    r1 = deswirlRow(st5.p0, a5, a6, h5, h6);
    if r1.singleRowOK && r1.DF <= opt.DF + 1e-6, nRows = 1; else, nRows = 2; end
end
if nRows == 1
    rows = deswirlRow(st5.p0, a5, a6, h5, h6);
else
    aMid = acos(sqrt(cos(a5)*cos(a6)));
    hMid = 0.5*(h5 + h6);
    rA = deswirlRow(st5.p0, a5, aMid, h5, hMid);
    rB = deswirlRow(rA.exit.p0, aMid, a6, hMid, h6);
    rows = [rA, rB];
end
dw.nRows = nRows;  dw.rows = rows;
dw.alpha5 = a5;  dw.alpha6 = a6;  dw.h5 = h5;  dw.h6 = h6;  dw.rMean = rMean;
dw.in = rows(1).in;  dw.exit = rows(end).exit;  dw.p06 = dw.exit.p0;
dw.DH = dw.exit.C/dw.in.C;
dw.omega = (st5.p0 - dw.p06)/(st5.p0 - dw.in.p);
dw.M6 = dw.exit.M;
dw.combustorOK = dw.M6 <= opt.M6max && a6 <= opt.swirlMax*deg;
dw.Z = [rows.Z];
dw.axialLength = sum([rows.axialLength]);
dw.allRowsDFok = all([rows.DF] <= 0.65 + 1e-9);

% ======================================================================
    function rw = deswirlRow(p0in, aIn, aOut, hIn, hOut)
        T0 = st5.T0;
        in  = flowState('angle', gas, mdot, T0, p0in, 2*pi*rMean*hIn, aIn);
        p0o = p0in;  CD = 0.03;  sc = NaN;  ok = true;
        for it = 1:100
            out = flowState('angle', gas, mdot, T0, p0o, 2*pi*rMean*hOut, aOut);
            DH  = out.C/in.C;
            dCu = abs(in.Cu - out.Cu);
            den = opt.DF - 1 + DH;
            ok  = den > 0;
            if ok
                sc = 2*in.C*den/max(dCu, eps);
            else
                sc = 1/opt.sigmaMax;
            end
            sc = min(max(sc, 1/opt.sigmaMax), 1/opt.sigmaMin);
            hm = 0.5*(hIn + hOut);
            c  = hm/opt.aspect;  s = sc*c;
            am = atan((tan(aIn) + tan(aOut))/2);
            CL = 2*sc*cos(am)*(tan(aIn) - tan(aOut)) - CD*tan(am);
            CDn = opt.CDp + 0.020*s/hm + 0.018*CL^2;
            om  = CDn/sc*cos(aIn)^2/cos(am)^3;
            p0n = p0in - om*(p0in - in.p);
            if abs(p0n - p0o) < 1e-7*p0in && abs(CDn - CD) < 1e-10
                p0o = p0n;  CD = CDn;  break;
            end
            p0o = p0n;  CD = CDn;
        end
        out = flowState('angle', gas, mdot, T0, p0o, 2*pi*rMean*hOut, aOut);
        m  = 0.23 + 0.1*(aOut/deg)/50;
        th = (aIn - aOut)/(1 - m*sqrt(sc));
        rw.alphaIn = aIn;  rw.alphaOut = aOut;
        rw.bladeIn = aIn;  rw.bladeOut = aIn - th;  rw.camber = th;
        rw.deviation = m*(th/deg)*sqrt(sc)*deg;
        rw.stagger = aIn - th/2;
        rw.sc = sc;  rw.sigma = 1/sc;  rw.chord = c;  rw.pitch = s;
        rw.Z = max(3, round(2*pi*rMean/s));
        rw.DH = out.C/in.C;
        rw.DF = 1 - out.C/in.C + abs(in.Cu - out.Cu)/(2*in.C)*sc;
        rw.singleRowOK = ok;
        rw.CL = CL;  rw.CD = CD;  rw.omega = (p0in - out.p0)/(p0in - in.p);
        rw.in = in;  rw.exit = out;
        rw.axialLength = c*cos(rw.stagger);
    end
end
