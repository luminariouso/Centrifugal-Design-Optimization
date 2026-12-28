function V = vanedValidation(varargin)
% VANEDVALIDATION  Check the vaned-diffuser module against the four micro
% turbojets of Czarnecki & Olsen (2018), JAFM 11(3), Tables 1-2.
%
% Their data per engine: rated mdot, N, PR, measured wheel (d2, d0, b,
% beta2, 12 blades) and the REAL diffuser: vane leading-edge ratio
% c1 = d3/d2, exit ratio c2 = d4/d2, vane count, and the vane design angle
% alpha3d measured on the hardware (Table 2: GT60 20.5, TK50 17.5,
% MW54 19.5, KJ66 24 deg, from tangent). They note the measuring plane
% differs between engines (symmetry plane, suction side, pressure side),
% so a few degrees of scatter is inherent in the reference.
%
% The module is run with the engines' own r3/r2, vane count and r4 limit
% (opts.casing.rmax = c2*r2 with the axial exit off, so r4 <= d4/2), and
% its impeller is designed by the package (it is not the engines' wheel).
% Compared: flow angle alpha3 and vane angle beta3 at the leading edge,
% with Aungier's preliminary incidence (-0.5 deg, no choke adjustment)
% and with the choke-margin incidence the package applies by default.

p = inputParser;  p.addParameter('Quiet', false);  p.addParameter('Source', {});  p.parse(varargin{:});
quiet = p.Results.Quiet;  form = p.Results.Source;      % 'Source': options from sourceOptions.m, {} = package defaults
E = {'GT60', 0.149, 120e3, 60.5, 2.249, 12.5, 1.075, 1.586, 11, 20.5;
     'TK50', 0.092, 130e3, 50.0, 1.849, 11.0, 1.11,  1.72,  11, 17.5;
     'MW54', 0.153, 135e3, 54.0, 2.258, 13.0, 1.018, 1.629, 11, 19.5;
     'KJ66', 0.184,  95e3, 66.0, 1.945, 13.5, 1.08,  1.627, 15, 24.0};
say('\n=== Vaned diffuser vs Czarnecki & Olsen (2018) hardware ===\n');
say('%-5s %6s %6s | %7s %7s %7s | %7s %7s | %6s %6s %6s\n', 'eng', 'r3/r2', 'Z_VD', ...
    'alpha3', 'beta3*', 'beta3', 'real', 'M3', 'CrRat*', 'CrRat', 'PRvd');
for i = 1:size(E,1)
    e = E(i,:);  r2 = e{4}/2000;
    base = {'caseName', e{1}, 'm_dot', e{2}, 'N', e{3}, 'r2', r2, 'PR', e{5}, 'eta', 0.8, ...
            'r1h', e{6}/2000, 'T0_1', 288.15, 'P0_1', 101325, 'diffuserType', 'vaned', ...
            'opts.vaned.r3_r2', e{7}, 'opts.vaned.Z', e{9}, ...
            'opts.casing.rmax', e{8}*r2, 'opts.exit.axial', false, ...
            'opts.corr.clearance', 0.175e-3, 'opts.throat.enabled', false, ...
            'opts.export.writeCSV', false, 'opts.export.writeBladeGen', false, ...
            'opts.export.writeSurfaces', false, form{:}};
    ws = warning('off', 'all');
    d0 = meanlineSolve(meanlineConfig(2, base{:}, 'opts.vaned.i3max_deg', -0.5));
    d1 = meanlineSolve(meanlineConfig(2, base{:}));
    warning(ws);
    v0 = d0.exitSys.vd;  v1 = d1.exitSys.vd;
    V(i) = struct('name', e{1}, 'alpha3', v0.alpha3*180/pi, 'beta3_prelim', v0.beta3*180/pi, ...
                  'beta3', v1.beta3*180/pi, 'beta3_real', e{10}, 'M3', d1.exitSys.st3.M, ...
                  'CrRatio_prelim', v0.CrRatio, 'CrRatio', v1.CrRatio, 'PR_vd', d1.exitSys.PR_vd); %#ok<AGROW>
    say('%-5s %6.3f %6d | %7.2f %7.2f %7.2f | %7.1f %7.3f | %6.3f %6.3f %6.3f\n', e{1}, e{7}, e{9}, ...
        V(i).alpha3, V(i).beta3_prelim, V(i).beta3, e{10}, V(i).M3, V(i).CrRatio_prelim, ...
        V(i).CrRatio, V(i).PR_vd);
end
say('beta3* = Aungier preliminary incidence (-0.5 deg); beta3 = with choke-margin incidence\n\n');
    function say(varargin), if ~quiet, fprintf(varargin{:}); end, end
end
