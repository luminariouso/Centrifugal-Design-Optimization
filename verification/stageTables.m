function stageTables(txtFile, csvFile, designs, names)
% STAGETABLES  Station tables of docs/22 and docs/23 for every wheel, both
% readings of (5-25), one exit geometry per wheel.
%
%   stageTables('stage.txt', 'stations.csv')                       solves five designs, a few minutes in Octave
%   stageTables('stage.txt', 'stations.csv', {d1, d2}, {'a', 'b'}) designs already solved
%
% stage.txt     the print of stageAnalysis(..., 'Verbose', true)
% stations.csv  one line per station and one per component, SI units, angles in
%               degrees from the meridional direction. Chain "vaneless": end at
%               station 5 of the vaneless reference. Chain "axial": gap, radial
%               vanes, bend, axial rows, end at the combustor inlet.
if nargin < 3, [designs, names] = stageCases(); end
f = fopen(txtFile, 'w');  h = fopen(csvFile, 'w');  D = 180/pi;
fprintf(h, 'wheel,reading,chain,kind,name,r_m,b_m,area_m2,T_K,p_Pa,T0_K,p0_Pa,rho_kg_m3,Cm_m_s,Cu_m_s,C_m_s,M,alpha_deg,loss_coefficient,pressure_recovery\n');
for q = 1:numel(designs)
    d = designs{q};  a = impellerAnalysis(d);  if a.entropy.root, s = 'entropy'; else, s = 'actual'; end
    g = exitGeometry(d, 'Impeller', a, 'State', s);  st = []; %#ok<NASGU>
    t = evalc('st = stageAnalysis(d, ''Impeller'', a, ''Exit'', g, ''Verbose'', true);');  fprintf(f, '\n########## %s ##########\n%s', names{q}, t);
    for w = {'entropy', 'actual'}
        r = st.(w{1});  if ~strcmp(r.status, 'complete'), continue, end
        v = r.vaneless;  z = v.station;  head = sprintf('%s,%s,', names{q}, w{1});
        if strcmp(v.status, 'complete')
            for i = 1:numel(z.r)
                fprintf(h, '%svaneless,station,%s,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.6g,%.6g,,\n', head, z.name{i}, z.r(i), z.b(i), 2*pi*z.r(i)*z.b(i), z.T(i), z.p(i), z.T0(i), z.p0(i), z.rho(i), z.Cm(i), z.Cu(i), z.C(i), z.M(i), z.alpha(i)*D);
            end
            fprintf(h, '%svaneless,component,vaneless diffuser,,,,,,,,,,,,,,%.6g,%.6g\n', head, v.omega, v.cp);
        end
        for e = r.exit.station
            fprintf(h, '%saxial,station,%s,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.6g,%.6g,,\n', head, e.name, e.r, e.b, e.area, e.T, e.p, e.T0, e.p0, e.rho, e.Cm, e.Cu, e.C, e.M, e.alpha*D);
        end
        for e = r.exit.component, fprintf(h, '%saxial,component,%s,,,,,,,,,,,,,,%.6g,%.6g\n', head, e.name, e.omega, e.cp); end
        if strcmp(r.exit.status, 'complete'), fprintf(h, '%saxial,component,tip to combustor inlet,,,,,,,,,,,,,,%.6g,%.6g\n', head, r.exit.omegaTotal, r.exit.cpTotal); end
    end
end
fclose(f);  fclose(h);
end
