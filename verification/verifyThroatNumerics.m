function verifyThroatNumerics(outFile, form)
% VERIFYTHROATNUMERICS  Two checks of the MATLAB throat code (docs/04, 05).
%
%   verifyThroatNumerics()            print to the command window
%   verifyThroatNumerics('file.txt')  also write to a text file
%   verifyThroatNumerics('file.txt', 'thesis')   part B with D1 to D4
%
% PART A, mathematical verification of throatGeometry.m. Straight blades of
%   constant thickness t at angle beta on a cylinder of very large radius
%   form a flat cascade. Its throat is known exactly: the blades are
%   parallel, so width = s*cos(beta) - t and, for a span H,
%   A = Z*H*(s*cos(beta) - t), with s = 2*pi*r/Z.
%   The radius is taken so large (pitch angle 2*pi/Z small) that curvature
%   is negligible; the error against the exact answer is reported.
% PART B, numerical convergence of the impeller throat. The whole design is
%   re-solved with finer inlet slices, contour points and span layers, and
%   with a wider throat search window. Reported: A_th, A*, margin.
%   Formulation 'legacy' unless another is named (sourceOptions.m): docs/04,
%   docs/05 and results/06 were made with it.
%
% Units SI unless printed otherwise. No files are changed.
% Requires the package folder on the path (this function adds its parent).

here = fileparts(mfilename('fullpath'));  addpath(fileparts(here));  addpath(here);
if nargin < 2, form = 'legacy'; end
fid = 1;
if nargin > 0 && ~isempty(outFile), fid = fopen(outFile, 'w'); end

fprintf(fid, 'PART A  flat cascade, exact width s cos(beta) - t\n');
fprintf(fid, '%8s %8s %12s %12s %11s\n', 'beta', 't [mm]', 'exact [mm2]', 'code [mm2]', 'error [%]');
r = 50;  Z = 20000;  H = 0.02;  s = 2*pi*r/Z;             % pitch 15.7 mm
N = 801;  NL = 5;  L = 0.12;                              % axial length [m]
for beta = [0 30 45 60]
    for t = [0 1e-3 2e-3]
        z = linspace(0, L, N).';  th = z*tand(beta)/r;
        pr = zeros(N, 3, NL);  su = pr;
        for k = 1:NL
            rk = r + (k - 1)/(NL - 1)*H;
            X = [rk*cos(th), rk*sin(th), z];
            n = [-sin(th)*cosd(beta), cos(th)*cosd(beta), -sind(beta)*ones(N, 1)];   % unit normal
            su(:,:,k) = X + t/2*n;  pr(:,:,k) = X - t/2*n;
        end
        ex = Z*H*((s + pi*H/Z)*cosd(beta) - t);           % s at mid span
        tg = throatGeometry(pr, su, Z, 'ZetaMax', 1);
        fprintf(fid, '%8.0f %8.1f %12.2f %12.2f %11.4f\n', beta, 1e3*t, 1e6*ex/Z, 1e6*tg.A/Z, 100*(tg.A/ex - 1));
    end
end

fprintf(fid, '\nPART B  convergence of the full MATLAB design, formulation %s\n', form);
off = [{'opts.export.writeCSV', false, 'opts.export.writeBladeGen', false, 'opts.export.writeSurfaces', false}, sourceOptions(form)];
rows = {'default (40 slices, 101 points, 21 layers, window 0.6)', {}
        'inlet slices 160',   {'opts.inlet.Nslice', 160}
        'inlet slices 640',   {'opts.inlet.Nslice', 640}
        'contour points 201', {'opts.geom.Npts', 201}
        'contour points 401', {'opts.geom.Npts', 401}
        'span layers 41',     {'opts.throat.Nlayers', 41}
        'search window 0.4',  {'opts.throat.ZetaMax', 0.4}
        'search window 0.9',  {'opts.throat.ZetaMax', 0.9}
        'all refined',        {'opts.inlet.Nslice', 640, 'opts.geom.Npts', 401, 'opts.throat.Nlayers', 41}};
for m = {'jetcat', 'nasa'}
    fprintf(fid, '%s\n', m{1});
    for q = 1:size(rows, 1)
        ws = warning('off', 'all');
        d = meanlineSolve(meanlineConfig(1, 'model', m{1}, off{:}, rows{q,2}{:}));
        warning(ws);  t = d.throat;
        fprintf(fid, '  %-56s A_th %8.2f  A* %8.2f mm2  margin %+7.2f %%\n', rows{q,1}, 1e6*t.A_th, 1e6*t.Astar, 100*t.margin_geo);
    end
end
if fid > 1, fclose(fid); end
end
