function sprint1Effects(outFile)
% SPRINT1EFFECTS  Numerical effect of each Sprint 1 correction (docs/03).
% Starts from the 5 Dec 2025 behaviour (every opts.compat switch 'legacy')
% and turns the corrections on one after another, then alone. Mode 1 for
% both cases; mode 3 for the selector, which acts nowhere else. Sprint 1 came
% before D1 to D4, so every state uses the named legacy formulation.
%   sprint1Effects()            print
%   sprint1Effects('out.txt')   write to a file
here = fileparts(mfilename('fullpath'));  addpath(fileparts(here));  addpath(here);
fid = 1;  if nargin > 0, fid = fopen(outFile, 'w'); end
off = [{'opts.export.writeCSV', false, 'opts.export.writeBladeGen', false, 'opts.export.writeSurfaces', false}, sourceOptions('legacy')];
sw  = {'shroudSpline', 'corrected'; 'bladeCount', 'integer'; 'diffuserInlet', 'mixedOut'; 'selector', 'consistent'};
hdr = sprintf('  %-34s %7s %3s %6s %7s %7s %8s %7s %7s %9s\n', 'state', 'Z free', 'Z', 'BL', 'beta2', 'b2 [mm]', 'PR stage', 'eta_p', 'Q in', 'margin %');
ws = warning('off', 'all');
for m = {'jetcat', 'nasa'}
    fprintf(fid, '%s, mode 1\n%s', m{1}, hdr);
    show('5 Dec baseline (all legacy)', cfgOf(1, m{1}, []));
    show('+ shroud spline',             cfgOf(1, m{1}, 1));
    show('+ integer blade count',       cfgOf(1, m{1}, 1:2));
    show('+ mixed-out transition = Sprint 1', cfgOf(1, m{1}, 1:4));
    show('blade count alone',           cfgOf(1, m{1}, 2));
    show('mixed-out alone',             cfgOf(1, m{1}, 3));
end
fprintf(fid, 'jetcat duty, mode 3 (PR 3.6, 0.9 kg/s, r2max 63.5 mm)\n%s', hdr);
c = cfgOf(3, '', []);   show('5 Dec baseline (all legacy)', c);
fprintf(fid, '     N %.0f rpm, inlet flow angle %.2f deg\n', c.N, c.opts.inlet.alpha1p_bar_deg);
c = cfgOf(3, '', 1:4);  show('Sprint 1', c);
fprintf(fid, '     N %.0f rpm, inlet flow angle %.2f deg\n', c.N, c.opts.inlet.alpha1p_bar_deg);
c = cfgOf(3, '', 1:3);  show('Sprint 1 with the old selector', c);
fprintf(fid, '     N %.0f rpm, inlet flow angle %.2f deg\n', c.N, c.opts.inlet.alpha1p_bar_deg);
warning(ws);  if fid > 1, fclose(fid); end

    function c = cfgOf(mode, model, on)
        a = off;
        for k = 1:size(sw, 1)
            v = 'legacy';  if any(on == k), v = sw{k,2}; end
            a = [a, {['opts.compat.' sw{k,1}], v}]; %#ok<AGROW>
        end
        if mode == 1, a = [{'model', model}, a]; else, a = [{'m_dot', 0.9, 'PR', 3.6, 'opts.designPoint.r2max', 0.0635}, a]; end
        c = [];  evalc('c = meanlineConfig(mode, a{:});');
    end
    function show(tag, cfg)
        d = [];  evalc('d = meanlineSolve(cfg);');
        fprintf(fid, '  %-34s %7.3f %3g %6.3f %7.2f %7.3f %8.4f %7.4f %7.4f %+9.2f\n', tag, d.outer_free.ZI, d.outer.ZI, d.outer.BL, ...
            d.outer.beta2*180/pi, 1e3*d.geom.b2geo, d.stage.PR_stage, d.stage.eta_p_stage, d.tipTransition.Q_in, 100*d.throat.margin_geo);
    end
end
