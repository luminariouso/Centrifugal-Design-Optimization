function files = exportExitSystem(ex, geo, outDir, base, opt)
% EXPORTEXITSYSTEM  CAD / BladeGen / TurboGrid output for the vaned
% diffuser, the radial-to-axial bend and the axial deswirl rows.
%
% Files (metres, radians, same conventions as exportBladeGen.m):
%   <base>_exit_meridional.csv   hub and shroud (z, r) from the impeller
%                                tip through gap, vanes, bend and deswirl
%   <base>_vaned_diffuser.rtzt   BladeGen meanline file, stationary vanes:
%                                Z_VD, hub/shroud layers, r theta z t
%   <base>_vaned_diffuser_camber.csv   r, theta, beta (from tangent), t
%   <base>_deswirl_rowK.rtzt     one file per deswirl row: Z, hub/shroud
%                                layers, axial camber built from a linear
%                                blade-angle distribution (circular-arc
%                                approximation), thickness opt.tc*chord
%
% The radial diffuser vanes are two-dimensional (same section at hub and
% shroud), as Aungier's ch. 9 design assumes. The deswirl section is
% likewise constant along the span.

if nargin < 5 || isempty(opt), opt.tc = 0.08; end
if ~exist(outDir, 'dir'), mkdir(outDir); end
files = {};
v = ex.vd;
zH = ex.zHub;

% ---------------- meridional hub/shroud ----------------
r2 = geo.hub_r(end);
rr = [];  zh = [];  zs = [];  tag = {};
% gap: width varies linearly from b2geo to b3 over the gap
rg = linspace(r2, v.r3, 15)';
bg = geo.b2geo + (ex.b3 - geo.b2geo)*(rg - r2)/(v.r3 - r2);
rr = [rr; rg];  zh = [zh; zH + 0*rg];  zs = [zs; zH - bg];  tag = [tag; repmat({'gap'}, numel(rg), 1)];
rv = linspace(v.r3, ex.rBendIn, 25)';
rr = [rr; rv(2:end)];  zh = [zh; zH + 0*rv(2:end)];  zs = [zs; zH - ex.b3 + 0*rv(2:end)];
tag = [tag; repmat({'vanes/extension'}, numel(rv) - 1, 1)];
fn = fullfile(outDir, [base '_exit_meridional.csv']);
fid = fopen(fn, 'w');
fprintf(fid, 'section,z_hub,r_hub,z_shroud,r_shroud\n');
for i = 1:numel(rr)
    fprintf(fid, '%s,%.8f,%.8f,%.8f,%.8f\n', tag{i}, zh(i), rr(i), zs(i), rr(i));
end
if ~isempty(ex.bend)
    b = ex.bend;
    for i = 2:numel(b.zM)
        fprintf(fid, 'bend,%.8f,%.8f,%.8f,%.8f\n', b.z_inner(i), b.r_inner(i), b.z_outer(i), b.r_outer(i));
    end
    zEnd = b.zExit + ex.deswirl.axialLength*1.5 + 0.2*b.b(end);
    za = linspace(b.zExit, zEnd, 10)';
    for i = 2:numel(za)
        fprintf(fid, 'axial,%.8f,%.8f,%.8f,%.8f\n', za(i), b.r_inner(end), za(i), b.r_outer(end));
    end
end
fclose(fid);  files{end+1} = fn;

% ---------------- vaned diffuser: BladeGen rtzt + camber csv ----------------
c = v.camber;
fn = fullfile(outDir, [base '_vaned_diffuser.rtzt']);
fid = fopen(fn, 'w');
fprintf(fid, '%d\n0\n0.500000\n2 N\n', ex.Z_VD);
zl = [zH, zH - ex.b3];
for L = 1:2
    fprintf(fid, '%.6f %d\n', L - 1, numel(c.r));
    for j = 1:numel(c.r)
        fprintf(fid, '%.8f %.8f %.8f %.8f\n', c.r(j), c.theta(j), zl(L), c.thick(j));
    end
end
fclose(fid);  files{end+1} = fn;
fn = fullfile(outDir, [base '_vaned_diffuser_camber.csv']);
fid = fopen(fn, 'w');
fprintf(fid, 'r,theta_rad,beta_from_tangent_deg,thickness\n');
for j = 1:numel(c.r)
    fprintf(fid, '%.8f,%.8f,%.6f,%.8f\n', c.r(j), c.theta(j), c.beta(j)*180/pi, c.thick(j));
end
fclose(fid);  files{end+1} = fn;

% ---------------- deswirl rows ----------------
if ~isempty(ex.bend)
    b = ex.bend;  w = ex.deswirl;
    rIn = b.r_inner(end);  rOut = b.r_outer(end);
    z0 = b.zExit + 0.1*w.rows(1).chord;
    for q = 1:numel(w.rows)
        rw = w.rows(q);
        ax = rw.axialLength;  n = 31;
        x  = linspace(0, ax, n)';
        bet = rw.bladeIn + (rw.bladeOut - rw.bladeIn)*x/ax;     % from axial
        y  = cumtrapz(x, tan(bet));
        fn = fullfile(outDir, sprintf('%s_deswirl_row%d.rtzt', base, q));
        fid = fopen(fn, 'w');
        fprintf(fid, '%d\n0\n0.500000\n2 N\n', rw.Z);
        rl = [rIn, rOut];
        for L = 1:2
            fprintf(fid, '%.6f %d\n', L - 1, n);
            for j = 1:n
                fprintf(fid, '%.8f %.8f %.8f %.8f\n', rl(L), y(j)/rl(L), z0 + x(j), opt.tc*rw.chord);
            end
        end
        fclose(fid);  files{end+1} = fn; %#ok<AGROW>
        z0 = z0 + ax + 0.2*rw.chord;
    end
end
end
