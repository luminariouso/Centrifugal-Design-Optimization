function [files, E] = exportBladeGen(geo, ZI, varargin)
% EXPORTBLADEGEN  Write the impeller geometry in ANSYS BladeGen-compatible
% formats, primarily the meanline (.rtzt) file.
%
% ========================== WHY .rtzt ====================================
% BladeGen's meanline exchange format (.rtzt) requires exactly the four
% quantities per point that impellerGeometry.m already produces:
%       r        radial coordinate
%       theta    circumferential BLADE ANGLE (i.e. the wrap angle), RADIANS
%       z        axial coordinate
%       thickness blade thickness (0 where no blade exists)
% organised into span "layers".
%
% ================= THE SURFACE THAT IS EXPORTED ==========================
% One surface serves the aerodynamics and the CAD: the straight-line-element
% camber surface of bladeSurface.m,
%       X(f, zeta) = (1-f) X_h(zeta) + f X_s(zeta),   X = [x y z],
% Aungier (2000) eq (7-42), sec 7.5; Schiff (2013), p. 28. The throat, the
% leading-edge angles and the blade surfaces are all taken from it. Each
% layer of the file is that surface, converted point by point:
%       r = hypot(x, y),   theta = atan2(y, x),   z = z.
% theta is continued along the blade: the branch of atan2 nearest to the
% integrated wrap angle is taken, so it does not jump at +-180 deg.
%
% CORRECTED 2026-12-29 (docs/16). Until then r, theta and z were blended
% LINEARLY between hub and shroud. A straight line in r, theta, z is not a
% straight line in space when hub and shroud have different wrap angles. For
% the JetCat mode 1 default the inner layers were up to 1.49 mm away from the
% blade that was analysed, and their leading-edge angle up to 5.7 deg (5
% layers). Hub and shroud layers were right and are unchanged.
%
% FILE STRUCTURE (Ansys TurboSystem User's Guide 2025 R1, sec 9.6.2.1):
%       <NumBlades>
%       <NumSplitters>            0 = main blade only
%         <PitchFraction>         ignored for the main blade
%         <NumLayers> <ThickFlag> ThickFlag: N = normal, T = tangential
%           <SpanFraction> <NumPoints>
%             r  theta  z  thickness      (repeated NumPoints times)
%           ... repeated for each layer
% All values space-separated, theta in radians. The format holds no leading-
% or trailing-edge treatment: that is set in BladeGen after import (docs/16).
%
% ===================== IMPORTANT CONVENTION NOTES ========================
% 1. UNITS. The .rtzt spec does not state a unit; BladeGen models carry
%    their own unit setting. This writer defaults to METRES (SI, matching
%    the rest of this package). If your BladeGen model is set to mm, pass
%    'Units','mm'. GETTING THIS WRONG SCALES THE WHOLE IMPELLER -- check the
%    tip radius in BladeGen against r2 immediately after import.
%
% 2. THETA SIGN. impellerGeometry.m produces theta NEGATIVE for wrap against
%    the direction of rotation (see its header). BladeGen's sign convention
%    depends on the chosen rotation axis/direction of the model. If the
%    imported blade wraps the wrong way, flip it with 'ThetaSign',-1 rather
%    than editing the geometry module.
%
% 3. THICKNESS TYPE. The thickness of this package is normal to the 3D camber
%    SURFACE (Aungier sec 7.5; bladeSurface.m). The flag N says "normal
%    thickness". BladeGen's default type, "Normal to Meanline on Layer
%    Surface", measures it inside the surface of revolution of the layer
%    (User's Guide 2025 R1, sec 9.1.5.5.7, p. 245). Where the blade leans the
%    two differ by the secant of the lean angle. 'ThicknessAs' chooses:
%      'camberNormal' (default) the package's values, as before
%      'layerNormal'  those values times sec(lean), so that the default type
%                     of BladeGen gives the thickness that was analysed
%    The factor is at most 1.05 for the JetCat mode 1 default. Which of the
%    two BladeGen needs is an inference from its manual; docs/16 gives a check
%    in BladeGen. Pass 'ThickFlag','T' only if you converted the values.
%
% 4. LAYERS. Between two layers BladeGen interpolates by its own rule, not
%    along the straight lines. Linear interpolation of r, theta, z between
%    neighbouring layers would leave the JetCat mode 1 blade by up to 0.20 mm
%    (1.3 deg at the leading edge) with 5 layers, 0.04 mm (0.3 deg) with 11,
%    0.02 mm (0.2 deg) with 15 (docs/16). The guide asks for at least two
%    layers and advises five (sec 9.1.5.2.4, p. 220); Vista TF reads at most
%    15 (sec 14.2.6.7). Its Ruled Element setting (sec 9.1.5.5.5.2, p. 238)
%    joins hub and shroud by straight 3D lines, as here.
%    meanlineSolve passes opts.export.Nlayers.
%
% 5. TRAILING EDGE. The .rtzt file holds camber and thickness, not edges. The
%    flanks of the generated blade end normal to the camber, one short of r2
%    and one beyond it. 'TrailingEdge' chooses what is written IN ADDITION:
%      'normal'          (default) nothing, all files as before
%      'constantRadius'  the blade with both flanks cut at r2, Aungier p. 146,
%                        from bladeTrailingEdge.m:
%         <name>_te_r2_profile.curve   final flanks as closed profiles for
%                        TurboGrid, edge points marked le1 le2 te1 te2
%         <name>_te_r2_surfaces.csv    the same points
%         <name>_te_r2_extended.rtzt   camber continued beyond r2, for a cut
%                        at r2 in BladeGen. NOT a blade: it is too long
%    The ordinary .rtzt file stays the same. docs/16, section 5.
%    'Sections' chooses along which lines the final flanks are written, on the
%    same surface (bladeTrailingEdge.m):
%      'spanFraction'  (default) the files above, unchanged
%      'revolution'    each profile on a surface of revolution. Both edge points
%                      share r and z, hub and shroud profile lie on the
%                      contours, all profiles have the same number of points.
%                      Files <name>_te_r2_rev_profile.curve, _surfaces.csv, 12
%                      decimals
%    AXES  profile files have the shaft along z. The older <name>_hub.curve and
%    <name>_shroud.curve have it along x and run only from edge to edge: do not
%    load them together with a profile file.
%
% Inputs
%   geo   struct returned by impellerGeometry.m (uses zeta, hub_r, hub_z,
%         shr_r, shr_z, theta_h, theta_s, camber3D_hub, camber3D_shr, thick*)
%   ZI    number of main blades (integer)
%
% Optional name/value
%   'Dir'        output folder                      (default 'CAD_export')
%   'Name'       base filename (no extension)          (default 'impeller')
%   'Nlayers'    number of span layers to write, >= 2         (default 5)
%   'Units'      'm' or 'mm'                                 (default 'm')
%   'ThetaSign'  +1 or -1, flips wrap direction               (default +1)
%   'ThickFlag'  'N' or 'T'                                   (default 'N')
%   'ThicknessAs' 'camberNormal' or 'layerNormal', note 3 (default 'camberNormal')
%   'Splitters'  0 or 1                                        (default 0)
%   'PitchFrac'  splitter pitch fraction, used only if Splitters=1 (0.5)
%   'TurboGrid'  also write hub.curve/shroud.curve for TurboGrid (default true)
%   'TrailingEdge' 'normal' or 'constantRadius', note 5   (default 'normal')
%   'Sections'   'spanFraction' or 'revolution', note 5 (default 'spanFraction')
%   'Verbose'    print a summary                            (default true)
%
% Output
%   files   cell array of the filenames written
%   E       what went into the .rtzt file, before unit and sign: f (span
%           fractions), r, theta, z, thickness (points x layers) [m, rad],
%           secLean (points x layers), xyz (points x 3 x layers) [m]

p = inputParser;
p.addParameter('Dir', 'CAD_export');
p.addParameter('Name', 'impeller');
p.addParameter('Nlayers', 5);
p.addParameter('Units', 'm');
p.addParameter('ThetaSign', 1);
p.addParameter('ThickFlag', 'N');
p.addParameter('ThicknessAs', 'camberNormal');
p.addParameter('Splitters', 0);
p.addParameter('PitchFrac', 0.5);
p.addParameter('TurboGrid', true);
p.addParameter('TrailingEdge', 'normal');
p.addParameter('Sections', 'spanFraction');
p.addParameter('Verbose', true);
p.parse(varargin{:});
outDir  = p.Results.Dir;      base = p.Results.Name;
NL      = round(p.Results.Nlayers);
unitStr = lower(p.Results.Units);
tSign   = sign(p.Results.ThetaSign);
tFlag   = upper(p.Results.ThickFlag);
tAs     = p.Results.ThicknessAs;
splitF  = p.Results.Splitters;
pitchF  = p.Results.PitchFrac;
doTG    = p.Results.TurboGrid;
teMode  = p.Results.TrailingEdge;
secMode = p.Results.Sections;
chatty  = p.Results.Verbose;

if NL < 2, error('exportBladeGen: Nlayers must be >= 2 (hub and shroud).'); end
if tSign == 0, tSign = 1; end
switch unitStr
    case 'm',  sc = 1.0;
    case 'mm', sc = 1000.0;
    otherwise, error('exportBladeGen: Units must be ''m'' or ''mm''.');
end
if ~any(strcmp(tFlag,{'N','T'}))
    error('exportBladeGen: ThickFlag must be ''N'' or ''T''.');
end
if ~any(strcmp(tAs,{'camberNormal','layerNormal'})) || (strcmp(tAs,'layerNormal') && tFlag == 'T')
    error('exportBladeGen: ThicknessAs must be ''camberNormal'' or ''layerNormal'', the latter only with ThickFlag ''N''.');
end
if ~any(strcmp(teMode, {'normal','constantRadius'}))
    error('exportBladeGen: TrailingEdge must be ''normal'' or ''constantRadius''.');
end
if ~any(strcmp(secMode, {'spanFraction','revolution'}))
    error('exportBladeGen: Sections must be ''spanFraction'' or ''revolution''.');
end
if ~exist(outDir,'dir'), mkdir(outDir); end

% ---- pull and validate the geometry ------------------------------------
req = {'zeta','hub_r','hub_z','shr_r','shr_z','theta_h','theta_s','thick','camber3D_hub','camber3D_shr'};
for k = 1:numel(req)
    if ~isfield(geo, req{k})
        error('exportBladeGen: geo is missing field "%s" -- pass the struct from impellerGeometry.m.', req{k});
    end
end
hub_r = geo.hub_r(:);  hub_z = geo.hub_z(:);  th_h = geo.theta_h(:);
shr_r = geo.shr_r(:);  shr_z = geo.shr_z(:);  th_s = geo.theta_s(:);
tk    = geo.thick(:);
% Per-section thickness, so a spanwise taper actually reaches BladeGen.
% Before the thickness laws were added the blade was spanwise-uniform and a
% single column was correct; with Casey & Robinson eq (19.1) taper it is
% not, and writing geo.thick at every layer would silently discard the
% taper. Falls back to the single column for older geo structs.
if isfield(geo,'thick_hub') && isfield(geo,'thick_shr')
    tk_h = geo.thick_hub(:);
    tk_s = geo.thick_shr(:);
else
    tk_h = tk;  tk_s = tk;
end
if numel(tk_h) ~= numel(tk) || numel(tk_s) ~= numel(tk)
    error('exportBladeGen: per-section thickness arrays have inconsistent lengths.');
end
np = numel(hub_r);
if any([numel(hub_z),numel(shr_r),numel(shr_z),numel(th_h),numel(th_s),numel(tk)] ~= np)
    error('exportBladeGen: hub/shroud/theta/thickness arrays have inconsistent lengths.');
end
if any(hub_r < 0) || any(shr_r < 0)
    error('exportBladeGen: negative radius encountered -- geometry is invalid.');
end
if any(tk < 0)
    error('exportBladeGen: negative thickness encountered.');
end

files = {};

% ---- the authoritative surface, converted to r, theta, z ----------------
sf  = bladeSurface(geo, 'Nlayers', NL, 'ExportDir', '', 'Verbose', false);
E.f = sf.f;  E.xyz = sf.mean_xyz;
x = reshape(sf.mean_xyz(:,1,:), np, NL);  y = reshape(sf.mean_xyz(:,2,:), np, NL);
E.r = hypot(x, y);
E.z = reshape(sf.mean_xyz(:,3,:), np, NL);
thLin   = th_h*(1 - E.f) + th_s*E.f;              % integrated wrap: fixes the branch only
dTh     = atan2(y, x) - thLin;
E.theta = thLin + atan2(sin(dTh), cos(dTh));
if any(E.r(:) <= 0) || max(max(abs(E.theta - thLin))) > pi/2 || max(max(abs(diff(E.theta)))) > pi/2
    error('exportBladeGen: the wrap angle of the camber surface is not continuous -- hub and shroud wrap differ too much for straight line elements.');
end
E.secLean   = secantOfLean(sf);
E.thickness = sf.t_layer;
if strcmp(tAs, 'layerNormal'), E.thickness = E.thickness.*E.secLean; end

% ======================= 1) the .rtzt meanline file =====================
fn = fullfile(outDir, [base '.rtzt']);
fid = fopen(fn, 'w');
if fid < 0, error('exportBladeGen: cannot open %s for writing.', fn); end

fprintf(fid, '%d\n', round(ZI));      % number of main blades
fprintf(fid, '%d\n', splitF);         % splitter flag
fprintf(fid, '%.6f\n', pitchF);       % pitch fraction (ignored for main blade)
fprintf(fid, '%d %s\n', NL, tFlag);   % number of layers, thickness flag

for iL = 1:NL
    fprintf(fid, '%.6f %d\n', E.f(iL), np);         % span fraction 0 (hub) -> 1 (shroud)
    fprintf(fid, '%.8f %.8f %.8f %.8f\n', [E.r(:,iL)*sc, tSign*E.theta(:,iL), E.z(:,iL)*sc, E.thickness(:,iL)*sc].');
end
fclose(fid);
files{end+1} = fn;

% ================ 2) TurboGrid-style meridional curves ==================
% Plain 3-column x y z point lists; TurboGrid reads hub/shroud .curve files
% directly. Written in the same units as the .rtzt for consistency.
if doTG
    fnh = fullfile(outDir, [base '_hub.curve']);
    fid = fopen(fnh,'w');
    for j = 1:np, fprintf(fid, '%.8f %.8f %.8f\n', hub_z(j)*sc, hub_r(j)*sc, 0.0); end
    fclose(fid);  files{end+1} = fnh;

    fns = fullfile(outDir, [base '_shroud.curve']);
    fid = fopen(fns,'w');
    for j = 1:np, fprintf(fid, '%.8f %.8f %.8f\n', shr_z(j)*sc, shr_r(j)*sc, 0.0); end
    fclose(fid);  files{end+1} = fns;
end

% ========= 3) Angle/Thickness table for manual BladeGen entry ===========
% BladeEditor's 'Load BGD' path supports only BladeGen's Angle/Thickness
% mode, so a designer entering the blade by hand needs beta and thickness
% versus percent meridional rather than theta. That table is written here.
if isfield(geo,'beta_h') && isfield(geo,'beta_s')
    fnA = fullfile(outDir, [base '_angle_thickness.csv']);
    fid = fopen(fnA,'w');
    fprintf(fid, 'pct_meridional,beta_hub_deg,beta_shroud_deg,thickness_hub_%s,thickness_shroud_%s\n', ...
            unitStr, unitStr);
    for j = 1:np
        fprintf(fid, '%.6f,%.6f,%.6f,%.6f,%.6f\n', 100*geo.zeta(j), ...
                geo.beta_h(j)*180/pi, geo.beta_s(j)*180/pi, ...
                tk_h(j)*sc, tk_s(j)*sc);
    end
    fclose(fid);  files{end+1} = fnA;
end

% ================ 4) the blade cut at r2, in extra files ================
if strcmp(teMode, 'constantRadius')
    te = bladeTrailingEdge(geo, 'Nlayers', NL, 'Sections', secMode);
    stem = '_te_r2';  if strcmp(secMode, 'revolution'), stem = '_te_r2_rev'; end
    files = [files, writeCutBlade(te, fullfile(outDir, [base stem]), sc, tSign, unitStr)];
    gx = te.geo;
    if isfield(gx, 'beta_h'), gx = rmfield(gx, 'beta_h'); end      % no angle table for the long blade
    files = [files, exportBladeGen(gx, ZI, 'Dir', outDir, 'Name', [base '_te_r2_extended'], 'Nlayers', NL, 'Units', unitStr, ...
                    'ThetaSign', tSign, 'ThickFlag', tFlag, 'ThicknessAs', tAs, 'TurboGrid', false, 'Verbose', false)];
end

if chatty
    fprintf('\n--- ANSYS BladeGen EXPORT ---\n');
    fprintf('meanline file : %s\n', fn);
    fprintf('blades=%d  layers=%d  points/layer=%d  units=%s  thickness=%s  thetaSign=%+d\n', ...
            round(ZI), NL, np, unitStr, tFlag, tSign);
    fprintf('r range  : %.4f -> %.4f %s\n', min(hub_r)*sc, max(shr_r)*sc, unitStr);
    fprintf('z range  : %.4f -> %.4f %s\n', min(min(hub_z),min(shr_z))*sc, ...
            max(max(hub_z),max(shr_z))*sc, unitStr);
    fprintf('theta    : hub %.2f deg, shroud %.2f deg (after sign)\n', ...
            tSign*th_h(end)*180/pi, tSign*th_s(end)*180/pi);
    fprintf('thickness: %.4f -> %.4f %s (%s; largest sec(lean) %.4f)\n', min(E.thickness(:))*sc, max(E.thickness(:))*sc, unitStr, tAs, max(E.secLean(:)));
    fprintf(['CHECK ON IMPORT: verify the tip radius reads %.4f %s in BladeGen.\n' ...
             'If the blade wraps the wrong way, re-export with ''ThetaSign'',-1.\n'], ...
             max(shr_r)*sc, unitStr);
    for k = 1:numel(files), fprintf('  wrote %s\n', files{k}); end
end

end

% ======================================================================
function files = writeCutBlade(te, stem, sc, tSign, unitStr)
% Final flanks of bladeTrailingEdge.m. Profile file: TurboGrid User's Guide
% 2024 R2, sec 10.3.6.3.1.2.1 and 10.3.6.3.1.4: a line with # before each
% profile, hub to shroud, points x y z in a closed loop, edge points marked
% in a fourth field. Order: along pres to r2, back along suct.
files = {[stem '_profile.curve'], [stem '_surfaces.csv']};  fid = [0 0];  v = '%.8f %.8f %.8f';  w = '%.8f,%.8f,%.8f,%.8f\n';
if strcmp(te.sections, 'revolution'), v = strrep(v, '.8', '.12');  w = strrep(w, '.8', '.12'); end
for k = 1:2, fid(k) = fopen(files{k}, 'w');  if fid(k) < 0, error('exportBladeGen: cannot open %s for writing.', files{k}); end, end
fprintf(fid(2), 'layer_frac,point,side,x_%s,y_%s,z_%s,r_%s\n', unitStr, unitStr, unitStr, unitStr);
for k = 1:numel(te.f)
    P = te.pres{k}*sc;  S = te.suct{k}*sc;  P(:,2) = tSign*P(:,2);  S(:,2) = tSign*S(:,2);
    fprintf(fid(1), '# Profile %d at span %.6f, %s\n', k, te.f(k), unitStr);
    fprintf(fid(1), [v ' le1\n'], P(1,:));  fprintf(fid(1), [v '\n'], P(2:end-1,:).');  fprintf(fid(1), [v ' te1\n'], P(end,:));
    fprintf(fid(1), [v ' te2\n'], S(end,:));  fprintf(fid(1), [v '\n'], flipud(S(2:end-1,:)).');  fprintf(fid(1), [v ' le2\n'], S(1,:));
    fprintf(fid(1), [v '\n'], P(1,:));
    for q = 1:2
        if q == 1, F = P;  c = 'P'; else, F = S;  c = 'S'; end
        for j = 1:size(F, 1), fprintf(fid(2), ['%.6f,%d,%s,' w], te.f(k), j, c, F(j,:), hypot(F(j,1), F(j,2))); end
    end
end
fclose(fid(1));  fclose(fid(2));
end

% ======================================================================
function q = secantOfLean(sf)
% Ratio of the thickness measured inside the layer's surface of revolution,
% normal to the meanline, to the thickness normal to the camber surface.
% S  tangent of the meanline (differences as in bladeSurface.m)
% n  normal of the surface of revolution = e_theta x (meridional part of S)
% v  = n x S, in the layer surface and normal to the meanline
% q  = 1/|v . T|, T the unit normal of the camber surface.
[N, ~, NL] = size(sf.mean_xyz);  q = ones(N, NL);
for k = 1:NL
    X = sf.mean_xyz(:,:,k);  S = zeros(N,3);
    S(2:N-1,:) = X(3:N,:) - X(1:N-2,:);  S(1,:) = X(2,:) - X(1,:);  S(N,:) = X(N,:) - X(N-1,:);
    r  = hypot(X(:,1), X(:,2));  er = [X(:,1)./r, X(:,2)./r, zeros(N,1)];  et = [-er(:,2), er(:,1), zeros(N,1)];
    m  = S - [sum(S.*et, 2), sum(S.*et, 2), sum(S.*et, 2)].*et;
    v  = cross(cross(et, m, 2), S, 2);  L = sqrt(sum(v.^2, 2));
    q(:,k) = 1./abs(sum(v.*sf.normal(:,:,k), 2)./L);
end
end
