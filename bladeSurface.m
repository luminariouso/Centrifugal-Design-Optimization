function surf = bladeSurface(geo, varargin)
% BLADESURFACE  Build the pressure and suction blade surfaces by imposing
% the thickness distribution normal to the blade MEAN surface.
%
%   surf = bladeSurface(geo)                       % 5 spanwise layers
%   surf = bladeSurface(geo, 'Nlayers', 11, 'ExportDir', 'CAD_export')
%
% ===================== WHY THIS EXISTS ================================
% impellerGeometry produces the blade MEAN CAMBER surface plus a thickness
% distribution. Until now the pressure and suction surfaces existed only as
% an instruction in the parameter file telling the CAD user to "offset
% +/- thickness/2 normal to camber". That is not equivalent to doing it
% properly, for the reason Aungier (2000) sec. 7.5 states: "The blade
% thickness must be imposed on the mean line coordinates in a direction
% normal to the mean blade surface to obtain the blade surface
% coordinates." For a three-dimensional straight-line-element blade with
% rake, the normal to the mean SURFACE is not the normal within the
% meridional plane, so offsetting by hand in CAD gives a different -- and
% thinner where the blade is raked -- blade than the design intends.
%
% METHOD, following Aungier sec. 7.5 eqs. (7-40) to (7-45):
%   S  unit vector tangent to the blade mean line in the stream surface
%   B  unit vector along the defining straight-line element of the blade
%   T  = S x B, normal to the blade mean surface, eq (7-40)/(7-45)
%   surface = mean +/- (t/2) * T_hat
%
% B is taken analytically from Aungier eq (7-42) for the 3D straight-line
% element blade,
%       B = [x_s - x_h, y_s - y_h, z_s - z_h] / L,
% which is exactly the ruled-surface generator impellerGeometry already
% builds, so no transcription is involved.
%
% S is obtained by numerical differentiation of the generated camber curve
% with respect to the meridional parameter, rather than from Aungier's
% closed-form eq (7-41). This is a DELIBERATE substitution: eq (7-41) in
% the available scan is garbled (the S_y and S_z lines do not transcribe
% unambiguously), and differentiating the surface that was actually
% generated is both equivalent and free of transcription risk. The cross
% product, the normalisation and the +/- t/2 offset are Aungier's method
% unchanged. Central differences are used in the interior and one-sided
% differences at the ends.
% ======================================================================
%
% ---------------------- BETWEEN HUB AND SHROUD -------------------------
% Two formulations. geo.flanks or 'Flanks' selects:
%   'normal' (default) +-t/2 along the local normal of the camber surface at
%            EVERY span; t linear in span. A choice of this package.
%   'ruled'  +-t/2 along the normal at hub and shroud only; between them the
%            pressure points are joined by straight lines, and the suction
%            points likewise. Aungier (2000), sec 7.5, p. 146, for three-
%            dimensional blades; Schiff (2013), p. 46, after (4.49).
% The two agree at hub and shroud and share the camber surface: the mid point
% of the ruled flanks is (1-f) X_h + f X_s as well. Between, the ruled blade
% is thinner, because the hub and shroud normals point in different
% directions. t_layer then holds the thickness left normal to the camber,
% (pres - suct) . T. For review, docs/18; not the default.
% ======================================================================
%
% Inputs
%   geo   struct from impellerGeometry. Requires camber3D_hub,
%         camber3D_shr, zeta; uses thick_hub/thick_shr when present and
%         falls back to the single thick column otherwise.
% Options
%   'Nlayers'    spanwise layers from hub (0) to shroud (1)   (default 5)
%   'ExportDir'  folder for CSV export; '' disables           (default '')
%   'Name'       base filename                          (default 'impeller')
%   'Verbose'                                                 (default false)
%   'Flanks'     'normal' or 'ruled'     (default geo.flanks, else 'normal')
%
% Output struct "surf"
%   f           (1 x NL) span fraction of each layer
%   mean_xyz    (N x 3 x NL) blade mean (camber) surface [m]
%   pres_xyz    (N x 3 x NL) pressure-side surface [m]
%   suct_xyz    (N x 3 x NL) suction-side surface [m]
%   normal      (N x 3 x NL) unit normal to the mean surface
%   t_layer     (N x NL) thickness used at each point [m]
%   minThick    smallest thickness written [m]
%   maxSkew     largest deviation of the S,B angle from 90 deg [deg] -- a
%               diagnostic: where S and B are close to parallel the normal
%               is ill-conditioned and the offset is unreliable.
%   files       exported file list

p = inputParser;
p.addParameter('Nlayers',   5);
p.addParameter('ExportDir', '');
p.addParameter('Name',      'impeller');
p.addParameter('Verbose',   false);
p.addParameter('Flanks',    '');
p.parse(varargin{:});
flanks = p.Results.Flanks;
if isempty(flanks), flanks = 'normal';  if isfield(geo, 'flanks'), flanks = geo.flanks; end, end
if ~any(strcmp(flanks, {'normal','ruled'})), error('bladeSurface: Flanks must be ''normal'' or ''ruled''.'); end
NL     = p.Results.Nlayers;
expDir = p.Results.ExportDir;
base   = p.Results.Name;
chatty = p.Results.Verbose;

req = {'camber3D_hub','camber3D_shr','zeta'};
for k = 1:numel(req)
    if ~isfield(geo, req{k})
        error('bladeSurface: geo is missing required field ''%s''.', req{k});
    end
end
if NL < 2
    error('bladeSurface: ''Nlayers'' must be at least 2 (hub and shroud).');
end

Xh = geo.camber3D_hub;      % N x 3, columns [x y z]
Xs = geo.camber3D_shr;
N  = size(Xh,1);
if size(Xs,1) ~= N
    error('bladeSurface: hub and shroud camber curves have different lengths.');
end

if isfield(geo,'thick_hub') && isfield(geo,'thick_shr')
    th_h = geo.thick_hub(:);
    th_s = geo.thick_shr(:);
else
    th_h = geo.thick(:);
    th_s = geo.thick(:);
end

f = linspace(0, 1, NL);
mean_xyz = zeros(N,3,NL);
pres_xyz = zeros(N,3,NL);
suct_xyz = zeros(N,3,NL);
normals  = zeros(N,3,NL);
t_layer  = zeros(N,NL);
maxSkew  = 0;

% B: defining line element, Aungier eq (7-42). Constant along the element,
% so one vector per streamwise station.
Bvec = Xs - Xh;
Lvec = sqrt(sum(Bvec.^2, 2));
if any(Lvec < eps)
    error(['bladeSurface: hub and shroud camber coincide at some station -- ' ...
           'the line element has zero length, so no surface normal exists.']);
end
Bhat = Bvec ./ Lvec;

for iL = 1:NL
    % ruled surface between the hub and shroud camber curves
    Xm = (1-f(iL))*Xh + f(iL)*Xs;
    tL = (1-f(iL))*th_h + f(iL)*th_s;

    % S: tangent along the mean line, by central/one-sided differences
    S = zeros(N,3);
    S(2:N-1,:) = Xm(3:N,:) - Xm(1:N-2,:);
    S(1,:)     = Xm(2,:)   - Xm(1,:);
    S(N,:)     = Xm(N,:)   - Xm(N-1,:);
    Sn = sqrt(sum(S.^2,2));
    if any(Sn < eps)
        error('bladeSurface: repeated camber point at layer %d -- S is undefined.', iL);
    end
    Shat = S ./ Sn;

    % T = S x B, eq (7-40)/(7-45), then normalise
    T = cross(Shat, Bhat, 2);
    Tn = sqrt(sum(T.^2,2));
    % |S x B| = sin(angle between them); near-parallel => ill-conditioned
    skew = abs(90 - asin(min(max(Tn,0),1))*180/pi);
    maxSkew = max(maxSkew, max(skew));
    if any(Tn < 1e-6)
        error(['bladeSurface: mean-line tangent and line element are parallel ' ...
               'at layer %d -- the surface normal is degenerate.'], iL);
    end
    That = T ./ Tn;

    mean_xyz(:,:,iL) = Xm;
    normals(:,:,iL)  = That;
    t_layer(:,iL)    = tL;
    pres_xyz(:,:,iL) = Xm + 0.5*tL.*That;
    suct_xyz(:,:,iL) = Xm - 0.5*tL.*That;
end

if strcmp(flanks, 'ruled')                       % Aungier p. 146, Schiff p. 46
    for iL = 2:NL-1
        pres_xyz(:,:,iL) = (1-f(iL))*pres_xyz(:,:,1) + f(iL)*pres_xyz(:,:,NL);
        suct_xyz(:,:,iL) = (1-f(iL))*suct_xyz(:,:,1) + f(iL)*suct_xyz(:,:,NL);
        t_layer(:,iL)    = sum((pres_xyz(:,:,iL) - suct_xyz(:,:,iL)).*normals(:,:,iL), 2);
    end
end

surf.f        = f;
surf.mean_xyz = mean_xyz;
surf.pres_xyz = pres_xyz;
surf.suct_xyz = suct_xyz;
surf.normal   = normals;
surf.t_layer  = t_layer;
surf.minThick = min(t_layer(:));
surf.maxSkew  = maxSkew;
surf.files    = {};

if surf.minThick <= 0
    warning('bladeSurface: non-positive thickness encountered (%.3g m).', surf.minThick);
end
if maxSkew > 60
    warning(['bladeSurface: mean-line tangent and line element deviate from ' ...
             'perpendicular by up to %.0f deg; the normal offset is poorly ' ...
             'conditioned there.'], maxSkew);
end

if ~isempty(expDir)
    if ~exist(expDir,'dir'), mkdir(expDir); end
    fn = fullfile(expDir, [base '_blade_surfaces.csv']);
    fid = fopen(fn,'w');
    fprintf(fid, 'layer_frac,zeta,side,x_mm,y_mm,z_mm,thickness_mm\n');
    for iL = 1:NL
        for j = 1:N
            fprintf(fid, '%.6f,%.6f,P,%.8f,%.8f,%.8f,%.6f\n', f(iL), geo.zeta(j), ...
                    pres_xyz(j,1,iL)*1000, pres_xyz(j,2,iL)*1000, ...
                    pres_xyz(j,3,iL)*1000, t_layer(j,iL)*1000);
        end
        for j = 1:N
            fprintf(fid, '%.6f,%.6f,S,%.8f,%.8f,%.8f,%.6f\n', f(iL), geo.zeta(j), ...
                    suct_xyz(j,1,iL)*1000, suct_xyz(j,2,iL)*1000, ...
                    suct_xyz(j,3,iL)*1000, t_layer(j,iL)*1000);
        end
    end
    fclose(fid);
    surf.files{end+1} = fn;
end

if chatty
    fprintf(['bladeSurface: %d layers x %d points, thickness %.4f-%.4f mm, ' ...
             'max S/B skew %.1f deg\n'], NL, N, min(t_layer(:))*1000, ...
             max(t_layer(:))*1000, maxSkew);
end
end
