function C = checkBladeGenReturn(rtztFile, geo, ZI, varargin)
% CHECKBLADEGENRETURN  Is the blade that came back from BladeGen the blade
% that was analysed? Every item gets pass, fail or unverified.
%
%   C = checkBladeGenReturn('returned_15.rtzt', design.geom, design.outer.ZI_round)
%   C = checkBladeGenReturn(..., 'Units','mm', 'ThetaSign',-1, 'Layers',15)
%   C = checkBladeGenReturn(..., 'Profile','profile.curve', 'ProfileUnits','m', 'Edge','constantRadius')
%
% PURPOSE  Written after the independent review of 29 December 2026: the first
%   comparison measured only how near the returned points lie to the camber
%   surface, so a wrong blade count, a wrong thickness or half a blade passed.
%   The state of the package's own tests says nothing about a returned file.
%
% INPUT  rtztFile  meanline data exported by BladeGen ('' if there is none)
%   geo, ZI       analysed geometry and its blade count
% OPTIONS
%   'Units','ProfileUnits'  'm' or 'mm'                              ('m')
%   'ThetaSign'  sign used at export (+1)
%   'Layers'     layers that were exported; [] = do not compare       ([])
%   'Profile'    blade profiles exported for TurboGrid ('')
%   'Edge'       trailing edge intended: 'normal' or 'constantRadius' ('normal')
%   'TolDist'    coordinates and thickness [m]                       (5e-6)
%   'TolAngle'   metal angles [deg]                                  (0.05)
%   'TolArea'    throat area, relative                               (1e-3)
%   'TolPair'    difference of both corners in z and in r that counts as
%                rounding [m]; between this and TolDist: unverified   (2e-8)
%   'Spans'      sections of the common grid for the throat           (41)
%   'TolClock'   clocking left between layers [deg]                  (0.01)
%   'File'       text file for the report ('')
%
% TOLERANCES  Assumptions of this project, no ANSYS values. The feasibility
%   map has a point that loses its status with 0.31 % less throat area
%   (docs/16, section 7). 0.1 % is a third of that. A gap of 5.5 mm changes by
%   0.1 % with 5.5 um of blade thickness; hence 5 um. TolPair is twice the last
%   digit of a file in metres with eight decimals.
%
% OUTPUT  struct C
%   item      struct array: name, status, value (text), limit (text), note
%   camber    status of everything the meanline file can show
%   surfaces  status of the flanks and edges; unverified without 'Profile'
%   status    the worse of the two: fail, then unverified, then pass
%   D         rtztAgainstSurface struct; P  profileAgainstBlade struct
% A meanline file holds no edge treatment and no flank, so without profiles
% the transfer as a whole stays UNVERIFIED, whatever the camber says.
p = inputParser;  p.addParameter('Units', 'm');  p.addParameter('ProfileUnits', 'm');  p.addParameter('ThetaSign', 1);  p.addParameter('Layers', []);  p.addParameter('Profile', '');
p.addParameter('Edge', 'normal');  p.addParameter('TolDist', 5e-6);  p.addParameter('TolAngle', 0.05);  p.addParameter('TolArea', 1e-3);  p.addParameter('TolPair', 2e-8);  p.addParameter('Spans', 41);  p.addParameter('TolClock', 0.01);  p.addParameter('File', '');
p.parse(varargin{:});  o = p.Results;  deg = pi/180;  C.item = struct('part', {}, 'name', {}, 'status', {}, 'value', {}, 'limit', {}, 'note', {});  C.D = [];  C.P = [];
r2 = geo.hub_r(end);  geoItems = {'camber, file to blade', 'camber, blade to file', 'leading edge reached', 'trailing edge reached', 'hub and shroud layers', 'metal angle, leading edge', 'metal angle, trailing edge', 'thickness', 'clocking'};

% ================= the meanline file =====================================
R = [];
if ~isempty(rtztFile)
    try, R = rtztFile;  if ~isstruct(R), R = readRtzt(char(rtztFile)); end,  add('c', 'file format', true, 'read', '', '');
    catch err, add('c', 'file format', false, 'not read', '', err.message);  R = []; end
end
if isempty(R)
    if isempty(rtztFile), add('c', 'meanline file', NaN, 'none', '', 'no file given'); end
else
    B = R.blade(1);  sc = unit(o.Units);
    add('c', 'main blades', R.nBlades == ZI, sprintf('%d', R.nBlades), sprintf('%d', ZI), '');
    add('c', 'splitter blades', R.nSplitters == 0, sprintf('%d', R.nSplitters), '0', '');
    st = NaN;  if any(B.flag == 'N'), st = true; elseif ~isempty(B.flag), st = false; end
    add('c', 'thickness flag', st, ['''' B.flag ''''], '''N''', 'the flag does not say which normal; see the item thickness');
    k = max(cellfun(@max, B.r))*sc/r2;  ok = k > 0.5 && k < 2;               % a cut or long blade is not a unit error
    note = '';  if ~ok, note = 'length unit or scale is wrong; nothing below can be compared'; end
    add('c', 'length unit', ok, sprintf('tip radius %.4f mm', 1e3*k*r2), sprintf('near %.4f mm', 1e3*r2), note);
    wF = o.ThetaSign*(B.theta{1}(end) - B.theta{1}(1));  wD = geo.theta_h(end) - geo.theta_h(1);  sg = wF*wD > 0;
    note = '';  if ~sg, note = 'blade leans the other way: repeat with ThetaSign, or the rotation in BladeGen is wrong'; end
    add('c', 'wrap direction', sg, sprintf('%.4f deg', wF/deg), sprintf('%.4f deg', wD/deg), note);
    if ok && sg
        t0 = cellfun(@(t) o.ThetaSign*t(1), B.theta);  t0 = atan2(sin(t0), cos(t0));  c0 = median(t0) - geo.theta_h(1);
        D = rtztAgainstSurface(R, geo, 'Units', o.Units, 'ThetaSign', o.ThetaSign, 'Theta0', c0);  C.D = D;  L = D.layer;
        add('c', 'clocking', max(abs(t0 - median(t0)))/deg < o.TolClock, sprintf('%.4f deg removed, %.1e deg left between layers', c0/deg, max(abs(t0 - median(t0)))/deg), sprintf('%g deg', o.TolClock), '');
        f0 = [L.f0];  e = max(abs(f0([1 end]) - [0 1]));  h = sqrt(sum((geo.camber3D_shr(end,:) - geo.camber3D_hub(end,:)).^2));
        ok = numel(f0) >= 2 && e*h < o.TolDist && all(diff(f0) > 0);  add('c', 'hub and shroud layers', ok, sprintf('span %.5f to %.5f', f0(1), f0(end)), '0 to 1', '');
        if isempty(o.Layers), add('c', 'number of layers', NaN, sprintf('%d', numel(f0)), 'not given', 'give ''Layers''');
        else, add('c', 'number of layers', numel(f0) == o.Layers, sprintf('%d', numel(f0)), sprintf('%d', o.Layers), ''); end
        dist('camber, file to blade', D.maxDist, '');
        dist('camber, blade to file', D.maxBack, 'a part of the blade is missing, or the file has too few points');
        dist('leading edge reached', max([L.gapLE]), '');  dist('trailing edge reached', max([L.gapTE]), '');
        ang('metal angle, leading edge', D.maxBeta);  ang('metal angle, trailing edge', D.maxBetaTE);
        s = [L.secRatio];  note = '';
        if D.maxThick >= o.TolDist && max(abs(s - 1)) < 0.002, note = 'agrees with design thickness times sec(lean): the file is normal on the layer surface'; end
        add('c', 'thickness', D.maxThick < o.TolDist, sprintf('%.6f mm, median ratio %.5f', 1e3*D.maxThick, median([L.thickRatio])), sprintf('%.4f mm', 1e3*o.TolDist), note);
    else
        for k = 1:numel(geoItems), add('c', geoItems{k}, NaN, 'not compared', '', 'unit or direction first'); end
    end
end

% ================= pressure and suction surfaces ==========================
if isempty(o.Profile)
    for k = {'flanks', 'corner radius', 'metal on r2 per blade', 'throat area'}, add('s', k{1}, NaN, 'not compared', '', 'a meanline file does not hold it; export the profiles for TurboGrid'); end
else
    P = o.Profile;  sc = unit(o.ProfileUnits);
    try, if ~isstruct(P), P = readProfileCurve(char(P)); end,  add('s', 'profile format', true, sprintf('%d profiles', numel(P)), '', '');
    catch err, add('s', 'profile format', false, 'not read', '', err.message);  P = []; end
    if ~isempty(P), surfaces(P, sc); end
end
C.camber = worst('c');  C.surfaces = worst('s');  C.status = worst('cs');
if ~isempty(o.File), fid = fopen(o.File, 'w');  show(fid);  fclose(fid); end
if nargout == 0, show(1); end

    function surfaces(P, sc)
        for k = 1:numel(P), P(k).xyz = P(k).xyz*sc;  P(k).xyz(:,2) = o.ThetaSign*P(k).xyz(:,2); end
        km = max(arrayfun(@(a) max(hypot(a.xyz(:,1), a.xyz(:,2))), P))/r2;
        if km < 0.5 || km > 2, add('s', 'length unit', false, sprintf('largest radius %.4f mm', 1e3*km*r2), sprintf('%.4f mm', 1e3*r2), 'length unit or scale is wrong'); return; end
        Q = profileAgainstBlade(P, geo, ZI, 'Edge', o.Edge, 'Spans', o.Spans);  C.P = Q;  n = Q.n;  u = 1e3*o.TolDist;  cut = strcmp(o.Edge, 'constantRadius');
        add('s', 'clocking of the profiles', true, sprintf('%.5f deg removed', Q.clocking/deg), '', '');
        % ---- coverage
        note = '';  w = NaN;  if isempty(o.Layers), lim = 'not given';  note = 'give ''Layers'''; else, lim = sprintf('%d', o.Layers);  if n == o.Layers, w = true; else, note = 'other sampling is no other blade: record the new spans'; end, end
        add('s', 'number of profiles', w, sprintf('%d', n), lim, note);
        w = true;  note = '';  nom = 1/max(n - 1, 1);  if ~isempty(o.Layers), nom = 1/(o.Layers - 1); end
        if ~Q.order, w = false;  note = 'order must be hub to shroud, no section twice'; elseif Q.gap > 1.5*nom, w = NaN;  note = 'sections are missing between hub and shroud'; end
        add('s', 'span coverage', w, sprintf('span %.5f to %.5f, largest gap %.4f', Q.f(1), Q.f(n), Q.gap), sprintf('gap below %.4f', 1.5*nom), note);
        add('s', 'hub and shroud profiles', max(abs(Q.f([1 n]) - [0 1])) < 2e-3, sprintf('span %.5f to %.5f', Q.f(1), Q.f(n)), '0 to 1', '');
        add('s', 'points along the flanks', Q.step < 0.05, sprintf('largest gap %.2f %% of the length', 100*Q.step), '5 %', '');
        add('s', 'flanks', Q.flank < o.TolDist, sprintf('%.6f mm from half the thickness, 5 to 95 %% of the length', 1e3*Q.flank), sprintf('%.4f mm', u), '');
        % ---- the marked corners
        st = Q.markState;  bad = ~ismember(st, {'ok', 'missing'});  mis = strcmp(st, 'missing');  w = true;  note = 'corners measured at the marks';
        if any(bad), k = find(bad, 1);  w = false;  note = sprintf('profile %d: %s, %.4f mm off. A wrong label; the shape is judged at the corners found', k, st{k}, 1e3*Q.markOff(k));
        elseif any(mis), w = NaN;  note = 'no label is no wrong label; corners found from the shape, confirm them in TurboGrid'; end
        add('s', 'edge markers te1, te2', w, sprintf('%d right, %d missing, %d wrong', n - sum(bad) - sum(mis), sum(mis), sum(bad)), sprintf('%d right', n), note);
        if any(Q.corners == 0), add('s', 'sharp corners', NaN, sprintf('%d profiles without', sum(Q.corners == 0)), '0', 'rounded edge? the last point of each flank is used below'); end
        e = max(max(abs(Q.r - Q.rRef)));  note = 'uncut edge, normal to the camber';  if cut, note = 'both corners must lie on r2'; end
        add('s', 'corner radius', e < o.TolDist, sprintf('pres %.5f to %.5f, suct %.5f to %.5f mm', 1e3*min(Q.r(1,:)), 1e3*max(Q.r(1,:)), 1e3*min(Q.r(2,:)), 1e3*max(Q.r(2,:))), sprintf('within %.4f mm', u), note);
        [e, k] = max(Q.pairZ);  pair('corners, same axial station', e, k);
        if cut, [e, k] = max(Q.pairR);  pair('corners, same radius', e, k); end
        if cut
            w = 1e3*r2*(1 - cos(max(Q.arc)/2/r2));
            if all(Q.nBetween > 0), add('s', 'edge between the corners', max(Q.offEdge) < o.TolDist, sprintf('%d points or more, up to %.5f mm from r2', min(Q.nBetween), 1e3*max(Q.offEdge)), sprintf('%.4f mm', u), '');
            else, add('s', 'edge between the corners', NaN, 'no points there', '', sprintf('on a straight chord the middle would lie %.4f mm inside r2: look at the meshed edge', w)); end
        end
        e = max(abs(Q.reach(:)));  add('s', 'edge reaches hub and shroud', e < o.TolDist, sprintf('hub %+.5f %+.5f, shroud %+.5f %+.5f mm; width %.5f and %.5f mm', 1e3*Q.reach, 1e3*Q.width), sprintf('%.4f mm; width %.5f mm', u, 1e3*Q.widthRef), 'pres, suct: axial distance from the end of the contour');
        e = max(abs(Q.metal - Q.metalRef));  if any(isnan(Q.metal)), e = Inf; end
        add('s', 'metal on r2 per blade', e < o.TolDist, sprintf('%.5f to %.5f mm, off by up to %.5f mm', 1e3*min(Q.metal), 1e3*max(Q.metal), 1e3*e), sprintf('%.5f mm, within %.4f mm', 1e3*mean(Q.metalRef), u), sprintf('design equation %.5f mm', 1e3*Q.metalDesign));
        w = 100*ZI*o.TolDist/(2*pi*r2);  add('s', 'blockage on r2', abs(Q.blockage - Q.blockageRef) < w, sprintf('%.4f %% with %d blades', Q.blockage, ZI), sprintf('%.4f %%, within %.4f', Q.blockageRef, w), sprintf('design equation %.4f %%; the blade count is the design''s, a profile file has none', Q.blockageDesign));
        e = max(Q.wall);  w = NaN;  note = 'sections do not run along the walls: see that the mesh closes there';  if e < o.TolDist, w = true;  note = ''; end
        add('s', 'end sections on the walls', w, sprintf('hub %.4f, shroud %.4f mm away', 1e3*Q.wall), sprintf('%.4f mm', u), note);
        % ---- throat on the common grid
        if isnan(Q.A), add('s', 'throat area', NaN, 'not compared', '', 'needs ordered sections'); else
            t = Q.A/Q.Aref - 1;  s = Q.Asam/Q.Aref - 1;  w = abs(t) < o.TolArea;  note = sprintf('both blades on %d even spans; the sampling of the file alone gives %+.4f %%', Q.spans, 100*s);
            if abs(s) > o.TolArea/2, w = NaN;  note = [note, ', too much to judge']; end
            add('s', 'throat area', w, sprintf('%.3f mm2, %+.4f %%; smallest gap differs by up to %.5f mm', 1e6*Q.A, 100*t, 1e3*max(abs(Q.gapWidth - Q.gapWidthRef))), sprintf('%.3f mm2, %g %%', 1e6*Q.Aref, 100*o.TolArea), note);
        end
        add('s', 'leading edge shape', NaN, sprintf('foremost point at %.2f %% of the length', 100*Q.zetaMin), '', 'compare by eye: the solver uses a blunt edge');
    end
    function pair(name, e, k)
        w = e <= o.TolPair;  note = '';
        if ~w && e < o.TolDist, w = NaN;  note = sprintf('profile %d; more than rounding. TurboGrid takes an edge as cut-off if r and z of both corners agree and states no tolerance: look what it made of it', k); elseif ~w, note = sprintf('profile %d', k); end
        add('s', name, w, sprintf('%.6f mm apart', 1e3*e), sprintf('%.6f mm, or %.4f to look at', 1e3*o.TolPair, 1e3*o.TolDist), note);
    end
    function add(part, name, ok, value, limit, note)
        if isnan(ok), st = 'unverified'; elseif ok, st = 'pass'; else, st = 'fail'; end
        C.item(end+1) = struct('part', part, 'name', name, 'status', st, 'value', value, 'limit', limit, 'note', note);
    end
    function dist(name, v, note)
        if ~(v >= o.TolDist), note = ''; end
        w = v < o.TolDist;  if isnan(v), w = NaN; end
        add('c', name, w, sprintf('%.6f mm', 1e3*v), sprintf('%.4f mm', 1e3*o.TolDist), note);
    end
    function ang(name, v)
        w = v/deg < o.TolAngle;  if isnan(v), w = NaN; end
        add('c', name, w, sprintf('%.5f deg', v/deg), sprintf('%g deg', o.TolAngle), '');
    end
    function s = worst(parts)
        a = {C.item(ismember([C.item.part], parts)).status};
        if any(strcmp(a, 'fail')), s = 'fail'; elseif isempty(a) || any(strcmp(a, 'unverified')), s = 'unverified'; else, s = 'pass'; end
    end
    function show(fid)
        fprintf(fid, 'RETURNED GEOMETRY: %s   (camber: %s, surfaces: %s)\n', upper(C.status), C.camber, C.surfaces);
        for k = 1:numel(C.item), a = C.item(k);  fprintf(fid, '  %-10s  %-26s %-52s [%s] %s\n', a.status, a.name, a.value, a.limit, a.note); end
    end
end

function s = unit(u)
switch lower(u), case 'm', s = 1; case 'mm', s = 1e-3; otherwise, error('checkBladeGenReturn: unit must be m or mm.'); end
end
