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
%   'TolClock'   clocking left between layers [deg]                  (0.01)
%   'File'       text file for the report ('')
%
% TOLERANCES  Assumptions of this project, no ANSYS values. The feasibility
%   map has a point that loses its status with 0.31 % less throat area
%   (docs/16, section 7). 0.1 % is a third of that. A gap of 5.5 mm changes by
%   0.1 % with 5.5 um of blade thickness; hence 5 um.
%
% OUTPUT  struct C
%   item      struct array: name, status, value (text), limit (text), note
%   camber    status of everything the meanline file can show
%   surfaces  status of the flanks and edges; unverified without 'Profile'
%   status    the worse of the two: fail, then unverified, then pass
%   D         rtztAgainstSurface struct; P  profile numbers
% A meanline file holds no edge treatment and no flank, so without profiles
% the transfer as a whole stays UNVERIFIED, whatever the camber says.
p = inputParser;  p.addParameter('Units', 'm');  p.addParameter('ProfileUnits', 'm');  p.addParameter('ThetaSign', 1);  p.addParameter('Layers', []);  p.addParameter('Profile', '');
p.addParameter('Edge', 'normal');  p.addParameter('TolDist', 5e-6);  p.addParameter('TolAngle', 0.05);  p.addParameter('TolArea', 1e-3);  p.addParameter('TolClock', 0.01);  p.addParameter('File', '');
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
    for k = {'flanks', 'trailing edge radius', 'throat area'}, add('s', k{1}, NaN, 'not compared', '', 'a meanline file does not hold it; export the profiles for TurboGrid'); end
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
        te = bladeTrailingEdge(geo, 'Nlayers', 3);  gx = te.geo;  n = numel(P);  zG = geo.zeta(:);  N = numel(zG);  F = zeros(N, 3, n, 2);  fl = 0;  f0 = zeros(1, n);  rE = zeros(2, n);  z1 = 0;  cl = [];
        for k = 1:n                                       % clocking, first guess: marked leading-edge points, else the foremost point
            X = P(k).xyz*sc;  X(:,2) = o.ThetaSign*X(:,2);  P(k).xyz = X;  i = find(strncmp(P(k).mark, 'le', 2));  if isempty(i), [~, i] = min(X(:,3)); end
            cl(k) = atan2(mean(X(i,2)), mean(X(i,1))); %#ok<AGROW>
        end
        km = max(arrayfun(@(a) max(hypot(a.xyz(:,1), a.xyz(:,2))), P))/r2;
        if km < 0.5 || km > 2, add('s', 'length unit', false, sprintf('largest radius %.4f mm', 1e3*km*r2), sprintf('%.4f mm', 1e3*r2), 'length unit or scale is wrong'); return; end
        a0 = median(cl);  M = P(max(1, round(n/2))).xyz;       % then: both flanks equally far from the camber, middle profile, secant steps
        for it = 1:4, e0 = offCentre(turn(M, a0), gx);  e1 = offCentre(turn(M, a0 + 1e-5), gx);  a0 = a0 - 1e-5*e0/(e1 - e0); end
        if abs(a0) < 1e-4*deg, a0 = 0; end
        add('s', 'clocking of the profiles', true, sprintf('%.5f deg removed', a0/deg), '', '');
        for k = 1:n
            X = turn(P(k).xyz, a0);  q = projectOnBlade(X, gx);  f0(k) = median(q.f);
            in = q.zeta > 0.05 & q.zeta < 0.95;  fl = max(fl, max(abs(abs(q.n(in)) - q.t(in)/2)));  z1 = max(z1, min(q.zeta));
            for s = 1:2
                i = find((3 - 2*s)*q.n > 0.25*q.t);  if numel(i) < 4, error('checkBladeGenReturn: profile %d has no two flanks around the analysed blade.', k); end
                [zz, j] = unique(q.zeta(i));  i = i(j);  r = hypot(X(i,1), X(i,2));  rE(s,k) = max(r);
                if zz(1) > 0, zz(1) = min(zz(1), 0); end
                F(:,:,k,s) = interp1(zz, X(i,:), min(max(zG, zz(1)), zz(end)), 'linear');
            end
        end
        add('s', 'hub and shroud profiles', max(abs(f0([1 end]) - [0 1])) < 2e-3, sprintf('span %.5f to %.5f', f0(1), f0(end)), '0 to 1', '');
        add('s', 'flanks', fl < o.TolDist, sprintf('%.6f mm from half the thickness, 5 to 95 %% of the length', 1e3*fl), sprintf('%.4f mm', 1e3*o.TolDist), '');
        if strcmp(o.Edge, 'constantRadius'), rI = [r2; r2]*ones(1, n);  note = 'both flanks must end at r2';
        else, u = bladeTrailingEdge(geo, 'Nlayers', max(n, 2));  rI = interp1(u.f.', u.rCorner.', min(max(f0, 0), 1).').';  note = 'uncut edge, normal to the camber'; end
        e = max(max(abs(rE - rI)));  add('s', 'trailing edge radius', e < o.TolDist, sprintf('pres %.4f to %.4f, suct %.4f to %.4f mm', 1e3*min(rE(1,:)), 1e3*max(rE(1,:)), 1e3*min(rE(2,:)), 1e3*max(rE(2,:))), sprintf('within %.4f mm', 1e3*o.TolDist), note);
        sf = bladeSurface(geo, 'Nlayers', max(n, 2));  X1 = zeros(N, 3, n);  X2 = X1;
        for k = 1:n, [~, i] = min(abs(sf.f - f0(k)));  X1(:,:,k) = sf.pres_xyz(:,:,i);  X2(:,:,k) = sf.suct_xyz(:,:,i); end
        if n > 1
            a = throatGeometry(F(:,:,:,1), F(:,:,:,2), ZI, 'Zeta', zG);  b = throatGeometry(X1, X2, ZI, 'Zeta', zG);
            add('s', 'throat area', abs(a.A/b.A - 1) < o.TolArea, sprintf('%.3f mm2, %+.4f %%; smallest gap differs by up to %.5f mm', 1e6*a.A, 100*(a.A/b.A - 1), 1e3*max(abs(a.width - b.width))), sprintf('%.3f mm2, %g %%', 1e6*b.A, 100*o.TolArea), sprintf('both on the %d spans of the file', n));
            C.P = struct('A', a.A, 'Aref', b.A, 'width', a.width, 'widthRef', b.width, 'zeta', a.zetaP);
        end
        C.P.rEnd = rE;  C.P.flank = fl;  C.P.clocking = a0;  C.P.f = f0;
        add('s', 'leading edge shape', NaN, sprintf('foremost point at %.2f %% of the length', 100*z1), '', 'compare by eye: the solver uses a blunt edge');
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

function X = turn(X, a), X = [X(:,1)*cos(a) + X(:,2)*sin(a), -X(:,1)*sin(a) + X(:,2)*cos(a), X(:,3)]; end

function e = offCentre(X, g)
q = projectOnBlade(X, g);  i = q.zeta > 0.1 & q.zeta < 0.9;  e = mean(q.n(i & q.n > 0)) + mean(q.n(i & q.n < 0));
end

function s = unit(u)
switch lower(u), case 'm', s = 1; case 'mm', s = 1e-3; otherwise, error('checkBladeGenReturn: unit must be m or mm.'); end
end
