function pass = testRuledSurfaces()
% TESTRULEDSURFACES  opts.geom.flanks = 'ruled' against 'normal'.
%
%   pass = testRuledSurfaces()          % about 1 minute in Octave
%
% PUBLISHED  Aungier (2000), sec 7.5, p. 146 and Schiff (2013), p. 46: the
%   blade surfaces are found at hub and shroud, corresponding points are
%   joined by straight lines. The tests check that this is what is built, that
%   throat, inlet check and surface table use the same blade, and that the
%   default is untouched. Numerical verification only.
here = fileparts(mfilename('fullpath'));  addpath(here);  ws = warning('off', 'all');  pass = true;
q = {'model', 'jetcat', 'opts.export.writeCSV', false, 'opts.export.writeBladeGen', false, 'opts.export.writeSurfaces', false};
fprintf('\n=== RULED BLADE SURFACE TESTS ===\n');
a = run_(q);  b = run_([q, {'opts.geom.flanks', 'ruled'}]);  g = b.geom;  n = numel(g.zeta);
pass = check(pass, 'default is normal and leaves no field in the geometry', strcmp(a.cfg.opts.geom.flanks, 'normal') && ~isfield(a.geom, 'flanks') && strcmp(g.flanks, 'ruled'));
pass = check(pass, 'the switch changes neither contours, camber, thickness at the walls, stage nor losses', isequaln(rmfield(g, 'flanks'), a.geom) && isequaln(a.stage, b.stage) && isequaln(a.outer, b.outer) && isequaln(a.inlet, b.inlet));
A = bladeSurface(a.geom, 'Nlayers', 21);  B = bladeSurface(g, 'Nlayers', 21);  k = [1 21];
pass = check(pass, 'hub and shroud flanks are identical in both forms', isequal(A.pres_xyz(:,:,k), B.pres_xyz(:,:,k)) && isequal(A.suct_xyz(:,:,k), B.suct_xyz(:,:,k)));
e = 0;
for s = {'pres_xyz', 'suct_xyz'}, X = B.(s{1});  for j = 2:20, f = (j-1)/20;  e = max(e, max(max(abs(X(:,:,j) - (1-f)*X(:,:,1) - f*X(:,:,21))))); end, end
pass = check(pass, sprintf('pressure and suction points lie on straight lines from hub to shroud (%.1e m)', e), e < 1e-15);
X = A.pres_xyz;  d = max(max(sqrt(sum((X(:,:,11) - (X(:,:,1) + X(:,:,21))/2).^2, 2))));
pass = check(pass, sprintf('negative control: the default flanks do not (%.4f mm at mid span)', 1e3*d), d > 5e-5);
pass = check(pass, 'the mid point of the ruled flanks is the camber surface', max(abs(reshape((B.pres_xyz + B.suct_xyz)/2 - A.mean_xyz, [], 1))) < 1e-15);
r = B.t_layer./A.t_layer;
pass = check(pass, sprintf('the ruled blade is never thicker; least %.4f of nominal', min(r(:))), all(r(:) <= 1 + 1e-12) && min(r(:)) > 0.9);
pass = check(pass, sprintf('no change at the trailing edge, where the normals are parallel (%.1e)', max(abs(r(n,:) - 1))), max(abs(r(n,:) - 1)) < 1e-4);
bh = a.geom.beta_h(1);  bs = a.geom.beta_s(1);  sp = a.checks.leadingEdge.sPrime;  f = B.f;  be = atan(((1-f)*sp(1)*tan(bh) + f*sp(2)*tan(bs))./((1-f)*sp(1) + f*sp(2)));
t = ruledThickness(f, g.thick_hub(1), g.thick_shr(1), bh, be, bs);
pass = check(pass, sprintf('closed form of the leading-edge thickness agrees with the surfaces (%.4f of t)', max(abs(t - B.t_layer(1,:)))/g.thick(1)), max(abs(t - B.t_layer(1,:))) < 0.004*g.thick(1));
pass = check(pass, 'closed form: end values and equal angles give the linear blend', ruledThickness(0,2,3,-.7,-.7,-1.2) == 2 && abs(ruledThickness(1,2,3,-.7,-1.2,-1.2) - 3) < 1e-12 && abs(ruledThickness(.5,2,3,-1,-1,-1) - 2.5) < 1e-12);
tg = throatGeometry(B.pres_xyz, B.suct_xyz, b.outer.ZI_round, 'Zeta', g.zeta);
pass = check(pass, sprintf('the throat uses the ruled flanks: %.2f against %.2f mm2 (%+.3f %%)', 1e6*b.throat.A_th, 1e6*a.throat.A_th, 100*(b.throat.A_th/a.throat.A_th - 1)), abs(tg.A/b.throat.A_th - 1) < 1e-12 && b.throat.A_th > a.throat.A_th);
ma = a.checks.leadingEdge.metal;  mb = b.checks.leadingEdge.metal;
pass = check(pass, 'the inlet check uses the thinner metal, the sizing area stays', mb.A_real > ma.A_real && mb.ALE_real > ma.ALE_real && mb.A_need == ma.A_need && b.throat.A_LE > a.throat.A_LE);
tmp = tempname;  c = run_([q(1:2), {'opts.geom.flanks', 'ruled', 'opts.export.dir', tmp, 'opts.export.writeBladeGen', false, 'opts.export.writeCSV', true, 'opts.export.writeSurfaces', true}]);
w = c.files{~cellfun(@isempty, regexp(c.files, 'surfaces\.csv$'))};  L = regexp(fileread(w), '\r?\n', 'split');  m = 0;  S = bladeSurface(g, 'Nlayers', 5);
for j = 2:numel(L), v = strsplit(L{j}, ',');  if numel(v) < 7, continue; end
    k = round(4*str2double(v{1})) + 1;  i = round((n-1)*str2double(v{2})) + 1;  X = S.pres_xyz(i,:,k);  if v{3} == 'S', X = S.suct_xyz(i,:,k); end
    m = max(m, norm(1e-3*[str2double(v{4}) str2double(v{5}) str2double(v{6})] - X)); end
if exist('OCTAVE_VERSION', 'builtin'), confirm_recursive_rmdir(false, 'local'); end
rmdir(tmp, 's');  pass = check(pass, sprintf('the surface table holds the same ruled flanks (%.1e m)', m), m < 1e-10);
bad = false;  try, meanlineConfig(1, 'opts.geom.flanks', 'x'); catch, bad = true; end
pass = check(pass, 'any other word is refused', bad);  warning(ws);
if pass, s = 'ALL RULED SURFACE TESTS PASS'; else, s = 'FAILURES ABOVE'; end
fprintf('\n=== %s ===\n\nCOMPLETED testRuledSurfaces\n', s);
end

function d = run_(c)                                                    %#ok<INUSD>
evalc('d = meanlineSolve(meanlineConfig(1, c{:}));');
end

function pass = check(pass, nm, ok)
if ok, fprintf('  pass  %s\n', nm); else, fprintf('  FAIL  %s\n', nm);  pass = false; end
end
