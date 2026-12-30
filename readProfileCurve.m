function P = readProfileCurve(fileName)
% READPROFILECURVE  Read blade profiles in TurboGrid's curve format.
%
%   P = readProfileCurve('profile.curve')
%
% PURPOSE  The pressure and suction surfaces that BladeGen or a CAD program
%   hands to TurboGrid, for the comparison in verification/checkBladeGenReturn.m.
% FORMAT  TurboGrid User's Guide 2024 R2, sec 10.3.6.3.1.2.1 and 10.3.6.3.1.4:
%   ASCII; a line that starts with # opens a profile and names it; one point
%   x y z per line, a closed loop around the blade, hub to shroud; optional
%   fourth field le, le1, le2, te, te1, te2. The file does not state a unit.
% OUTPUT  struct array P: name, xyz (n x 3, without the repeated last point),
%   mark (n x 1 cell, '' where there is none)
% FAILURE  a line that is not a point, or a profile with fewer than 6 points
L = regexp(fileread(fileName), '\r?\n', 'split');  P = struct('name', {}, 'xyz', {}, 'mark', {});
for k = 1:numel(L)
    s = strtrim(L{k});
    if isempty(s), continue; end
    if s(1) == '#', P(end+1) = struct('name', strtrim(s(2:end)), 'xyz', zeros(0,3), 'mark', {{}}); continue; end %#ok<AGROW>
    w = regexp(s, '[^\s,]+', 'match');  v = str2double(w(1:min(3, end)));
    if numel(v) < 3 || any(~isfinite(v)) || numel(w) > 4, error('readProfileCurve: %s, line %d is not a point: %s', fileName, k, s); end
    if isempty(P), P(1) = struct('name', '', 'xyz', zeros(0,3), 'mark', {{}}); end
    P(end).xyz(end+1,:) = v;  m = '';  if numel(w) == 4, m = lower(w{4}); end,  P(end).mark{end+1,1} = m;
end
for k = 1:numel(P)
    X = P(k).xyz;
    if size(X, 1) > 1 && norm(X(1,:) - X(end,:)) <= 1e-9*max(1, max(abs(X(:)))), P(k).xyz(end,:) = [];  P(k).mark(end) = []; end
    if size(P(k).xyz, 1) < 6, error('readProfileCurve: %s, profile %d has fewer than 6 points.', fileName, k); end
end
if isempty(P), error('readProfileCurve: %s holds no profile.', fileName); end
end
