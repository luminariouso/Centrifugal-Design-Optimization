function [ok, msg, S] = baselineCheck(folder)
% BASELINECHECK  Are the stored baselines all there, unchanged, and no more?
%
%   baselineCheck()                       print, for the package folder
%   [ok, msg, S] = baselineCheck(folder)
%
% WHY. Comparing the files that happen to be there before and after a run
% misses a file that was missing from the start, and one that was replaced
% before the run. Here the expected names and contents are written down.
%   MISSING  an expected file is not there
%   ADDED    a file testReference* that is not expected
%   CHANGED  the content differs from the recorded SHA-256 (exact bytes)
% Call it before and after a run. Reads only. A new baseline gets a new name
% and a new line here, on purpose and in the same commit; a line that is
% here is never edited to make a check pass.
% OUTPUT  ok; msg cell array of findings; S struct array name, sha256.
if nargin < 1 || isempty(folder), folder = fileparts(fileparts(mfilename('fullpath'))); end
E = {'testReference.mat',             '3c9ca77026be5909506c2312ae553153b581bafe8d0a956f361dcc793a0540b5'
     'testReference_2026-11-24.mat',  '218fb2fac8ce9ddcaea610bd6f27accd2187cde293ce5bfbb94712de060ae4c3'
     'testReference_2026-12-05.mat',  '651abdcfab8e40694ed7b2fdad803bd70a7c7b0c27eb883c49062fd660eaeaa0'
     'testReference_legacy.mat',      '7c0955f2ffee83c9ddad6fd07eb26f1b30cdda6d2e6891ee83f332a5db899733'
     'testReference_sourceForms.mat', '283b34e43b7e1706a3c41f2d65772f5d7c0109b705da87c9c0b3fccfe47cd19f'
     'testReference_thesis.mat',      '8176bd38694558a7db0e2fc38e41633d223bcc93211d24edef5468e433bbb02c'
     'testReference_mode3.mat',       'e70b8bf60ecd8dc4a188ed7dec7926ad5ef6c564a1a2dba8589a88e6cccf0418'};
d = dir(fullfile(folder, 'testReference*'));  have = {d(~[d.isdir]).name};
S = struct('name', {}, 'sha256', {});  msg = {};
for k = 1:numel(have), S(k) = struct('name', have{k}, 'sha256', sha256File(fullfile(folder, have{k}))); end
for k = 1:size(E, 1)
    i = find(strcmp(have, E{k,1}));
    if isempty(i), msg{end+1} = ['MISSING ' E{k,1}]; %#ok<AGROW>
    elseif ~strcmp(S(i).sha256, E{k,2}), msg{end+1} = ['CHANGED ' E{k,1}]; end %#ok<AGROW>
end
x = setdiff(have, E(:,1).');
for k = 1:numel(x), msg{end+1} = ['ADDED ' x{k}]; end %#ok<AGROW>
ok = isempty(msg);
if nargout == 0
    if ok, fprintf('%d baseline files present and unchanged, no other\n', size(E, 1)); else, fprintf('%s\n', msg{:}); end
    clear ok
end
end
