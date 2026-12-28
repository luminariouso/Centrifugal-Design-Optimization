function [ok, msg] = packageManifest(task, file, root)
% PACKAGEMANIFEST  SHA-256 of every package file, to write or to check.
%
%   packageManifest('write', file)              list the files of this package
%   [ok, msg] = packageManifest('check', file)  compare this package with a list
%   ...('...', file, root)                      another folder
%
% PURPOSE  Says file by file whether a folder holds a recorded revision,
%   without Git. It says nothing about how the folder came to be, and no
%   test count can replace it. verification/candidate_manifest.txt is the list of
%   the revision under review. packageFingerprint.m stays as it is, for
%   comparison with the numbers recorded earlier.
% FILES  *.m and *.py in root and in root/verification, testReference*.mat.
% RULE   text  (.m, .py): CR LF counts as LF (a Windows checkout may differ there)
%        exact (.mat): every byte as stored
if nargin < 3, root = fileparts(fileparts(mfilename('fullpath'))); end
L = {'', '*.m', 'text'; '', '*.py', 'text'; 'verification/', '*.m', 'text'; 'verification/', '*.py', 'text'; '', 'testReference*.mat', 'exact'};
N = {};  T = {};  H = {};  ok = true;  msg = {};
for q = 1:size(L, 1)
    d = dir(fullfile(root, strrep(L{q,1}, '/', filesep), L{q,2}));
    for k = 1:numel(d)
        N{end+1} = [L{q,1} d(k).name];  T{end+1} = L{q,3}; %#ok<AGROW>
        H{end+1} = sha256File(fullfile(root, strrep(L{q,1}, '/', filesep), d(k).name), strcmp(L{q,3}, 'text')); %#ok<AGROW>
    end
end
[N, i] = sort(N);  T = T(i);  H = H(i);
switch task
    case 'write'
        fid = fopen(file, 'w');  if fid < 0, error('packageManifest: cannot write %s', file); end
        fprintf(fid, '# SHA-256 of the package files, made by verification/packageManifest.m\n# text: CR LF counted as LF; exact: every byte as stored\n');
        for k = 1:numel(N), fprintf(fid, '%s  %-5s  %s\n', H{k}, T{k}, N{k}); end
        fclose(fid);
    case 'check'
        t = regexp(fileread(file), '^([0-9a-f]{64})  (\w+) *  (\S+)', 'tokens', 'lineanchors');  t = vertcat(t{:});
        if isempty(t), error('packageManifest: %s holds no list', file); end
        for k = 1:size(t, 1)
            i = find(strcmp(N, t{k,3}));
            if isempty(i), msg{end+1} = ['MISSING ' t{k,3}]; elseif ~strcmp(H{i}, t{k,1}), msg{end+1} = ['CHANGED ' t{k,3}]; end %#ok<AGROW>
        end
        x = setdiff(N, t(:,3).');  for k = 1:numel(x), msg{end+1} = ['ADDED ' x{k}]; end %#ok<AGROW>
        ok = isempty(msg);
        if nargout == 0
            fprintf('%d files in the list, %d in the folder, %d differ\n', size(t, 1), numel(N), numel(msg));  if ~ok, fprintf('  %s\n', msg{:}); end
            clear ok
        end
    otherwise, error('packageManifest: unknown task %s', task);
end
if strcmp(task, 'write') && nargout == 0, clear ok; end
end
