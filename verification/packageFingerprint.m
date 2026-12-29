function [t, n, F] = packageFingerprint(root)
% PACKAGEFINGERPRINT  One number for the content of the package files.
%
%   packageFingerprint()              print it, for the folder above this one
%   [t, n, F] = packageFingerprint(root)
%
% PURPOSE  Says which code was run where Git cannot be asked (a ZIP download,
%   or MATLAB without Git on its path). Compare it with the number of a known
%   commit. It is a checksum against mix-ups, not a cryptographic signature.
%
% RULE  Files: *.m in root and in root/verification, and testReference*.mat.
%   Carriage returns (13) are dropped, so Windows line endings do not matter.
%   With the remaining bytes b(1..m) and p = 2^31 - 1, a file has
%       c = mod(sum(b(i) (mod(i, 65521) + 1)), p),
%   and t = mod(sum of all c, p). The order of the files does not matter.
%   All sums stay below 2^53, so the result is exact in double precision.
% OUTPUT  t the number, n the file count, F struct array name, c per file.
if nargin < 1, root = fileparts(fileparts(mfilename('fullpath'))); end
v = fullfile(root, 'verification');  p = 2^31 - 1;
L = {root, '*.m'; v, '*.m'; root, 'testReference*.mat'};  F = struct('name', {}, 'c', {});
for q = 1:size(L, 1)
    f = dir(fullfile(L{q,1}, L{q,2}));
    for k = 1:numel(f)
        h = fopen(fullfile(L{q,1}, f(k).name), 'r');  b = fread(h, Inf, 'uint8');  fclose(h);  b(b == 13) = [];
        F(end+1) = struct('name', f(k).name, 'c', mod(sum(b.*(mod((1:numel(b))', 65521) + 1)), p)); %#ok<AGROW>
    end
end
n = numel(F);  t = mod(sum([F.c]), p);
if nargout == 0, fprintf('%d files, fingerprint %d\n', n, t);  clear t; end
end
