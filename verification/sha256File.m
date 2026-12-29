function h = sha256File(file, asText, own)
% SHA256FILE  SHA-256 of a file, as 64 lower-case hex digits (FIPS 180-4).
%
%   h = sha256File(file)            every byte exactly as stored
%   h = sha256File(file, true)      text: CR LF counts as LF, so a Windows
%                                   checkout gives the same value
%   h = sha256File(file, tf, true)  use the code below even in Octave
%
% Never use the text form for a .mat file: 13 10 may be data there.
% Octave has a built-in hash(). MATLAB has none without Java or .NET, so the
% algorithm is written out. testInletChecks compares it with the published
% test values and with Octave's.
if nargin < 2, asText = false; end
if nargin < 3, own = false; end
fid = fopen(file, 'r');  if fid < 0, error('sha256File: cannot read %s', file); end
b = fread(fid, Inf, 'uint8=>uint8');  fclose(fid);  b = b(:);
if asText && ~isempty(b), b(b == 13 & [b(2:end); 0] == 10) = []; end
if ~own && exist('OCTAVE_VERSION', 'builtin') ~= 0, h = hash('sha256', char(b.'));  return; end

M = 2^32;  pr = primes(311);                              % the first 64 primes
fr = @(x) floor((x - floor(x))*M);
H = fr(sqrt(pr(1:8)));  K = fr(nthroot(pr, 3));           % the constants of the standard
n = numel(b);  z = mod(55 - n, 64);
len = mod(floor(8*n./2.^(56:-8:0)), 256).';               % length in bits, 8 bytes, high byte first
w = reshape([double(b); 128; zeros(z, 1); len], 4, 16, []);
W = zeros(64, size(w, 3));  W(1:16,:) = reshape(sum(bsxfun(@times, w, [2^24; 2^16; 2^8; 1]), 1), 16, []);
r = @(x, k) mod(x, 2^k)*2^(32 - k) + floor(x/2^k);        % rotate right
for t = 17:64
    a = W(t-15,:);  e = W(t-2,:);
    W(t,:) = mod(W(t-16,:) + W(t-7,:) + bitxor(bitxor(r(a, 7), r(a, 18)), floor(a/8)) ...
                 + bitxor(bitxor(r(e, 17), r(e, 19)), floor(e/1024)), M);
end
for k = 1:size(W, 2)
    v = H;
    for t = 1:64
        a = v(1);  e = v(5);
        s1 = bitxor(bitxor(mod(e,64)*67108864 + floor(e/64), mod(e,2048)*2097152 + floor(e/2048)), mod(e,33554432)*128 + floor(e/33554432));
        s0 = bitxor(bitxor(mod(a,4)*1073741824 + floor(a/4), mod(a,8192)*524288 + floor(a/8192)), mod(a,4194304)*1024 + floor(a/4194304));
        T = v(8) + s1 + bitxor(bitand(e, v(6)), bitand(M - 1 - e, v(7))) + K(t) + W(t,k);
        v = [mod(T + s0 + bitxor(bitxor(bitand(a, v(2)), bitand(a, v(3))), bitand(v(2), v(3))), M), v(1:3), mod(v(4) + T, M), v(5:7)];
    end
    H = mod(H + v, M);
end
h = lower(sprintf('%08X', H));
end
