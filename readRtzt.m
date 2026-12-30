function R = readRtzt(fileName)
% READRTZT  Read an Ansys BladeGen meanline file (.rtzt).
%
%   R = readRtzt('CAD_export/impeller.rtzt')
%
% PURPOSE  The other half of exportBladeGen.m: what was written, or what
%   BladeGen itself exports, can be compared with the generated blade
%   (testBladeGenExport.m, verification/rtztAgainstSurface.m).
%
% FORMAT  Ansys TurboSystem User's Guide 2025 R1, sec 9.6.2.1: ASCII,
%   values separated by spaces,
%     number of blades
%     number of splitters (0 = main blade only)
%     for the main blade, then for each splitter:
%       pitch fraction (ignored for the main blade)
%       number of layers, optional flag N or T (normal, tangential thickness)
%       for each layer: span fraction, number of points, optional a|t|b
%                       points: r theta z thickness, theta in radians
%   The format does not state a length unit. Values are returned as they
%   stand in the file.
%
% OUTPUT  struct R
%   nBlades, nSplitters
%   blade(k)  pitch, flag ('N', 'T' or '' if the file has none),
%             span (1 x layers), use {layers} ('b' if the file has none),
%             r, theta, z, t: cells {layers} of column vectors
% FAILURE  An incomplete file, a count that does not fit, text after the last
%   point or a value that is not a number stops with an error.
txt = regexp(fileread(fileName), '\S+', 'match');  k = 0;
R.nBlades = count('number of blades');  R.nSplitters = count('number of splitters');
for b = 1:R.nSplitters + 1
    B = struct('pitch', num('pitch fraction'), 'flag', '', 'span', [], 'use', {{}}, 'r', {{}}, 'theta', {{}}, 'z', {{}}, 't', {{}});
    nL = count('number of layers');  B.flag = flag('NT', '');
    for q = 1:nL
        B.span(q) = num('span fraction');  nP = count('number of points');  B.use{q} = lower(flag('ATB', 'b'));
        if k + 4*nP > numel(txt), error('readRtzt: %s ends inside layer %d of blade %d.', fileName, q, b); end
        V = reshape(str2double(txt(k+1:k+4*nP)), 4, nP).';  k = k + 4*nP;
        if any(~isfinite(V(:))), error('readRtzt: %s, layer %d of blade %d holds a value that is not a number.', fileName, q, b); end
        B.r{q} = V(:,1);  B.theta{q} = V(:,2);  B.z{q} = V(:,3);  B.t{q} = V(:,4);
    end
    R.blade(b) = B;
end
if k ~= numel(txt), error('readRtzt: %s has %d values more than its counts say.', fileName, numel(txt) - k); end

    function v = num(what)
        k = k + 1;
        if k > numel(txt), error('readRtzt: %s ends before the %s.', fileName, what); end
        v = str2double(txt{k});
        if ~isfinite(v), error('readRtzt: %s, %s is not a number: %s', fileName, what, txt{k}); end
    end
    function v = count(what)
        v = num(what);
        if v < 0 || v ~= round(v), error('readRtzt: %s, %s is not a whole number: %g', fileName, what, v); end
    end
    function c = flag(set, c)
        if k < numel(txt) && numel(txt{k+1}) == 1 && any(upper(txt{k+1}) == set), k = k + 1;  c = upper(txt{k}); end
    end
end
