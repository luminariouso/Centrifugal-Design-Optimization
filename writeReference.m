function writeReference(file, reference) %#ok<INUSD>
% WRITEREFERENCE  Store a new baseline. Never replaces one.
%
%   writeReference(file, reference)
%
% Counterpart of loadReference.m. The struct is stored under the name
% 'reference' in a binary format that MATLAB and Octave read (ER-12).
% An existing file is an error: an old baseline is evidence, also when the
% new numbers are right. Give the new one its own name, and add it to
% verification/baselineCheck.m. The callers write only on 'Update', true.
if exist(file, 'file') == 2
    error('writeReference:exists', 'writeReference: %s exists. A stored baseline is never replaced; use a new name.', file);
end
if exist('OCTAVE_VERSION', 'builtin') ~= 0, save('-mat7-binary', file, 'reference'); else, save(file, 'reference', '-v7'); end
end
