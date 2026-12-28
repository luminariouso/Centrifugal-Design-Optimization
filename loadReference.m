function [ref, msg] = loadReference(file)
% LOADREFERENCE  Read a stored baseline. Never creates one.
%
%   [ref, msg] = loadReference(file)
%
%   ref   the struct stored as 'reference', or [] if that is not possible
%   msg   '' on success, otherwise the reason. The caller must report a
%         missing or unreadable baseline as a FAILURE: a comparison that did
%         not happen is not a pass, and a baseline written silently during a
%         comparison run would approve whatever the code gives that day.
%         Baselines are written only on an explicit 'Update', true.
ref = [];  msg = '';
if exist(file, 'file') ~= 2
    msg = sprintf('baseline file MISSING: %s', file);  return
end
try
    S = load(file);
catch err
    msg = sprintf('baseline file cannot be read: %s (%s)', file, err.message);  return
end
if ~isfield(S, 'reference') || ~isstruct(S.reference) || isempty(fieldnames(S.reference))
    msg = sprintf('baseline file holds no ''reference'' struct: %s', file);  return
end
ref = S.reference;
end
