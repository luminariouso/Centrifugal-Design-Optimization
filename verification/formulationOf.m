function name = formulationOf(cfg)
% FORMULATIONOF  The formulation a finished configuration really uses.
%
%   name = formulationOf(cfg)       cfg from meanlineConfig, or design.cfg
%
% Reads the five effective fields of cfg.opts.source, not what a caller
% asked for. Returns 'legacy' (all five old forms), 'thesis' (D1 to D4, all
% five), or the items that are on, for example 'D1' or 'F1+D3'.
% The values come from sourceOptions.m. Any other value is an error.
L = sourceOptions('legacy');  T = sourceOptions('thesis');  on = false(1, 5);
for k = 1:5
    p = strsplit(L{2*k-1}, '.');  v = cfg.opts.(p{2}).(p{3});
    on(k) = strcmpi(v, T{2*k});
    if ~on(k) && ~strcmpi(v, L{2*k}), error('formulationOf: opts.%s.%s has the unknown value %s', p{2}, p{3}, v); end
end
if ~any(on), name = 'legacy';  return; end
if all(on),  name = 'thesis';  return; end
n = {'F1', 'F6', 'D2', 'D3', 'D4'};
if on(1) && on(2), n{1} = 'D1';  on(2) = false; end
name = strjoin(n(on), '+');
end
