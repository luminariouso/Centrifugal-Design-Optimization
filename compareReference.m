function [ok, msg] = compareReference(got, want, required, tol, exceptions)
% COMPAREREFERENCE  Compare results with a stored baseline, checking first
% that both are complete and finite.
%
%   [ok, msg] = compareReference(got, want, required, tol, exceptions)
%
% WHY. abs(NaN - b) > tol is false, so a plain tolerance test passes a NaN.
% A field or case missing on either side was skipped the same way. Here
% nothing is compared until every required value is present, numeric, real,
% scalar and finite, on both sides.
%
% INPUT
%   got, want    struct: one field per case, each a struct of scalars
%   required     struct: one field per case, each a cell array with the names
%                of the values that must be compared
%   tol          relative tolerance, |got - want| <= tol max(|want|, eps)
%   exceptions   cell array (often {}) of field names that may exist in the baseline
%                without being compared. For the frozen legacy files, where
%                each exception is documented by the caller. Any other extra
%                field in the baseline is an error, so that a value cannot
%                drop out of the comparison unnoticed.
% OUTPUT
%   ok           true only if everything required was compared and agrees
%   msg          cell array of messages, one for each problem
%
% Pure function: reads no file and writes none. See loadReference.m.
msg = {};
if ~isstruct(got) || ~isstruct(want)
    ok = false;  msg = {'results or baseline is not a struct'};  return
end
cases = fieldnames(required);
if isempty(cases) || ~(isscalar(tol) && isfinite(tol) && tol >= 0)
    ok = false;  msg = {'no required case, or the tolerance is not a finite number'};  return
end
extra = setdiff(fieldnames(want), cases);
for q = 1:numel(extra), msg{end+1} = sprintf('[%s] case in the baseline is not compared', extra{q}); end          %#ok<AGROW>
for ci = 1:numel(cases)
    c = cases{ci};  f = required.(c);
    if ~isfield(want, c), msg{end+1} = sprintf('[%s] case MISSING in the baseline', c);  continue; end           %#ok<AGROW>
    if ~isfield(got, c),  msg{end+1} = sprintf('[%s] case MISSING in the results', c);   continue; end           %#ok<AGROW>
    w = want.(c);  g = got.(c);
    if ~isstruct(w) || ~isstruct(g) || isempty(f)
        msg{end+1} = sprintf('[%s] case is not a struct, or no field is required', c);  continue                  %#ok<AGROW>
    end
    left = setdiff(setdiff(fieldnames(w), f), exceptions);
    for q = 1:numel(left)
        msg{end+1} = sprintf('[%s] %s in the baseline is neither compared nor a documented exception', c, left{q}); %#ok<AGROW>
    end
    for q = 1:numel(f)
        n = f{q};  t = {};
        if ~isfield(w, n), t{end+1} = 'MISSING in the baseline';
        elseif ~usable(w.(n)), t{end+1} = 'in the baseline is not a finite real number'; end                      %#ok<AGROW>
        if ~isfield(g, n), t{end+1} = 'MISSING in the results';                                                   %#ok<AGROW>
        elseif ~usable(g.(n)), t{end+1} = 'in the results is not a finite real number'; end                       %#ok<AGROW>
        if isempty(t)
            a = double(g.(n));  b = double(w.(n));  den = max(abs(b), eps);
            if ~(abs(a - b) <= tol*den)
                t = {sprintf('CHANGED  %.10g -> %.10g  (%+.3g%%)', b, a, 100*(a - b)/den)};
            end
        end
        for k = 1:numel(t), msg{end+1} = sprintf('[%s] %s %s', c, n, t{k}); end                                  %#ok<AGROW>
    end
end
ok = isempty(msg);
end

function t = usable(x)
t = (isnumeric(x) || islogical(x)) && isreal(x) && isscalar(x) && isfinite(x);
end
