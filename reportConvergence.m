function reportConvergence(name, converged, iters, residual, tol, diagnosis)
% REPORTCONVERGENCE  Uniform convergence reporting for the design loops.
%
% The package currently has four hand-rolled iteration loops, each with its
% own counter, tolerance handling and bespoke warning text. This gives them
% one voice, so a reader of the console output can tell at a glance which
% loop failed and why.
%
% Inputs
%   name       loop identifier, e.g. 'inlet sizing' or 'outer loop'
%   converged  logical
%   iters      iterations used
%   residual   final residual (same units as tol)
%   tol        convergence tolerance
%   diagnosis  optional one-line reason when not converged, e.g.
%              'tB1 pinned at lower clamp' or 'MaxIter reached'
%
% Intended call sites (after restructuring):
%   iterateInletSizing : residual = mdot_calc - m_dot    [kg/s]
%   impellerOuterLoop  : residual = max(dZ, dbeta2, dlambda)
%   impellerGeometry   : residual = area match / rake balance

if nargin < 6, diagnosis = ''; end

if converged
    fprintf('  [converged] %-18s %3d iter, residual %.3e (tol %.1e)\n', ...
            name, iters, residual, tol);
else
    fprintf('  [NOT CONV.] %-18s %3d iter, residual %.3e (tol %.1e)\n', ...
            name, iters, residual, tol);
    if ~isempty(diagnosis)
        fprintf('              reason: %s\n', diagnosis);
    end
end
end
