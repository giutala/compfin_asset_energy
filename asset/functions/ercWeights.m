function [w, bestValue, values, flags] = ercWeights(Sigma, starts, A, b, lb, ub, options)
%ERCWEIGHTS Constrained Equal Risk Contribution portfolio by multi-start fmincon.
%
%   [w, bestValue, values, flags] = ercWeights(Sigma, starts, A, b, lb, ub, options)
%
%       min_w  sum_i ( RRC_i(w) - 1/N )^2
%       s.t.   1'w = 1,  A w <= b,  lb <= w <= ub
%
%   With linear constraints the problem is not convex (exact parity may be
%   infeasible and different starts reach different local minima), so it is
%   solved from every column of starts and the converged solution with the
%   smallest objective is kept.
%
%   Inputs : Sigma [N x N]; starts [N x nStart]; A, b linear inequalities;
%            lb, ub bounds; options optimoptions for fmincon
%   Outputs: w [N x 1] best solution ([] if no start converged);
%            bestValue its objective (Inf if none converged);
%            values, flags [nStart x 1] objective and exit flag of each start

    N = size(Sigma, 1);
    rrcFunction  = @(x) (x .* (Sigma*x)) / (x' * Sigma * x);
    ercObjective = @(x) sum((rrcFunction(x) - ones(N,1)/N).^2);
    nStart = size(starts, 2);
    values = nan(nStart, 1);
    flags  = nan(nStart, 1);
    bestValue = Inf;
    w = [];
    for j = 1:nStart
        [wTry, values(j), flags(j)] = fmincon(ercObjective, starts(:, j), A, b, ...
            ones(1, N), 1, lb, ub, [], options);
        if flags(j) > 0 && values(j) < bestValue
            bestValue = values(j);
            w = wTry;
        end
    end
end
