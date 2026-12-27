function RRC = riskContributions(W, Sigma)
%RISKCONTRIBUTIONS Relative (Euler) risk contributions of one or more portfolios.
%
%   RRC = riskContributions(W, Sigma)
%
%       RRC_i = w_i (Sigma w)_i / (w' Sigma w),     sum_i RRC_i = 1
%
%   The contributions add up to one because the portfolio variance is
%   homogeneous of degree two in the weights (Euler's theorem).
%
%   Inputs : W [N x P] weights (one portfolio per column); Sigma [N x N]
%   Output : RRC [N x P]

    contrib = W .* (Sigma * W);
    RRC = contrib ./ sum(contrib, 1);
end
