function [muBL, SigmaBL, M] = blPosterior(piEq, Sigma, P, Q, Omega, tau)
%BLPOSTERIOR Black-Litterman posterior mean and posterior predictive covariance.
%
%   [muBL, SigmaBL, M] = blPosterior(piEq, Sigma, P, Q, Omega, tau)
%
%       muBL    = pi + tau Sigma P' (tau P Sigma P' + Omega)^{-1} (Q - P pi)
%       M       = tau Sigma - tau Sigma P' (tau P Sigma P' + Omega)^{-1} P tau Sigma
%       SigmaBL = Sigma + M
%
%   M is the posterior uncertainty of the mean; SigmaBL is the covariance
%   of returns under the posterior predictive distribution, the one the
%   exam asks to use in the Maximum Sharpe problem. M is symmetrised to
%   remove the rounding of the matrix products.
%
%   Inputs : piEq [N x 1] prior mean; Sigma [N x N]; P [K x N] pick matrix;
%            Q [K x 1] views; Omega [K x K] view uncertainty; tau scalar
%   Outputs: muBL [N x 1]; SigmaBL [N x N]; M [N x N]

    priorMeanCov = tau * Sigma;
    middle = P * priorMeanCov * P' + Omega;
    muBL = piEq + priorMeanCov * P' * (middle \ (Q - P*piEq));
    M = priorMeanCov - priorMeanCov * P' * (middle \ (P*priorMeanCov));
    M = (M + M') / 2;
    SigmaBL = Sigma + M;
end
