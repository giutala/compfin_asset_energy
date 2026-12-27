function [piEq, lambda] = impliedReturns(Sigma, wRef, marketRiskPremium)
%IMPLIEDRETURNS Equilibrium excess returns by reverse optimisation.
%
%   [piEq, lambda] = impliedReturns(Sigma, wRef, marketRiskPremium)
%
%       lambda = MRP / (wRef' Sigma wRef),     pi = lambda Sigma wRef
%
%   pi is the vector of expected excess returns under which wRef is the
%   unconstrained mean-variance optimum, and lambda is calibrated so that
%   the reference portfolio earns exactly the market risk premium:
%   wRef' pi = MRP. Since (Sigma wRef)_i = Cov(r_i, r_ref), an asset gets a
%   high implied return when it is volatile and correlated with wRef.
%
%   Inputs : Sigma [N x N] annualised covariance; wRef [N x 1];
%            marketRiskPremium (annual, decimal)
%   Outputs: piEq [N x 1]; lambda risk-aversion coefficient

    lambda = marketRiskPremium / (wRef' * Sigma * wRef);
    piEq = lambda * Sigma * wRef;
end
