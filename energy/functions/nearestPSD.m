function [Spsd, nNegative] = nearestPSD(S)
%NEARESTPSD Nearest positive semi-definite matrix in Frobenius norm (eigenvalue clipping).
%
%   [Spsd, nNegative] = nearestPSD(S)
%
%   A covariance matrix estimated pairwise (pairwiseCov) is not guaranteed
%   to be positive semi-definite, and with overlapping q-day returns
%   small negative eigenvalues do appear. For a symmetric matrix the nearest
%   PSD matrix in Frobenius norm keeps the eigenvectors and sets the negative
%   eigenvalues to zero (Higham 1988, "Computing a nearest symmetric positive
%   semidefinite matrix", Linear Algebra Appl. 103, Thm 2.1). The same
%   eigendecomposition gives the PCA of Step 3, so no other algorithm is
%   needed.
%   If S has no negative eigenvalue it is returned unchanged.
%
%   Inputs : S [p x p] symmetric matrix
%   Outputs: Spsd [p x p] PSD matrix; nNegative number of eigenvalues set to zero

    S = (S + S') / 2;
    [V, L] = eig(S);
    lambda = diag(L);
    nNegative = sum(lambda < 0);
    if nNegative == 0
        Spsd = S;
        return;
    end
    Spsd = V * diag(max(lambda, 0)) * V';
    Spsd = (Spsd + Spsd') / 2;
end
