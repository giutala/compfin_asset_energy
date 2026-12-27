function pc = pcaCalibration(S, dt, varTarget)
%PCACALIBRATION PCA of the covariance of log-returns and volatility matrix sigma* (G&S Sec. 3.5-3.6).
%
%   pc = pcaCalibration(S, dt, varTarget)
%
%   Model (G&S eq. 7): dF/F = sigma dW, with W standard Brownian motion with
%   independent components. Daily log-returns X then have covariance
%       Sigma = dt * sigma * sigma'                       (G&S Sec. 3.5)
%   Diagonalising Sigma = C Gamma C' (C orthogonal, Gamma diagonal with the
%   eigenvalues in decreasing order) gives sigma = C Gamma^(1/2) dt^(-1/2).
%   Keeping only the first N eigenpairs (G&S Sec. 3.6):
%       sigma* = C* (Gamma*)^(1/2) dt^(-1/2)              [p x N]
%   i.e. N independent Brownian motions drive all the p forwards.
%
%   Total variance and explained share (G&S Theorem 3.1): the total variance
%   is trace(Sigma) = sum of the eigenvalues, and the share explained by the
%   first k components is sum_{i<=k} lambda_i / trace(Sigma).
%
%   Inputs
%       S          [p x p] covariance matrix of DAILY log-returns
%       dt         time step of the returns in years (1/252)
%       varTarget  share of variance to retain (e.g. 0.95); N is the smallest
%                  number of components reaching it
%   Output struct pc
%       lambda   [p x 1] eigenvalues (decreasing)
%       V        [p x p] eigenvectors (columns), sign-normalised
%       share    [p x 1] cumulative share of explained variance
%       N        number of retained factors
%       sigmaStar[p x N] annualised volatility loadings sigma*
%       SigmaModel [p x p] covariance implied by sigma*: dt*sigma*sigma*'
%
%   Sign convention. Eigenvectors are defined up to the sign (more generally
%   sigma* is unique only up to an orthogonal transformation, G&S Remark 1):
%   the sign does not change the model. Each eigenvector is oriented so that
%   the sum of its entries is positive, which makes the first component read
%   as a "level" factor (all forwards up together).

    S = (S + S') / 2;                       % remove round-off asymmetry
    [V, L]   = eig(S);
    [lambda, ord] = sort(diag(L), 'descend');
    V = V(:, ord);

    for k = 1:size(V, 2)                    % sign normalisation
        if sum(V(:, k)) < 0
            V(:, k) = -V(:, k);
        end
    end

    share = cumsum(lambda) / trace(S);
    N     = find(share >= varTarget, 1);
    % Positive eigenvalues: those set to zero by nearestPSD come back from
    % eig as +-1e-18 rounding noise, so a relative tolerance is used.
    nPos  = sum(lambda > 1e-12 * lambda(1));
    if N > nPos
        error('pcaCalibration:nonPSD', 'Requested factors exceed the positive eigenvalues.');
    end

    Cstar     = V(:, 1:N);                  % C*      [p x N]
    gStar     = lambda(1:N)';               % Gamma*  (as a row)
    sigmaStar = Cstar .* sqrt(gStar) / sqrt(dt);

    pc.lambda     = lambda;
    pc.nPos       = nPos;               % number of (numerically) positive eigenvalues
    pc.V          = V;
    pc.share      = share;
    pc.N          = N;
    pc.varTarget  = varTarget;
    pc.sigmaStar  = sigmaStar;
    pc.SigmaModel = dt * (sigmaStar * sigmaStar');
end
