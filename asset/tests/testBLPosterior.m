function testBLPosterior()
%TESTBLPOSTERIOR Black-Litterman posterior: limits in the view confidence, the
%   compromise for one view with c = 1, and a valid predictive covariance.
    rng(3);
    A = randn(4);
    Sigma = A*A'/20 + 0.01*eye(4);
    piEq = [0.05; 0.04; 0.03; 0.02];
    tau = 1/250;
    P = [1 -1 0 0; 0 0 1 0];
    Q = [0.02; 0.01];
    prior = tau * diag(diag(P*Sigma*P'));
    % very uncertain views: posterior = prior
    muWeak = blPosterior(piEq, Sigma, P, Q, 1e8 * prior, tau);
    assert(max(abs(muWeak - piEq)) < 1e-9, 'uninformative views must leave the prior unchanged');
    % almost certain views: the view portfolios match the targets
    muStrong = blPosterior(piEq, Sigma, P, Q, 1e-10 * prior, tau);
    assert(max(abs(P*muStrong - Q)) < 1e-8, 'certain views must be matched exactly');
    % one view with Omega = tau p Sigma p' (c = 1): posterior halfway between prior and target
    p = P(1,:);
    mu1 = blPosterior(piEq, Sigma, p, Q(1), tau * (p*Sigma*p'), tau);
    assert(abs(p*mu1 - (p*piEq + Q(1))/2) < 1e-14, 'c = 1 must give the halfway compromise');
    % predictive covariance: Sigma + M with M symmetric PSD and smaller than tau Sigma
    [~, SigmaBL, M] = blPosterior(piEq, Sigma, P, Q, prior, tau);
    assert(isequal(M, M') && isequal(SigmaBL, Sigma + M), 'M or SigmaBL not as defined');
    assert(min(eig(M)) > -1e-15 && min(eig(tau*Sigma - M)) > -1e-15, 'M must lie between 0 and tau Sigma');
end
