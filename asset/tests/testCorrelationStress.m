function testCorrelationStress()
%TESTCORRELATIONSTRESS The stressed covariance keeps the volatilities, is a valid
%   covariance, and moves every correlation linearly towards one.
    C = [1 0.3 -0.4; 0.3 1 0.1; -0.4 0.1 1];
    vol = [0.05; 0.15; 0.20];
    S0 = correlationStress(C, vol, 0);
    assert(max(abs(S0 - diag(vol)*C*diag(vol)), [], 'all') < 1e-15, 'alpha = 0 must give the original covariance');
    [S1, C1] = correlationStress(C, vol, 1);
    assert(max(abs(C1 - 1), [], 'all') < 1e-15 && max(abs(S1 - vol*vol'), [], 'all') < 1e-15, ...
        'alpha = 1 must give perfect correlation');
    [Sh, Ch] = correlationStress(C, vol, 0.5);
    assert(max(abs(sqrt(diag(Sh)) - vol)) < 1e-15, 'volatilities must be preserved');
    assert(abs(Ch(1,3) - 0.3) < 1e-15, 'correlation not halfway towards one');
    assert(min(eig(Ch)) > 0, 'stressed correlation matrix not positive definite');
    % with frozen long-only weights the volatility rises and the DR falls
    w = [0.5; 0.3; 0.2];
    S = diag(vol)*C*diag(vol);
    assert(sqrt(w'*Sh*w) > sqrt(w'*S*w), 'the stress must raise the volatility of a long-only portfolio');
end
