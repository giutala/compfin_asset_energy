function testImpliedReturns()
%TESTIMPLIEDRETURNS Reverse optimisation: the reference earns the MRP and is the
%   unconstrained mean-variance optimum under pi with the implied lambda.
    rng(2);
    A = randn(5);
    Sigma = A*A'/10 + 0.01*eye(5);
    wRef = [0.3; 0.25; 0.2; 0.15; 0.1];
    [piEq, lambda] = impliedReturns(Sigma, wRef, 0.05);
    assert(abs(wRef' * piEq - 0.05) < 1e-14, 'the reference must earn the market risk premium');
    wOpt = (lambda * Sigma) \ piEq;
    assert(max(abs(wOpt - wRef)) < 1e-12, 'pi does not give back the reference portfolio');
end
