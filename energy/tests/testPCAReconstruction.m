function testPCAReconstruction()
%TESTPCARECONSTRUCTION With all the factors dt*sigma*sigma' gives back the covariance (G&S p. 23).
    rng(1);
    p  = 48;
    dt = 1/252;
    A  = 0.01 * randn(p, p);
    S  = A * A' + 1e-6 * eye(p);
    pc = pcaCalibration(S, dt, 0.95);

    sigmaFull = pc.V .* sqrt(pc.lambda') / sqrt(dt);
    relErr = norm(dt * (sigmaFull * sigmaFull') - S, 'fro') / norm(S, 'fro');
    assert(relErr < 1e-12, 'full-rank reconstruction error %.2e', relErr);

    SN = pc.V(:, 1:pc.N) * diag(pc.lambda(1:pc.N)) * pc.V(:, 1:pc.N)';
    assert(norm(pc.SigmaModel - SN, 'fro') / norm(SN, 'fro') < 1e-12, ...
        'SigmaModel differs from the truncated covariance');
    assert(pc.share(pc.N) >= 0.95 && (pc.N == 1 || pc.share(pc.N - 1) < 0.95), ...
        'N is not the smallest number of factors reaching 95%%');
end
