function testRealMartingale()
%TESTREALMARTINGALE Forwards simulated with the calibrated sigma* are martingales with the model variance.
%   Chooser bucket of DE and FR over one year. Skipped if results/step3_pca.mat is missing.
    file = fullfile(fileparts(mfilename('fullpath')), '..', 'results', 'step3_pca.mat');
    if ~exist(file, 'file')
        fprintf('      skipped: %s not found (run main.m)\n', file);
        return;
    end
    load(file, 'step3');
    if ~isfield(step3, 'qSens')
        fprintf('      skipped: results/ was written by an older version of the code (run main.m)\n');
        return;
    end
    rng(9);
    h    = step3.hChooser;
    rows = [h; step3.H + h];
    F0   = step3.F0(h, :)';
    n    = 2e5;
    FT = simulateTerminalForwards(F0, step3.sigmaStar, rows, 1, n, true, 1e5);
    pairAvg = 0.5 * (FT(:, 1:n/2) + FT(:, n/2+1:end));
    z = (mean(FT, 2) - F0) ./ (std(pairAvg, 0, 2) / sqrt(n / 2));
    assert(all(abs(z) < 4), 'E[F(T)] differs from F(t0), z = %s', mat2str(z', 3));
    varModel = sum(step3.sigmaStar(rows, :).^2, 2);
    relVar = max(abs(var(log(FT ./ F0), 0, 2) ./ varModel - 1));
    assert(relVar < 0.03, 'Var ln F differs from the model by %.3f', relVar);
end
