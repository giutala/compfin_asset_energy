function fit = factorFit(S, lambda, V, N, iA, iB, dt)
%FACTORFIT How well an N-factor truncation reproduces the market covariance.
%
%   fit = factorFit(S, lambda, V, N, iA, iB, dt)
%
%   The truncated covariance is S_N = V(:,1:N) diag(lambda(1:N)) V(:,1:N)'.
%   We measure the quantities that matter for the pricing in Steps 4-5:
%     volRatio   [p x 1] model vol / market vol for each forward
%                (truncation always UNDER-estimates the variance of each
%                forward, since it drops positive eigen-components; options
%                are increasing in volatility, so this ratio should stay close to 1)
%     corrErr    mean absolute error on the off-diagonal correlations
%     spreadRatio model / market volatility of ln(F_iA / F_iB): this is the
%                volatility that drives an option to exchange F_iA and F_iB,
%                i.e. the chooser max(F_DE, F_FR) = F_FR + (F_DE - F_FR)^+ of Step 4
%     spreadVolMkt, spreadVolMod  the two spread volatilities (annualised)

    SN = V(:, 1:N) * diag(lambda(1:N)) * V(:, 1:N)';

    dM = sqrt(diag(S));
    dN = sqrt(diag(SN));
    fit.volRatio = dN ./ dM;

    CM = S  ./ (dM * dM');
    CN = SN ./ (dN * dN');
    off = ~eye(size(S));
    fit.corrErr = mean(abs(CN(off) - CM(off)));

    fit.spreadVolMkt = sqrt((S(iA, iA)  + S(iB, iB)  - 2 * S(iA, iB))  / dt);
    fit.spreadVolMod = sqrt((SN(iA, iA) + SN(iB, iB) - 2 * SN(iA, iB)) / dt);
    fit.spreadRatio  = fit.spreadVolMod / fit.spreadVolMkt;
end
