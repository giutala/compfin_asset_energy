function D = portfolioDiagnostics(labels, W, mu, Sigma, G)
%PORTFOLIODIAGNOSTICS Construction-period diagnostics required by the exam.
%
%   D = portfolioDiagnostics(labels, W, mu, Sigma, G)
%
%   For each portfolio (column of W), under the model (mu, Sigma):
%     ExpRetPct     w' mu                         (NaN if mu is empty)
%     VolPct        sqrt(w' Sigma w)
%     ExpSharpe     w' mu / sqrt(w' Sigma w)       (ex-ante, rf = 0)
%     MaxWeightPct  max_i w_i
%     HHI, EffN     sum_i w_i^2 and 1/HHI          (capital concentration)
%     DR            w' sigma / sqrt(w' Sigma w)    (Diversification Ratio)
%     RBE           sum_i (RRC_i - 1/N)^2          (risk-budget error)
%     group exposures G*w, one column per row of G
%   Returns, volatilities, weights and exposures are in percent.
%
%   Inputs : labels {P x 1}; W [N x P]; mu [N x 1] or []; Sigma [N x N];
%            G [4 x N] (Equity, Government Bonds, Credit, Real Assets)
%   Output : D table, one row per portfolio

    [N, nP] = size(W);
    vol = sqrt(sum(W .* (Sigma * W), 1))';
    if isempty(mu)
        expRet = nan(nP, 1);
    else
        expRet = (mu' * W)';
    end
    HHI = sum(W.^2, 1)';
    DR  = (sqrt(diag(Sigma))' * W)' ./ vol;
    RBE = sum((riskContributions(W, Sigma) - 1/N).^2, 1)';
    grp = 100 * (G * W)';
    D = table(labels(:), 100*expRet, 100*vol, expRet ./ vol, 100*max(W, [], 1)', HHI, 1 ./ HHI, DR, RBE, ...
        grp(:, 1), grp(:, 2), grp(:, 3), grp(:, 4), ...
        'VariableNames', {'Portfolio', 'ExpRetPct', 'VolPct', 'ExpSharpe', 'MaxWeightPct', 'HHI', 'EffN', ...
        'DR', 'RBE', 'EquityPct', 'GovPct', 'CreditPct', 'RealPct'});
end
