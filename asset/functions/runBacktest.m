function [gross, net, turnover] = runBacktest(Wt, retBt, rebalRows, costRate)
%RUNBACKTEST Daily returns of a rebalanced strategy, with turnover and costs.
%
%   [gross, net, turnover] = runBacktest(Wt, retBt, rebalRows, costRate)
%
%   On each rebalancing row the weights are reset to the target, before the
%   return of that day; in between they drift with the returns,
%       w <- w .* (1 + r) / (1 + w'r).
%   Turnover_k = sum_i |w_target,i - w_before,i| with w_before the drifted
%   weights; the cost costRate * Turnover_k is paid on the rebalancing day.
%   The initial entry is free (its turnover is recorded as zero).
%
%   Inputs : Wt [nDates x N] target weights; retBt [nObs x N] daily returns;
%            rebalRows [nDates x 1] rows of retBt where the targets apply;
%            costRate cost per unit of turnover (0.0010 = 10 bps)
%   Outputs: gross, net [nObs x 1] daily returns; turnover [nDates x 1]

    nObs = size(retBt, 1);
    gross = zeros(nObs, 1);
    net = zeros(nObs, 1);
    turnover = zeros(numel(rebalRows), 1);
    isRebal = false(nObs, 1);  isRebal(rebalRows) = true;
    k = 0;  w = [];
    for t = 1:nObs
        cost = 0;
        if isRebal(t)
            k = k + 1;
            wTarget = Wt(k,:)';
            if ~isempty(w)
                turnover(k) = sum(abs(wTarget - w));
                cost = costRate * turnover(k);
            end
            w = wTarget;
        end
        r = retBt(t,:)';
        rp = w' * r;
        gross(t) = rp;
        net(t) = rp - cost;
        w = w .* (1 + r) / (1 + rp);
    end
end
