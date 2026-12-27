function S = simulateSpotMonth(F, Vd, inc, M, antithetic)
%SIMULATESPOTMONTH Exact simulation of the daily spot over the delivery month (G&S eq. 12).
%
%   S = simulateSpotMonth(F, Vd, inc, M, antithetic)
%
%   ln(S_d / F) is Gaussian with variance Vd(d); between two exercise days
%   it receives an independent Gaussian increment of variance inc(d):
%     X_1 = -Vd(1)/2 + sqrt(Vd(1)) Z_0
%     X_d = X_{d-1} - inc(d)/2 + sqrt(inc(d)) Z_d,   S_d = F exp(X_d)
%   This is the exact law of the G&S spot for one market: the multi-factor
%   structure only enters through the scalar variances (sum over the N
%   independent Brownian motions), so simulating the N factors and summing
%   them would give the same distribution at a higher cost. The -1/2
%   corrections make every S_d a martingale: E[S_d] = F(t0, d).
%
%   Inputs : F forward of the delivery month at t0; Vd, inc [D x 1]
%            (spotVarianceSchedule); M paths (even if antithetic);
%            antithetic true -> paths with Z and -Z
%   Output : S [M x D] simulated spot prices. The caller sets rng.

    D = numel(Vd);
    if antithetic
        m = M / 2;
    else
        m = M;
    end
    Z  = randn(m, D);                         % column 1 drives the whole history up to day 1
    if antithetic
        Z = [Z; -Z];
    end
    sdInc = sqrt(inc(:))';                    % [1 x D], sdInc(1) = sqrt(Vd(1))
    X = cumsum(-0.5 * inc(:)' + sdInc .* Z, 2);
    S = F * exp(X);
end
