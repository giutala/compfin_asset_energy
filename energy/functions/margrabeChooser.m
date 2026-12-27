function [price, d1, d2, exchange] = margrabeChooser(F1, F2, v, DF)
%MARGRABECHOOSER Closed-form price of the chooser max(F1(T), F2(T)) on two lognormal forwards.
%
%   [price, d1, d2, exchange] = margrabeChooser(F1, F2, v, DF)
%
%   Decomposition:  max(F1, F2) = F2 + (F1 - F2)^+
%   i.e. one forward plus an option to EXCHANGE F2 for F1 (Margrabe, 1978).
%   Under the risk-neutral measure the two forwards are driftless and jointly
%   lognormal (G&S model: deterministic volatilities, Gaussian log-prices), so
%   E[F2(T)] = F2(t0) and, by the change of numeraire to F2,
%
%       E[(F1(T) - F2(T))^+] = F1 N(d1) - F2 N(d2)
%       d1 = ( ln(F1/F2) + v^2/2 ) / v ,   d2 = d1 - v
%       v^2 = Var[ ln F1(T) - ln F2(T) ] = Var1 + Var2 - 2 Cov12
%
%   Hence  price = DF * ( F1 N(d1) + F2 N(-d2) ),   symmetric in (F1, F2).
%   No interest rate enters d1, d2 (the strike is itself a forward), only the
%   discounting of the payoff paid at T. As v -> 0 the price tends to
%   DF*max(F1,F2); as v -> infinity it tends to DF*(F1+F2): the no-arbitrage
%   bounds are the two limits of the formula.
%
%   Inputs : F1, F2 forward prices at t0; v total std of ln(F1/F2) at T
%            (NOT annualised); DF discount factor to the payment date
%   Outputs: price, d1, d2, exchange = DF*(F1 N(d1) - F2 N(d2)) (exchange option)

    Ncdf = @(x) 0.5 * erfc(-x / sqrt(2));      % standard normal cdf (no toolbox)
    if v <= 0
        d1 = sign(log(F1 / F2)) * Inf;          % deterministic case
        d2 = d1;
        price    = DF * max(F1, F2);
        exchange = DF * max(F1 - F2, 0);
        return;
    end
    d1 = (log(F1 / F2) + 0.5 * v^2) / v;
    d2 = d1 - v;
    exchange = DF * (F1 * Ncdf(d1) - F2 * Ncdf(d2));
    price    = DF * F2 + exchange;
end
