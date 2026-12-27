function p = blackPrice(F, K, V, DF, isCall)
%BLACKPRICE Black (1976) price of a European call/put on a lognormal martingale (G&S eq. 6).
%
%   p = blackPrice(F, K, V, DF, isCall)
%
%       call = DF * ( F N(d1) - K N(d2) ),   put = DF * ( K N(-d2) - F N(-d1) )
%       d1 = ( ln(F/K) + V/2 ) / sqrt(V),    d2 = d1 - sqrt(V)
%
%   V is the TOTAL variance of ln F at expiry (Var[log F(T0)] in G&S eq. 6),
%   which in the HJM model is computed with Ito's isometry along the
%   time-to-delivery buckets. Works element-wise on vectors F, K, V, DF.

    Ncdf = @(x) 0.5 * erfc(-x / sqrt(2));
    sV = sqrt(V);
    d1 = (log(F ./ K) + 0.5 * V) ./ sV;
    d2 = d1 - sV;
    if isCall
        p = DF .* (F .* Ncdf(d1) - K .* Ncdf(d2));
    else
        p = DF .* (K .* Ncdf(-d2) - F .* Ncdf(-d1));
    end
end
