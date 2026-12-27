function rc = rollingCorrelation(a, b, window, minObs)
%ROLLINGCORRELATION Trailing-window correlation of two series with missing values.
%
%   rc = rollingCorrelation(a, b, window, minObs)
%
%   rc(t) is the sample correlation of a and b over the days t-window+1..t
%   on which BOTH are available, NaN if fewer than minObs such days (or
%   t < window). Vectorised with moving sums of the masked series: with
%   n, Sa, Sb, Saa, Sbb, Sab the sums over the valid pairs of the window,
%       rho = (n Sab - Sa Sb) / sqrt((n Saa - Sa^2) (n Sbb - Sb^2)),
%   which is the Pearson correlation of corrcoef on the same pairs.
%
%   Inputs : a, b [n x 1] series (NaN allowed); window length in rows;
%            minObs minimum number of valid pairs
%   Output : rc [n x 1]

    a  = a(:);  b = b(:);
    ok = ~isnan(a) & ~isnan(b);
    a0 = a;  a0(~ok) = 0;
    b0 = b;  b0(~ok) = 0;
    k  = [window - 1, 0];                         % trailing window
    n   = movsum(double(ok), k);
    Sa  = movsum(a0, k);       Sb  = movsum(b0, k);
    Saa = movsum(a0.^2, k);    Sbb = movsum(b0.^2, k);
    Sab = movsum(a0 .* b0, k);
    rc  = (n .* Sab - Sa .* Sb) ./ sqrt((n .* Saa - Sa.^2) .* (n .* Sbb - Sb.^2));
    rc(n < minObs) = NaN;
    rc(1:min(window - 1, numel(rc))) = NaN;       % incomplete windows at the start
end
