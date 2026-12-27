function s = swingTestSetup()
%SWINGTESTSETUP Synthetic swing close to the project one (used by the swing tests).
%   30 calendar days, Var[ln S] = 0.29 on day 1 plus 0.0008 per weekday
%   (no new information at weekends), F = 86.9, K = 40, r = 2%.
    days    = datetime(2027, 11, 1:30)';
    s.inc   = [0.29; 0.0008 * ~isweekend(days(2:end))];
    s.Vd    = cumsum(s.inc);
    s.D     = numel(days);
    s.F     = 86.9;
    s.K     = 40;
    s.DF    = exp(-0.02 * (2 + (0:s.D-1)' / 365));
    s.G     = 6001;                 % as in Step 5: grid error ~0.005 EUR at N = D
    s.nGH   = 31;
    s.callE = blackPrice(s.F, s.K, s.Vd, s.DF, true);
    s.putE  = blackPrice(s.F, s.K, s.Vd, s.DF, false);
end
