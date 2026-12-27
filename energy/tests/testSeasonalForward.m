function testSeasonalForward()
%TESTSEASONALFORWARD Quarter/Cal ratio of the reference year applied to the target month.
    k      = 12 * 2025 + 11 + (0:23)';                      % Dec-2025 ... Nov-2027
    deliv0 = datetime(floor(k / 12), mod(k, 12) + 1, 1);
    F0     = 80 * ones(24, 1);                              % flat 2027
    F0(1)  = 120;                                           % Dec-2025
    shape  = [100 100 100 60 60 60 70 70 70 110 110 110]';  % 2026 by month
    F0(2:13) = shape;

    w = eomday(2026, (1:12)');
    avgCal = sum(w .* shape) / sum(w);
    [Fs, ratio] = seasonalForward(F0, deliv0, datetime(2027, 4, 1), 2026);
    assert(abs(ratio - 60 / avgCal) < 1e-12 && abs(Fs - 80 * 60 / avgCal) < 1e-10, ...
        'wrong seasonal forward: %.6f (ratio %.6f)', Fs, ratio);

    F0(2:13) = 90;                                          % flat reference year
    [Fs, ratio] = seasonalForward(F0, deliv0, datetime(2027, 11, 1), 2026);
    assert(abs(ratio - 1) < 1e-12 && abs(Fs - 80) < 1e-10, 'flat reference year must give ratio 1');
end
