function d = daysInMonthIdx(k)
%DAYSINMONTHIDX Number of calendar days of the month(s) with absolute index k.
%
%   d = daysInMonthIdx(k)
%
%   Throughout Step 2 a calendar month is identified by the integer
%       k = 12*year + (month - 1)
%   (e.g. January 2026 -> 24312, February 2026 -> 24313). With this
%   "absolute month index" adding h months is simply k + h, and comparing
%   delivery periods is a comparison of integers.
%   k can be a scalar or an array; d has the same size.

    y = floor(k / 12);
    m = mod(k, 12) + 1;
    d = eomday(y, m);
end
