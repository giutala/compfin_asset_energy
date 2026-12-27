function [ret, retDates] = simpleReturns(prices, dates)
%SIMPLERETURNS Daily simple returns, each assigned to its ending date.
%
%   [ret, retDates] = simpleReturns(prices, dates)
%
%   r_t = P_t / P_{t-1} - 1. The returns are computed on the full price
%   series, before any split into estimation and evaluation periods, as the
%   exam instructions require; the return of day t is dated t.
%
%   Inputs : prices [T x N] levels; dates [T x 1]
%   Outputs: ret [T-1 x N]; retDates [T-1 x 1] = dates(2:end)

    ret      = prices(2:end, :) ./ prices(1:end-1, :) - 1;
    retDates = dates(2:end);
end
