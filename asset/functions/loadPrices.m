function [dates, prices, assetNames] = loadPrices(file, sheet)
%LOADPRICES Daily total-return index levels from the exam workbook.
%
%   [dates, prices, assetNames] = loadPrices(file, sheet)
%
%   The first column holds the dates (Excel serial numbers, text or
%   datetime: all are accepted), the other columns the index level of each
%   asset. The asset names are kept exactly as in the file header, as the
%   exam requires. Rows with a missing price are removed.
%
%   Inputs : file  workbook path; sheet  sheet name (optional: first sheet)
%   Outputs: dates [T x 1] datetime, prices [T x N], assetNames {1 x N}

    if nargin < 2 || isempty(sheet)
        TBL = readtable(file, 'VariableNamingRule', 'preserve');
    else
        TBL = readtable(file, 'Sheet', sheet, 'VariableNamingRule', 'preserve');
    end
    rawDates   = TBL{:, 1};
    assetNames = TBL.Properties.VariableNames(2:end);
    prices     = TBL{:, 2:end};

    if isdatetime(rawDates)
        dates = rawDates;
    elseif isnumeric(rawDates)
        dates = datetime(rawDates, 'ConvertFrom', 'excel');
    else
        dates = datetime(rawDates);
    end

    validRows = ~any(ismissing(prices), 2);
    dates  = dates(validRows);
    prices = prices(validRows, :);
end
