function [dates, prices] = appendHiddenPrices(dates, prices, assetNames, hiddenPath)
%APPENDHIDDENPRICES Append the hidden out-of-sample prices (4d) to the in-sample series.
%
%   [dates, prices] = appendHiddenPrices(dates, prices, assetNames, hiddenPath)
%
%   The hidden levels are chained to the in-sample ones: if the hidden file
%   contains the last in-sample date, every asset is rescaled so that the
%   two series coincide on that date (this also handles a rebased file). If
%   there is no common date the levels are assumed to continue the
%   in-sample ones, unless they look rebased (first hidden level more than
%   20% away from the last in-sample level): then they are rescaled to the
%   last in-sample level, the return of the first hidden day is set to zero
%   and a warning is printed. Only the dates after the last in-sample date
%   are appended.
%
%   Inputs : dates [T x 1]; prices [T x N]; assetNames {1 x N};
%            hiddenPath path of Exam_Asset_Prices_HiddenOOS.xlsx
%   Outputs: dates, prices extended with the hidden period

    if ~isfile(hiddenPath)
        error('appendHiddenPrices:notFound', 'Hidden-period file %s not found.', hiddenPath);
    end
    H = readtable(hiddenPath, 'VariableNamingRule', 'preserve');
    hDates = H{:,1};
    if ~isdatetime(hDates)
        if isnumeric(hDates)
            hDates = datetime(hDates, 'ConvertFrom', 'excel');
        else
            hDates = datetime(hDates);
        end
    end
    [ok, loc] = ismember(assetNames, H.Properties.VariableNames);
    if ~all(ok)
        error('appendHiddenPrices:assets', 'The hidden file does not contain all the assets.');
    end
    hPrices = H{:, loc};
    keep = ~any(ismissing(hPrices), 2);
    hDates = hDates(keep);  hPrices = hPrices(keep,:);
    iOverlap = find(hDates == dates(end), 1);
    if ~isempty(iOverlap)
        scale = prices(end,:) ./ hPrices(iOverlap,:);
    else
        scale = ones(1, numel(assetNames));
        if any(abs(hPrices(1,:) ./ prices(end,:) - 1) > 0.2)
            warning('appendHiddenPrices:rebased', ['Hidden prices look rebased and share no date ' ...
                'with the in-sample file: the first hidden-day return is set to zero.']);
            scale = prices(end,:) ./ hPrices(1,:);
        end
    end
    isNew = hDates > dates(end);
    dates  = [dates; hDates(isNew)];
    prices = [prices; hPrices(isNew,:) .* scale];
    fprintf('Hidden period appended: %d new days, %s - %s\n', sum(isNew), ...
        char(min(hDates(isNew)), 'dd-MMM-yyyy'), char(max(hDates(isNew)), 'dd-MMM-yyyy'));
end
