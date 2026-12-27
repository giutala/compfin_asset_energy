function data = loadPowerData(fileName)
%LOADPOWERDATA Load the DE/FR power swap dataset and parse the contract labels.
%
%   data = loadPowerData(fileName)
%
%   Reads the csv file with the daily settlement prices of German and French
%   base-load electricity swaps ("futures") and returns a struct with fields:
%
%       dates   [nObs x 1]  datetime  trading dates (sorted, unique)
%       prices  [nObs x nC] double    prices in EUR/MWh (NaN = not quoted that day)
%       names   {1 x nC}    cell      original column labels (e.g. 'TRDEBMc1')
%       country {1 x nC}    cell      market area: 'DE' or 'FR'
%       type    [1 x nC]    char      delivery period: 'M' month, 'Q' quarter, 'Y' year
%       h       [1 x nC]    double    position on the curve (1 = front contract)
%       labels  {1 x nC}    cell      short readable label (e.g. 'DE M1')
%
%   Label convention used in the file (e.g. TRDEBMc1):
%       TR   -> data-vendor root code (common to all columns)
%       DE   -> market area (DE = Germany, FR = France)
%       B    -> base-load (delivery in all hours of the delivery period)
%       M    -> delivery period (M = month, Q = quarter, Y = calendar year)
%       c1   -> continuation index: c1 = front (next) period, c2 = the one
%               after, and so on. These are ROLLING series: e.g. Mc1 is the
%               November contract during October and the December contract
%               during November (this is what creates the roll jumps).

    % ---------------------------------------------------------------------
    % 1) Import options: first column is the date (ISO format yyyy-MM-dd),
    %    all the others are prices. Empty cells are read as NaN, which is
    %    exactly how we want to represent "no quotation on that day".
    % ---------------------------------------------------------------------
    opts      = detectImportOptions(fileName, 'FileType', 'text', 'Delimiter', ',');
    dateVar   = opts.VariableNames{1};
    priceVars = opts.VariableNames(2:end);
    opts      = setvartype(opts, dateVar, 'datetime');
    opts      = setvaropts(opts, dateVar, 'InputFormat', 'yyyy-MM-dd');
    opts      = setvartype(opts, priceVars, 'double');
    T         = readtable(fileName, opts);

    % ---------------------------------------------------------------------
    % 2) Chronological order and uniqueness of the dates. Log-returns are
    %    computed between consecutive rows, so the rows MUST be sorted and
    %    each date must appear once. If a date were duplicated we keep the
    %    last record (most recent revision of the settlement price).
    % ---------------------------------------------------------------------
    T     = sortrows(T, dateVar);
    dates = T.(dateVar);
    [~, iLast] = unique(dates, 'last');
    if numel(iLast) < numel(dates)
        warning('loadPowerData:duplicates', ...
            '%d duplicated dates found: the last record is kept.', ...
            numel(dates) - numel(iLast));
        T     = T(sort(iLast), :);
        dates = T.(dateVar);
    end

    % ---------------------------------------------------------------------
    % 3) Parse each label with a regular expression to obtain country,
    %    delivery type and curve position. An unexpected label stops the
    %    code: better to fail loudly than to mis-classify a contract.
    % ---------------------------------------------------------------------
    nC      = numel(priceVars);
    country = cell(1, nC);
    type    = blanks(nC);
    h       = zeros(1, nC);
    labels  = cell(1, nC);
    for j = 1:nC
        tok = regexp(priceVars{j}, '^TR([A-Z]{2})B([MQY])c(\d+)$', 'tokens', 'once');
        if isempty(tok)
            error('loadPowerData:badLabel', 'Unrecognised contract label: %s', priceVars{j});
        end
        country{j} = tok{1};
        type(j)    = tok{2};
        h(j)       = str2double(tok{3});
        labels{j}  = sprintf('%s %s%d', country{j}, type(j), h(j));
    end

    % ---------------------------------------------------------------------
    % 4) Output struct
    % ---------------------------------------------------------------------
    data.dates   = dates;
    data.prices  = T{:, priceVars};
    data.names   = priceVars;
    data.country = country;
    data.type    = type;
    data.h       = h;
    data.labels  = labels;
end
