function testRealWorkbook()
%TESTREALWORKBOOK The weights workbook satisfies every rule of the exam instructions.
%   Values only, all 10 assets for every portfolio and date, weights in [0, 1]
%   summing to one, unique combinations, Formation_Date < Effective_From,
%   Exercise 4 within the 35% cap, at most one rebalance per month.
%   Skipped (with a message) if results/Group03_Weights.xlsx is missing: run main.m first.
    file = fullfile(fileparts(mfilename('fullpath')), '..', 'results', 'Group03_Weights.xlsx');
    if ~exist(file, 'file')
        fprintf('      skipped: %s not found (run main.m)\n', file);
        return;
    end
    S = readtable(file, 'Sheet', 'STATIC_WEIGHTS');
    assert(height(S) == 11*10, 'STATIC_WEIGHTS must have 11 portfolios x 10 assets');
    assert(all(S.Weight >= 0 & S.Weight <= 1) && ~any(isnan(S.Weight)), 'static weights out of [0, 1] or blank');
    [g, ids] = findgroups(S.Portfolio_ID);
    assert(numel(ids) == 11 && max(abs(splitapply(@sum, S.Weight, g) - 1)) < 1e-9, 'static weights must sum to one');
    assert(height(unique(S(:, {'Portfolio_ID', 'Asset'}))) == height(S), 'duplicate Portfolio_ID x Asset');
    assert(all(strcmp(S.Group_ID, 'Group03')), 'Group_ID');

    D = readtable(file, 'Sheet', 'DYNAMIC_WEIGHTS');
    [g, eff] = findgroups(D.Effective_From);
    assert(all(splitapply(@numel, D.Weight, g) == 10), 'every rebalance must list the 10 assets');
    assert(max(abs(splitapply(@sum, D.Weight, g) - 1)) < 1e-9, 'dynamic weights must sum to one');
    assert(all(D.Weight >= 0) && all(D.Weight <= 0.35), 'Exercise 4 weights must be in [0, 35%]');
    assert(all(D.Formation_Date < D.Effective_From), 'Formation_Date must precede Effective_From');
    monthKey = year(eff)*12 + month(eff);
    assert(numel(unique(monthKey)) == numel(monthKey), 'at most one rebalance per month');
    assert(height(unique(D(:, {'Effective_From', 'Asset'}))) == height(D), 'duplicate Effective_From x Asset');

    I = readtable(file, 'Sheet', 'INFO');
    assert(strcmp(I.Strategy_Type{1}, 'Dynamic') && strcmp(I.Rebalancing_Frequency{1}, 'Monthly'), 'INFO sheet');
end
