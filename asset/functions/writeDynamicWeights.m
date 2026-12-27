function nRows = writeDynamicWeights(outFile, ids, formationDates, effectiveDates, assetNames, W)
%WRITEDYNAMICWEIGHTS Fill the DYNAMIC_WEIGHTS sheet and the strategy fields of INFO.
%
%   nRows = writeDynamicWeights(outFile, ids, formationDates, effectiveDates, assetNames, W)
%
%   One row per rebalancing date and asset (all assets, also with zero
%   weight), with the columns required by the exam: Group_ID, Version,
%   Strategy_ID, Formation_Date, Effective_From, Asset, Weight. The INFO
%   sheet receives Strategy_Type and Rebalancing_Frequency. The workbook must
%   already exist (written by writeStaticWeights).
%
%   Inputs : outFile workbook; ids struct with fields groupID, version,
%            strategyID, strategyType, frequency; formationDates,
%            effectiveDates [nDates x 1] datetime; assetNames {1 x N};
%            W [nDates x N] weights
%   Output : nRows number of rows written

    if ~isfile(outFile)
        error('writeDynamicWeights:noWorkbook', '%s not found: run Exercise3_RiskBased.m first.', outFile);
    end
    [nDates, N] = size(W);
    nRows = nDates * N;
    rowDate  = repelem((1:nDates)', N);
    rowAsset = repmat((1:N)', nDates, 1);
    Wexp = W';
    formationDates.Format = 'yyyy-MM-dd';
    effectiveDates.Format = 'yyyy-MM-dd';
    Dynamic = table(repmat(ids.groupID, nRows, 1), repmat(ids.version, nRows, 1), ...
        repmat(ids.strategyID, nRows, 1), formationDates(rowDate), effectiveDates(rowDate), ...
        string(assetNames(rowAsset))', Wexp(:), ...
        'VariableNames', {'Group_ID', 'Version', 'Strategy_ID', 'Formation_Date', 'Effective_From', 'Asset', 'Weight'});
    writetable(Dynamic, outFile, 'Sheet', 'DYNAMIC_WEIGHTS', 'Range', 'A1');
    writecell({ids.strategyType, ids.frequency}, outFile, 'Sheet', 'INFO', 'Range', 'C2');
end
