function nRows = writeStaticWeights(templateFile, outFile, groupID, portfolioIDs, assetNames, W)
%WRITESTATICWEIGHTS Fill the STATIC_WEIGHTS sheet of the exam workbook.
%
%   nRows = writeStaticWeights(templateFile, outFile, groupID, portfolioIDs, assetNames, W)
%
%   The exam template is copied to outFile (sheets and columns unchanged)
%   and, for every row of STATIC_WEIGHTS, the weight of its Portfolio_ID and
%   Asset is written as a value (no formulas), with the Group_ID in column A
%   of STATIC_WEIGHTS and of INFO. Before writing, weights below 1e-8 are set
%   to zero and each portfolio is renormalised to sum exactly to one; the
%   function stops on a negative weight, a wrong sum or an unknown row.
%
%   Inputs : templateFile Weights_Template_Version_A.xlsx; outFile workbook
%            to write; groupID e.g. "Group03"; portfolioIDs {1 x P};
%            assetNames {1 x N}; W [N x P] weights
%   Output : nRows number of rows written

    W(abs(W) < 1e-8) = 0;
    W = W ./ sum(W, 1);
    if any(W(:) < 0)
        error('writeStaticWeights:negative', 'Negative weight found.');
    end
    if any(abs(sum(W, 1) - 1) > 1e-12)
        error('writeStaticWeights:sum', 'Weights do not sum to 1.');
    end

    copyfile(templateFile, outFile);
    staticTbl = readtable(outFile, 'Sheet', 'STATIC_WEIGHTS');
    nRows = height(staticTbl);
    weightCol = zeros(nRows, 1);
    for r = 1:nRows
        k = find(strcmp(portfolioIDs, staticTbl.Portfolio_ID{r}));
        i = find(strcmp(assetNames, staticTbl.Asset{r}));
        if isempty(k) || isempty(i)
            error('writeStaticWeights:row', 'Row %d: unknown Portfolio_ID or Asset.', r);
        end
        weightCol(r) = W(i, k);
    end
    writematrix(repmat(groupID, nRows, 1), outFile, 'Sheet', 'STATIC_WEIGHTS', 'Range', 'A2');
    writematrix(weightCol, outFile, 'Sheet', 'STATIC_WEIGHTS', 'Range', 'F2');
    writematrix(groupID, outFile, 'Sheet', 'INFO', 'Range', 'A2');
end
