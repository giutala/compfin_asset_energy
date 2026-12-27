function G = groupMatrix(mapFile, assetNames, groupLabels)
%GROUPMATRIX Selector matrix of the asset classes, from the exam mapping file.
%
%   G = groupMatrix(mapFile, assetNames, groupLabels)
%
%   G(g, i) = 1 if asset i belongs to group g, so that G*w gives the total
%   weight of each group and G*RRC its share of risk. The groups are read
%   from the sheet 'Mapping' (columns Asset, Group) of the exam file.
%
%   Inputs : mapFile path of Exam_Asset_Mapping.xlsx; assetNames {1 x N};
%            groupLabels {1 x nG} group names as written in the file
%   Output : G [nG x N]

    map = readtable(mapFile, 'Sheet', 'Mapping');
    N = numel(assetNames);
    G = zeros(numel(groupLabels), N);
    for g = 1:numel(groupLabels)
        G(g, ismember(assetNames, map.Asset(strcmp(map.Group, groupLabels{g})))) = 1;
    end
    if any(sum(G, 1) ~= 1)
        error('groupMatrix:mapping', 'Every asset must belong to exactly one group of the mapping file.');
    end
end
