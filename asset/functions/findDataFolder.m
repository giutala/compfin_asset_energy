function dataDir = findDataFolder(rootDir)
%FINDDATAFOLDER Folder that contains the exam data files.
%
%   dataDir = findDataFolder(rootDir)
%
%   The exam files (Exam_Asset_Prices.xlsx, Exam_Asset_Mapping.xlsx,
%   BL_Reference_Weights_A.xlsx, Weights_Template_Version_A.xlsx) are looked
%   for, in this order, in rootDir/data, in rootDir and in rootDir/../data,
%   so that the code runs both from the project folder and from the unzipped
%   submission with the data copied next to the scripts.
%
%   Input  : rootDir project folder
%   Output : dataDir first folder that contains Exam_Asset_Prices.xlsx

    candidates = {fullfile(rootDir, 'data'), rootDir, fullfile(rootDir, '..', 'data')};
    hasData = cellfun(@(d) isfile(fullfile(d, 'Exam_Asset_Prices.xlsx')), candidates);
    if ~any(hasData)
        error('findDataFolder:notFound', ['Exam_Asset_Prices.xlsx not found in %s/data, ' ...
            'in %s or in its parent data folder.'], rootDir, rootDir);
    end
    dataDir = candidates{find(hasData, 1)};
end
