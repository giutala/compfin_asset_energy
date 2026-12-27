function [resDir, figDir, tabDir] = projectFolders(rootDir)
%PROJECTFOLDERS Output folders of the exercise scripts (created if missing).
%
%   [resDir, figDir, tabDir] = projectFolders(rootDir)
%
%   Every script writes to rootDir/results: the .mat file of the exercise,
%   the weights workbook Group03_Weights.xlsx, and the subfolders figures/
%   (PNG) and tables/ (CSV, also the data behind the figures of the report).
%
%   Input  : rootDir project folder
%   Outputs: resDir (.mat files and workbook), figDir (figures), tabDir (csv tables)

    resDir = fullfile(rootDir, 'results');
    figDir = fullfile(resDir, 'figures');
    tabDir = fullfile(resDir, 'tables');
    if ~exist(tabDir, 'dir')
        mkdir(tabDir);
    end
    if ~exist(figDir, 'dir')
        mkdir(figDir);
    end
end
