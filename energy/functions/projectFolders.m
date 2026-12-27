function [resDir, figDir, tabDir] = projectFolders(rootDir)
%PROJECTFOLDERS Output folders of the project steps (created if missing).
%
%   [resDir, figDir, tabDir] = projectFolders(rootDir)
%
%   By default the steps write to rootDir/results, with the subfolders
%   figures/ and tables/. A driver that reruns the steps under other
%   parameters (runRobustness.m) redirects every output to another folder
%   with
%       setappdata(groot, 'energyResultsDir', folder)
%   so that the results of the main run are never overwritten. The setting
%   lives in the graphics root, which survives the clearvars at the top of
%   each step; the driver removes it at the end.
%
%   Input  : rootDir project folder
%   Outputs: resDir (.mat files), figDir (figures), tabDir (csv tables)

    resDir = fullfile(rootDir, 'results');
    if isappdata(groot, 'energyResultsDir')
        resDir = getappdata(groot, 'energyResultsDir');
    end
    figDir = fullfile(resDir, 'figures');
    tabDir = fullfile(resDir, 'tables');
    if ~exist(tabDir, 'dir')
        mkdir(tabDir);
    end
end
