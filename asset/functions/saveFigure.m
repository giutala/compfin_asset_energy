function saveFigure(fig, folder, name)
%SAVEFIGURE Save a figure as PNG in the given folder (created if missing).
%
%   saveFigure(fig, folder, name)
%
%   exportgraphics (R2020a+) gives tight, high-resolution images; on older
%   releases we fall back to saveas. The figure is forced to the light
%   theme where the release supports themes.

    if ~exist(folder, 'dir')
        mkdir(folder);
    end
    file = fullfile(folder, [name '.png']);

    % Light background whatever the desktop theme: from R2025a MATLAB can
    % draw figures in a dark theme, unsuitable for a printed report. The
    % function theme does not exist in older releases, which are always light.
    if exist('theme', 'file') || exist('theme', 'builtin')
        try
            theme(fig, 'light');
        catch
            % not supported for this figure: keep it as it is
        end
    end

    % Hide the interactive axes toolbar (R2018b+), otherwise some releases
    % warn "Exported image displays axes toolbar". Purely cosmetic.
    ax = findall(fig, 'Type', 'axes');
    for i = 1:numel(ax)
        try
            ax(i).Toolbar.Visible = 'off';
        catch
            % older releases: no Toolbar property, nothing to do
        end
    end

    try
        exportgraphics(fig, file, 'Resolution', 200);
    catch
        saveas(fig, file);
    end
end
