function fig = plotACFGrid(acf, band, iFocus, labels, titlePrefix, figName)
%PLOTACFGRID Stem plots of the ACF of selected series with the 95% band (style of G&S Fig. 3).
%
%   fig = plotACFGrid(acf, band, iFocus, labels, titlePrefix, figName)
%
%   Inputs : acf [maxLag x p] and band [p x 1] from acfLjungBox; iFocus
%            indices of the (at most 6) series to plot; labels names of the
%            series; titlePrefix e.g. 'ACF log-returns'; figName window name
%   Output : fig figure handle (2 x 3 panels)

    maxLag = size(acf, 1);
    fig = figure('Name', figName, 'Position', [100 100 1100 600]);
    for k = 1:numel(iFocus)
        j = iFocus(k);
        subplot(2, 3, k);
        stem(1:maxLag, acf(:, j), 'filled', 'MarkerSize', 3); hold on;
        yline( band(j), 'r--'); yline(-band(j), 'r--');
        ylim([-0.3 1]); grid on; xlabel('Lag (trading days)');
        title(sprintf('%s: %s', titlePrefix, labels{j}));
    end
end
