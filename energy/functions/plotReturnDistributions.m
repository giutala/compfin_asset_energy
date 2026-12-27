function [figDens, figLogDens, figQQ] = plotReturnDistributions(R, iFocus, labels, stats, namePrefix)
%PLOTRETURNDISTRIBUTIONS Empirical density, log-density and QQ-plot against the fitted normal.
%
%   [figDens, figLogDens, figQQ] = plotReturnDistributions(R, iFocus, labels, stats, namePrefix)
%
%   G&S (Sec. 2, Fig. 4) compare the empirical density of the log-returns
%   with the fitted normal. For each selected series: (i) histogram against
%   the normal density with the same mean and standard deviation; (ii) the
%   same on a log scale, where the fat tails are visible; (iii) QQ-plot of
%   the standardised returns against the standard normal quantiles (normal
%   quantiles from erfcinv: no toolbox needed).
%
%   Inputs : R [n x p] returns (NaN allowed); iFocus indices of the (at most
%            6) series to plot; labels names; stats table of
%            descriptiveStats (columns Skew and ExKurt, used in the titles);
%            namePrefix prefix of the window names
%   Outputs: the three figure handles (2 x 3 panels each)

    figDens    = figure('Name', [namePrefix ' densities'],     'Position', [100 100 1100 600]);
    figLogDens = figure('Name', [namePrefix ' log-densities'], 'Position', [120 120 1100 600]);
    figQQ      = figure('Name', [namePrefix ' QQ plots'],      'Position', [140 140 1100 600]);
    for k = 1:numel(iFocus)
        j  = iFocus(k);
        x  = R(~isnan(R(:, j)), j);
        m  = mean(x); s = std(x);
        xg = linspace(m - 6 * s, m + 6 * s, 400);
        npdf = exp(-0.5 * ((xg - m) / s).^2) / (s * sqrt(2 * pi));     % fitted normal

        figure(figDens); subplot(2, 3, k);
        histogram(x, 120, 'Normalization', 'pdf', 'EdgeColor', 'none'); hold on;
        plot(xg, npdf, 'r', 'LineWidth', 1.5);
        xlim([m - 6 * s, m + 6 * s]); grid on;
        title(sprintf('%s: skew %.2f, exc.kurt %.1f', labels{j}, stats.Skew(j), stats.ExKurt(j)));

        figure(figLogDens); subplot(2, 3, k);
        [cnt, edges] = histcounts(x, 120, 'Normalization', 'pdf');
        ctr = (edges(1:end-1) + edges(2:end)) / 2;
        semilogy(ctr(cnt > 0), cnt(cnt > 0), 'b.'); hold on;
        semilogy(xg, npdf, 'r', 'LineWidth', 1.5);
        ylim([1e-3 max(cnt) * 2]); grid on;
        title(sprintf('%s: log-density vs normal', labels{j}));

        figure(figQQ); subplot(2, 3, k);
        n  = numel(x);
        zs = sort((x - m) / s);                      % standardised sample quantiles
        zq = -sqrt(2) * erfcinv(2 * (((1:n)' - 0.5) / n));   % standard normal quantiles
        plot(zq, zs, 'b.'); hold on;
        plot([-5 5], [-5 5], 'r--'); axis([-5 5 -10 10]); grid on;
        xlabel('normal quantiles'); ylabel('sample quantiles');
        title(sprintf('QQ-plot %s', labels{j}));
    end
end
