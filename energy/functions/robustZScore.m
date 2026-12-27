function [Z, nValid, nFallback] = robustZScore(R, window, minObs)
%ROBUSTZSCORE Local robust z-score of returns (moving median / moving MAD).
%
%   [Z, nValid, nFallback] = robustZScore(R, window, minObs)
%
%   For every return R(t,j) we compute
%
%       Z(t,j) = ( R(t,j) - median_w(R(:,j)) ) / ( 1.4826 * MAD_w(R(:,j)) )
%
%   where median_w and MAD_w are the median and the median absolute deviation
%   computed on a CENTRED moving window of 'window' trading days around t.
%
%   Why a LOCAL and ROBUST scale
%   ----------------------------
%   * Local: power volatility changes enormously over time (roughly 20-50%
%     per year before 2021, up to about 90% during the 2021-2023 energy
%     crisis, see the regime table of Step 1). A single
%     global standard deviation would label as "outliers" the normal days of
%     the crisis and would not see errors in calm periods. A moving window
%     measures each return against the volatility of ITS OWN period.
%   * Robust: median and MAD are not influenced by the outliers we are looking
%     for (the standard deviation is). 1.4826*MAD is a consistent estimator
%     of the standard deviation under normality, so Z is comparable with a
%     standard normal score.
%
%   Inputs
%       R       [nObs x nC] returns (NaN allowed)
%       window  odd integer, length of the centred window in trading days
%       minObs  minimum number of valid returns in the window to compute Z
%
%   Outputs
%       Z       [nObs x nC] robust z-scores (NaN where not computable)
%       nValid  [nObs x nC] number of valid returns in each window
%       nFallback number of returns whose score used the non-zero fallback

    % Moving median and moving MAD along the time dimension, ignoring NaN.
    med  = movmedian(R, window, 1, 'omitnan');
    madR = movmad(R,    window, 1, 'omitnan');

    % Number of non-missing returns inside each window.
    nValid = movsum(double(~isnan(R)), window, 1);

    % Robust volatility.
    sigmaRob = 1.4826 * madR;

    % Fallback for windows dominated by ZERO returns. If more than half of the
    % returns in the window are exactly 0 (stale or carried-forward prices),
    % the MAD is 0 and the scale is undefined: without a fallback the score
    % would be NaN and a genuine extreme move in that window (e.g. the -67%
    % catch-up of a stale French quarter on 01-Sep-2022) could never be
    % flagged. Zero returns carry no information on the size of price moves,
    % so in those windows centre and scale are re-estimated on the NON-zero
    % returns only. In Step 1 this affects a single cell and changes nothing;
    % it matters for the monthly forwards of Step 2, built with filled prices.
    tiny  = 1e-10;
    noScale = ~(sigmaRob > tiny);                 % zero (or NaN) scale
    Rnz = R;
    Rnz(R == 0) = NaN;                            % drop zero returns
    medNZ = movmedian(Rnz, window, 1, 'omitnan');
    sigNZ = 1.4826 * movmad(Rnz, window, 1, 'omitnan');
    useFb = noScale & (sigNZ > tiny);
    med(useFb)      = medNZ(useFb);
    sigmaRob(useFb) = sigNZ(useFb);
    nFallback = sum(useFb(:) & ~isnan(R(:)));

    % Still no scale (e.g. all returns zero): score not computable.
    sigmaRob(~(sigmaRob > tiny)) = NaN;

    % Robust z-score; not computed where the window is too empty.
    Z = (R - med) ./ sigmaRob;
    Z(nValid < minObs) = NaN;
end
