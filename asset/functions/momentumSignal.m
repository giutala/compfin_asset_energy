function [S, raw, mom] = momentumSignal(pSkip, pStart, assetVol, cap)
%MOMENTUMSIGNAL Risk-adjusted, cross-sectionally relative momentum score.
%
%   [S, raw, mom] = momentumSignal(pSkip, pStart, assetVol, cap)
%
%       mom_i = pSkip_i / pStart_i - 1          (e.g. return from t-12m to t-1m)
%       m_i   = mom_i / sigma_i                 (per unit of risk)
%       S_i   = clip( m_i - mean_j m_j, -cap, cap )
%
%   Dividing by volatility makes trends comparable across assets; removing
%   the cross-sectional mean keeps only the relative information, the only
%   one a fully invested long-only portfolio can use; winsorising limits the
%   effect of extreme months.
%
%   Inputs : pSkip, pStart [1 x N] prices at the end and start of the
%            momentum window; assetVol [N x 1]; cap winsorisation bound (2)
%   Outputs: S [N x 1] score; raw [N x 1] score before winsorising;
%            mom [1 x N] raw momentum return

    mom = pSkip ./ pStart - 1;
    m = mom' ./ assetVol;
    raw = m - mean(m);
    S = min(max(raw, -cap), cap);
end
