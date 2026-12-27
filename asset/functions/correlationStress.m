function [SigmaStress, CorrStress] = correlationStress(C, assetVol, alpha)
%CORRELATIONSTRESS Covariance with every correlation moved towards one.
%
%   [SigmaStress, CorrStress] = correlationStress(C, assetVol, alpha)
%
%       C_stress     = (1 - alpha) C + alpha 11'
%       Sigma_stress = D C_stress D,     D = diag(sigma_1, ..., sigma_N)
%
%   As a convex combination of two correlation matrices, C_stress is a
%   valid (positive semidefinite, unit-diagonal) correlation matrix; the
%   individual volatilities are preserved, so only the dependence changes.
%   The function stops if either property fails numerically.
%
%   Inputs : C [N x N] correlation matrix; assetVol [N x 1]; alpha in [0, 1]
%   Outputs: SigmaStress [N x N]; CorrStress [N x N]

    N = size(C, 1);
    CorrStress = (1 - alpha) * C + alpha * ones(N);
    CorrStress = (CorrStress + CorrStress') / 2;
    CorrStress(1:N+1:end) = 1;
    Dvol = diag(assetVol);
    SigmaStress = Dvol * CorrStress * Dvol;
    SigmaStress = (SigmaStress + SigmaStress') / 2;

    if min(eig(CorrStress)) < -1e-8
        error('correlationStress:notPSD', 'The stressed correlation matrix is not positive semidefinite.');
    end
    if max(abs(sqrt(diag(SigmaStress)) - assetVol(:))) > 1e-10
        error('correlationStress:volChanged', 'The stress changed the individual asset volatilities.');
    end
end
