function contFun = lsmcContinuation(B, basisFun)
%LSMCCONTINUATION Marginal continuation values from the Longstaff-Schwartz regressions.
%
%   contFun = lsmcContinuation(B, basisFun)
%
%   Returns the handle (s, d, n) -> c_n(d, s) = E_d[Delta V_n(d+1)] used by
%   swingDualUpperBound, evaluated with the regression of Step 5 (swingLSMC).
%   Inputs : B        [D x (Nmax+1) x nb] coefficients from swingLSMC
%            basisFun handle s -> regressors [numel(s) x nb]
%   Output : contFun  handle; n is a scalar or one value per row of s

    contFun = @evaluate;

    function c = evaluate(s, d, n)
        A  = basisFun(s(:));
        Bd = reshape(B(d, :, :), size(B, 2), size(B, 3));   % [(Nmax+1) x nb]
        if isscalar(n)
            c = A * Bd(n + 1, :)';
        else
            c = sum(A .* Bd(n(:) + 1, :), 2);
        end
    end
end
