function contFun = dpContinuation(grid, F, Q)
%DPCONTINUATION Marginal continuation values from the DP value function.
%
%   contFun = dpContinuation(grid, F, Q)
%
%   Returns the handle (s, d, n) -> c_n(d, s) = C_n(d, x) - C_{n-1}(d, x),
%   x = ln(s/F), used by swingDualUpperBound: the marginal continuation
%   value of the n-th right after day d from the DP of swingDP (second
%   output), by linear interpolation on its grid. With this function the
%   policy of the dual bound is the DP policy (exercise when
%   Z_d + C_{n-1} >= C_n) and the martingale is that of the DP value
%   function, i.e. close to the optimal pair of Meinshausen-Hambly (eq. 8).
%   Inputs : grid  struct from swingDP: x [G x 1], C [G x (Nmax+1) x D]
%            F     forward of the delivery month
%            Q     volume per exercise (swingDP prices one unit)
%   Output : contFun  handle; n is a scalar or one value per row of s

    dC = Q * diff(grid.C, 1, 2);             % [G x Nmax x D], column n = c_n
    x  = grid.x;
    contFun = @evaluate;

    function c = evaluate(s, d, n)
        xs = log(s(:) / F);
        if isscalar(n)
            c = interp1(x, dC(:, n, d), xs, 'linear', 'extrap');
        else
            cAll = interp1(x, dC(:, :, d), xs, 'linear', 'extrap');   % [numel(s) x Nmax]
            c = cAll(sub2ind(size(cAll), (1:numel(xs))', n(:)));
        end
    end
end
