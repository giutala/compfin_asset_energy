function [z, w] = gaussHermiteStd(n)
%GAUSSHERMITESTD Gauss-Hermite nodes and weights for expectations under N(0,1).
%
%   [z, w] = gaussHermiteStd(n)
%
%   E[f(Z)] ~ sum_q w(q) f(z(q)) for Z ~ N(0,1), exact for polynomials of
%   degree up to 2n-1. Nodes and weights come from the Golub-Welsch
%   algorithm: the nodes of the physicists' Hermite rule are the eigenvalues
%   of the symmetric tridiagonal Jacobi matrix with off-diagonal sqrt(i/2),
%   and the weights are sqrt(pi) times the squared first components of the
%   eigenvectors. The change of variable z = sqrt(2) x maps the rule to the
%   standard normal density.
%
%   Input  : n number of nodes
%   Outputs: z [n x 1] nodes (sorted), w [n x 1] weights (sum to 1)

    i = (1:n-1)';
    J = diag(sqrt(i / 2), 1) + diag(sqrt(i / 2), -1);
    [V, L] = eig(J);
    [x, ord] = sort(diag(L));
    z = sqrt(2) * x;
    w = V(1, ord)'.^2;                       % sqrt(pi) * v1^2 / sqrt(pi)
end
