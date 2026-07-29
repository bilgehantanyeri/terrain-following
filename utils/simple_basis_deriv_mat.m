function Nd = simple_basis_deriv_mat(n, k, U, uu)
% SIMPLE_BASIS_DERIV_MAT  Vectorised form of simple_basis_deriv_vec over many
% parameters.
%
% Same degree-(k-1) recursion and same derivative formula, run for all u values
% at once. Every (u,i) pair goes through the same arithmetic in the same order
% as the scalar routine, so the result is bit-identical to calling
% simple_basis_deriv_vec point by point.
%
% Inputs:
%   n  : index of the last control point (there are n+1 control points)
%   k  : spline degree
%   U  : knot vector, non-decreasing and clamped at both ends
%   uu : vector of nU parameter values in [0, 1]
%
% Output:
%   Nd : nU x (n+1) matrix; row j equals simple_basis_deriv_vec(n,k,U,uu(j))'
    U = U(:).';
    u = uu(:);
    nU  = numel(u);
    nUk = numel(U);  num_cp = n + 1;

    span = sum(U <= u, 2);
    isone = (u == 1);
    if any(isone), span(isone) = sum(U < 1); end

    N_temp = zeros(nU, nUk);
    N_temp(sub2ind([nU, nUk], (1:nU).', span)) = 1;

    for p = 1:(k-1)
        N_new = zeros(nU, nUk);
        for i = 1:(nUk-p-1)
            d1 = U(i+p) - U(i);
            d2 = U(i+p+1) - U(i+1);
            v1 = zeros(nU, 1);  v2 = zeros(nU, 1);
            if d1 ~= 0, v1 = ((u - U(i)) / d1) .* N_temp(:, i);   end
            if d2 ~= 0, v2 = ((U(i+p+1) - u) / d2) .* N_temp(:, i+1); end
            N_new(:, i) = v1 + v2;
        end
        N_temp = N_new;
    end

    Nd = zeros(nU, num_cp);
    for i = 1:num_cp
        if i+k+1 > nUk, continue; end
        d1 = U(i+k) - U(i);
        d2 = U(i+k+1) - U(i+1);
        t1 = zeros(nU, 1);  t2 = zeros(nU, 1);
        if d1 ~= 0, t1 = N_temp(:, i)   / d1; end
        if d2 ~= 0, t2 = N_temp(:, i+1) / d2; end
        Nd(:, i) = k * (t1 - t2);
    end
end
