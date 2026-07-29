function N = simple_basis_mat(n, k, U, uu)
% SIMPLE_BASIS_MAT  Vectorised form of simple_basis_vec over many parameters.
%
% The Cox-de Boor recursion is run for all u values at once. Every (u,i) pair
% goes through the same subtract / divide / multiply / add sequence as the
% scalar routine, so the result is bit-identical to calling simple_basis_vec
% point by point. The span is only an integer index, so no floating point
% arithmetic is involved in locating it.
%
% Inputs:
%   n  : index of the last control point (there are n+1 control points)
%   k  : spline degree
%   U  : knot vector, non-decreasing and clamped at both ends
%   uu : vector of nU parameter values in [0, 1]
%
% Output:
%   N  : nU x (n+1) matrix; row j equals simple_basis_vec(n,k,U,uu(j))'
    U = U(:).';                         % row
    u = uu(:);                          % column (nU x 1)
    nU = numel(u);
    m = numel(U) - 1;  num_cp = n + 1;

    % --- span(j) = find(U<=u,1,'last') (for u==1, find(U<1,1,'last')) ---
    % U is non-decreasing, so this equals sum(U<=u): the index the scalar
    % version picks.
    span = sum(U <= u, 2);              % nU x 1
    isone = (u == 1);
    if any(isone), span(isone) = sum(U < 1); end

    N_temp = zeros(nU, m);
    N_temp(sub2ind([nU, m], (1:nU).', span)) = 1;

    % The branches below apply the Cox-de Boor blend only over the knot spans
    % that are non-degenerate: both terms when d1 and d2 are non-zero,
    % otherwise the surviving term alone, because the other one is identically
    % zero and adding it would change nothing.
    mU = numel(U);
    for p = 1:k
        N_new = zeros(nU, num_cp);
        for i = 1:num_cp
            if i+p+1 > mU, continue; end
            d1 = U(i+p) - U(i);
            d2 = U(i+p+1) - U(i+1);
            if d1 ~= 0
                if d2 ~= 0
                    N_new(:, i) = ((u - U(i)) / d1) .* N_temp(:, i) ...
                                + ((U(i+p+1) - u) / d2) .* N_temp(:, i+1);
                else
                    N_new(:, i) = ((u - U(i)) / d1) .* N_temp(:, i);
                end
            elseif d2 ~= 0
                N_new(:, i) = ((U(i+p+1) - u) / d2) .* N_temp(:, i+1);
            end
        end
        N_temp = N_new;
    end
    N = N_temp;                          % nU x num_cp
end
