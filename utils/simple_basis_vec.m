function N = simple_basis_vec(n, k, U, u)
% SIMPLE_BASIS_VEC  Degree-k B-spline basis functions at a single parameter.
%
% Runs the Cox-de Boor recursion from degree 0 up to degree k.
%
% Inputs:
%   n : index of the last control point (there are n+1 control points)
%   k : spline degree (4 for the quartic basis used here)
%   U : knot vector, non-decreasing and clamped at both ends
%   u : parameter value in [0, 1]
%
% Output:
%   N : (n+1) x 1 column of basis function values at u
m = length(U) - 1; num_cp = n + 1;
N_temp = zeros(m, 1);
if u == 1
    span = find(U < 1, 1, 'last');
else
    span = find(U <= u, 1, 'last');
end
N_temp(span) = 1;
for p = 1:k
    N_new = zeros(num_cp, 1);
    for i = 1:num_cp
        if i+p+1 > length(U), continue; end
        d1 = U(i+p)-U(i);
        d2 = U(i+p+1)-U(i+1);
        v1 = 0; v2 = 0;
        if d1~=0, v1 = ((u-U(i))/d1)*N_temp(i); end
        if d2~=0, v2 = ((U(i+p+1)-u)/d2)*N_temp(i+1); end
        N_new(i) = v1 + v2;
    end
    N_temp = N_new;
end
N = N_temp;
end