function Nd = simple_basis_deriv_vec(n, k, U, u)
% SIMPLE_BASIS_DERIV_VEC  First derivative with respect to u of the degree-k
% B-spline basis, at a single parameter value. Same conventions as
% simple_basis_vec.
%
% Inputs:
%   n : index of the last control point (there are n+1 control points)
%   k : spline degree
%   U : knot vector, non-decreasing and clamped at both ends
%   u : parameter value in [0, 1]
%
% Output:
%   Nd : (n+1) x 1 column of basis derivative values at u
nU = length(U); num_cp = n + 1;
N_temp = zeros(nU, 1);
if u == 1
    span = find(U < 1, 1, 'last');
else
    span = find(U <= u, 1, 'last');
end
N_temp(span) = 1;
% Cox-de Boor recursion up to degree k-1; indices are generated up to num_cp+1
for p = 1:(k-1)
    N_new = zeros(nU, 1);
    for i = 1:(nU-p-1)
        d1 = U(i+p)-U(i);
        d2 = U(i+p+1)-U(i+1);
        v1 = 0; v2 = 0;
        if d1~=0, v1 = ((u-U(i))/d1)*N_temp(i); end
        if d2~=0, v2 = ((U(i+p+1)-u)/d2)*N_temp(i+1); end
        N_new(i) = v1 + v2;
    end
    N_temp = N_new;
end
% derivative recursion: N'_{i,k} = k*( N_{i,k-1}/(U_{i+k}-U_i) - N_{i+1,k-1}/(U_{i+k+1}-U_{i+1}) )
Nd = zeros(num_cp, 1);
for i = 1:num_cp
    if i+k+1 > nU, continue; end
    d1 = U(i+k)-U(i);
    d2 = U(i+k+1)-U(i+1);
    t1 = 0; t2 = 0;
    if d1~=0, t1 = N_temp(i)/d1; end
    if d2~=0, t2 = N_temp(i+1)/d2; end
    Nd(i) = k*(t1 - t2);
end
end