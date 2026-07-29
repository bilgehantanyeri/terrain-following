function T = thrust_lookup(p, mq, hq)
% THRUST_LOOKUP  Bilinear interpolation of the engine thrust grid.
%
% Equivalent to interp2(M_axis, h_m_axis, T_N_grid, mq, hq, 'linear', 0).
% The thrust grid is constant for a whole run, so the griddedInterpolant is
% built once and kept in a PERSISTENT variable; it is rebuilt only when the
% grid signature changes. This removes the per-call interpolant construction
% and argument parsing that interp2 would repeat on every station of every
% FBGA loop.
%  - ndgrid convention: axes {M, h}, values T_N_grid.' (the transpose of the
%    meshgrid layout that interp2 expects)
%  - 'none' extrapolation returns NaN outside the grid; those NaNs are set to
%    zero to reproduce the zero fill of interp2.
%
% Inputs:
%   p  : parameter struct holding p.thrust.M_axis, p.thrust.h_m_axis and
%        p.thrust.T_N_grid
%   mq : query Mach number(s)
%   hq : query altitude(s) [m]
%
% Output:
%   T  : interpolated thrust [N], same size as the query
    persistent F sig
    s = [p.thrust.M_axis(1), p.thrust.M_axis(end), ...
         p.thrust.h_m_axis(1), p.thrust.h_m_axis(end), ...
         numel(p.thrust.T_N_grid), p.thrust.T_N_grid(1), p.thrust.T_N_grid(end)];
    if isempty(F) || ~isequal(sig, s)
        F = griddedInterpolant({p.thrust.M_axis, p.thrust.h_m_axis}, ...
                               p.thrust.T_N_grid.', 'linear', 'none');
        sig = s;
    end
    T = F(mq, hq);
    T(isnan(T)) = 0;
end
