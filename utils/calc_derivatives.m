function [dx, gam, kap, ddy_dx2, special_val] = calc_derivatives(sx, sy)
% CALC_DERIVATIVES  Arc length step, flight path angle and curvature of a
% sampled planar path. This is the single source of truth for these three
% quantities.
%
% Differentiation is with respect to the sample index (unit spacing) and is
% done by the local helper locgrad, which reproduces gradient() on the interior
% points. The shared numerator (num) and squared speed (s2) are formed once and
% reused; ddy_dx2 and special_val are only computed when the caller asks for
% them, so the common [~, gam, kap] call skips those two divisions.
%
% Inputs:
%   sx, sy : sampled path coordinates [m]
%
% Outputs:
%   dx          : arc length increment per sample, sqrt(sx_s^2 + sy_s^2) [m]
%   gam         : flight path angle, atan2(sy_s, sx_s) [rad]
%   kap         : signed curvature [1/m]
%   ddy_dx2     : second derivative of y with respect to x (optional)
%   special_val : the same numerator divided by s2 instead of s2^1.5, i.e.
%                 curvature times speed (optional)
dx_ds  = locgrad(sx);
dy_ds  = locgrad(sy);
ddx_ds = locgrad(dx_ds);
ddy_ds = locgrad(dy_ds);
num = dx_ds .* ddy_ds - dy_ds .* ddx_ds;         % numerator shared by kap and special_val
s2  = dx_ds.^2 + dy_ds.^2;                        % squared speed (shared by kap, special_val, dx)
gam = atan2(dy_ds, dx_ds);
kap = num ./ (s2.^(1.5) + 1e-9);
dx  = sqrt(s2);
if nargout >= 4
    ddy_dx2 = ddy_ds ./ ddx_ds;
end
if nargout >= 5
    special_val = num ./ (s2 + 1e-9);
end
end

function g = locgrad(f)
% Unit-spacing gradient of the vector f.
% Interior points use the central difference and match gradient(f) exactly.
% The end points use a second order one-sided stencil,
%   g(1) = (-3f1 + 4f2 - f3)/2,   g(n) = (3fn - 4f(n-1) + f(n-2))/2,
% so that quantities obtained by differentiating twice (curvature, and hence
% Nz) stay consistent with the interior at the first and last stations. A first
% order end formula biases those stations noticeably.
% Returns g, the same size as f.
g = f;
n = numel(f);
if n > 2
    g(1) = (-3*f(1) + 4*f(2) - f(3)) / 2;
    g(n) = ( 3*f(n) - 4*f(n-1) + f(n-2)) / 2;
    g(2:n-1) = (f(3:n) - f(1:n-2)) / 2;
else
    g(1) = f(2) - f(1);
    g(n) = f(n) - f(n-1);
end
end
