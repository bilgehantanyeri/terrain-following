function [clr, kpull, kpush, kbp, kbn, s_end] = launch_d_eval(d, E)
% LAUNCH_D_EVAL  EXACT measurement of the constraints for one candidate d.
%
%  Places P2/P3 according to d, builds the chord-length knot vector and
%  evaluates the ACTUAL B-spline over the entry window only:
%
%    clr   = min( Sy - terrain - h_safe )  over the window            [m]
%    kpull = max( kappa )                  (pull-up direction)      [1/m]
%    kpush = max( -kappa )                 (push-over direction)    [1/m]
%
%  SPEED DOES NOT ENTER HERE: these three quantities are purely geometric.
%  Speed only moves the ceiling line, and that comparison is made in
%  launch_d_query.
%
%  Three shortcuts keep the evaluation cheap without changing the result:
%   - Window. Sampling is restricted to [0, U(8)]. On a clamped spline the
%     curve for u in [U(i), U(i+1)) is a blend of P(i-k)..P(i) only, so for
%     u >= U(8) we are guaranteed Sx >= cx(4) = x4.
%   - Truncation. By the same locality, only the basis functions of control
%     points 1..8 are non-zero for u <= U(8); the recursion chain of N_8
%     reaches at most knot U(13) and column 12 at level 0. The basis is
%     therefore built on a truncated 12 control point problem, artificially
%     clamped at U(13) with k repeats: columns 1..8 go through exactly the
%     same operations with the same knot values, and columns 9 and above are
%     identically zero over this window, so the Sx/Sy sums are unchanged. The
%     added clamp also closes simple_basis_mat's access to column i+1 through
%     its d2 = 0 guard, since that routine expects a right-clamped knot vector.
%   - Terrain query. On a uniformly spaced grid the index is computed in O(1)
%     and the per-call setup cost of interp1 (building a griddedInterpolant in
%     MATLAB, the ppval path in Octave) is avoided; the formula is the same
%     first order interpolation. A non-uniform grid falls back to interp1.
%
%  MEASUREMENT WINDOW (E.win):
%    'x4' (default) : [x1, x4] -- entry selection; the P4 turn is also d's
%                     responsibility
%    'x3'           : [x1, x3] -- Block D, which runs after the safety loop.
%                     There the P3->P4 stretch is governed by the safety loop
%                     rather than by d, so looking at it only burns iterations.
%
%  Inputs:
%    d : candidate launch tube spacing (m)
%    E : evaluation context built by launch_d_exact (base_cx/cy, x1, h0, g0,
%        tx, ty, h_safe, n_uu, k, and optionally win / clr_win)
%
%  Outputs:
%    clr, kpull, kpush : as defined above
%    kbp, kbn, s_end   : distance-binned curvature envelope and the window
%                        length; only produced when requested (see below)

    cx = E.base_cx;  cy = E.base_cy;
    cx(2) = E.x1 + d;    cy(2) = E.h0 + d  *tan(E.g0);
    cx(3) = E.x1 + 2*d;  cy(3) = E.h0 + 2*d*tan(E.g0);
    k = E.k;  n_cp = numel(cx);

    dd = sqrt(diff(cx).^2 + diff(cy).^2);
    tc = [0, cumsum(dd)/sum(dd)];
    n_ik = n_cp - 1 - k;
    ik = zeros(1, n_ik);
    for j = 1:n_ik
        ik(j) = sum(tc(j+1:j+k)) / k;   % same sum and divide as mean(), without the call overhead
    end
    U = [zeros(1,k+1), ik, ones(1,k+1)];

    u_cap = U(min(8, numel(U)));            % guaranteed to cover the entry window
    if u_cap <= 0, u_cap = 1; end
    uu = linspace(0, u_cap, E.n_uu)';

    % for u <= U(8) the basis is identical on the U(13)-clamped truncated problem
    if n_cp > 12
        U_t = [U(1:13), U(13)*ones(1, k)];
        Nm = simple_basis_mat(11, k, U_t, uu);
        Sx = (Nm * cx(1:12)')';  Sy = (Nm * cy(1:12)')';
    else
        Nm = simple_basis_mat(n_cp-1, k, U, uu);
        Sx = (Nm * cx')';  Sy = (Nm * cy')';
    end
    [~, ~, kap] = calc_derivatives(Sx, Sy);

    if isfield(E, 'win') && strcmp(E.win, 'x3')
        W = Sx <= cx(3);
    else
        W = Sx <= cx(4);
    end
    if nnz(W) < 8, W(1:min(8, numel(Sx))) = true; end

    % The clearance window may be SEPARATE from the curvature window. A
    % clearance shortfall between P3 and P4 is the safety loop's business, not
    % d's (CP4 onwards are free and Lemma 1 lifts them in a single step); only
    % the P1->P3 tube is unrepairable, because CP1-3 are frozen. Passing
    % clr_win = 'x3' narrows the entry gate down to the tube; the default is
    % the full window.
    Wc = W;
    if isfield(E, 'clr_win') && strcmp(E.clr_win, 'x3')
        Wc = W & (Sx <= cx(3));
        if nnz(Wc) < 8, Wc(1:min(8, numel(Sx))) = true; end
    end

    terr  = local_terr_interp(E.tx, E.ty, Sx(Wc));  % O(1) index on a uniform grid
    clr   = min(Sy(Wc) - terr - E.h_safe);
    kpull = max(kap(W));
    kpush = max(-kap(W));

    % DISTANCE-BINNED upper envelope of the curvature, produced on request.
    % The reachable speed band moves the ceiling with distance, so a single
    % peak value is not enough: below-peak curvature early in the turn can
    % violate its own narrower (less braked) ceiling. The window is split into
    % 8 distance bins and the maximum of kappa is stored per bin; the query
    % then compares each bin against the ceiling at its own distance, which
    % converges to a point by point test as the bins shrink. This does not
    % affect the kpull/kpush/clr computation; it is extra output only.
    if nargout > 3
        NB = 8;
        cg = max(cos(E.g0), 0.2);
        sW = (Sx(W) - E.x1) / cg;              % distance along the path (straight line approximation)
        kW = kap(W);
        s_end = max(sW(end), 1);
        kbp = zeros(1, NB);  kbn = zeros(1, NB);
        ib = min(NB, max(1, ceil(sW / (s_end/NB))));
        for j = 1:NB
            mj = (ib == j);
            if any(mj)
                kbp(j) = max(kW(mj));
                kbn(j) = max(-kW(mj));
            end
        end
    end
end

% ---------------------------------------------------------------------
function yq = local_terr_interp(tx, ty, xq)
% Equivalent to interp1(..., 'linear', 'extrap'), with O(1) indexing when the
% grid is uniform. The formula is exactly the same first order interpolation,
% y1 + (xq-x1)*(y2-y1)/dx; a non-uniform grid falls back to interp1.
% tx, ty are the terrain grid, xq the query positions; returns yq at xq.
    dxs = diff(tx);
    du  = dxs(1);
    if all(abs(dxs - du) <= 1e-9 * abs(du))
        i = floor((xq - tx(1)) / du) + 1;
        i = min(max(i, 1), numel(tx) - 1);
        yq = ty(i) + (xq - tx(i)) .* ((ty(i+1) - ty(i)) ./ (tx(i+1) - tx(i)));
    else
        yq = interp1(tx, ty, xq, 'linear', 'extrap');
    end
end
