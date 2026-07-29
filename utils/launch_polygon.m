function [cp_x, cp_y, n_peaks_avail, A] = launch_polygon(terrain_x, terrain_y, limits, init, n_drop)
% LAUNCH_POLYGON  Build the control polygon (phases 1-3 plus the node slope
%  filter).
%
%  This is the same code as phases 1-3 of decoupled_optimizer, the only
%  difference being that it is now re-callable. That is needed because the
%  braking/acceleration pre-segment SHIFTS THE START (x0p, h0p), which changes
%  both the peak set and P4; the feasibility of a target speed has to be
%  measured on the new geometry that speed WOULD CREATE, not on the old one.
%
%  Inputs:
%    terrain_x, terrain_y : terrain profile (m)
%    limits               : limit struct (v_max, h_safe, gamma_max, gamma_min)
%    init                 : initial state with fields x, y, gamma_rad, v0
%    n_drop               : number of leading terrain peaks to discard before
%                           building the mid section
%
%  Outputs:
%    cp_x, cp_y     : control polygon coordinates (m)
%    n_peaks_avail  : number of terrain peaks that survived the filters
%    A              : intermediate values for diagnostic figures -- p1, p2, p3,
%                     pn, pn_m1, dist_exit, sub_x, sub_y, pks, locs, mid_x,
%                     mid_y, cp_y_raw

    g = 9.81;
    dist_launch = max(100, init.v0 * 0.8);
    p1 = [init.x, init.y];
    p2 = [p1(1) + dist_launch * 1.50, p1(2) + (dist_launch * 1.50) * tan(init.gamma_rad)];
    p3 = [p1(1) + dist_launch * 3.00, p1(2) + (dist_launch * 3.00) * tan(init.gamma_rad)];

    R_exit = limits.v_max^2 / (g * 4);
    dist_exit = max(750, R_exit * 0.55);
    start_scan = p3(1) + 100;
    end_scan   = terrain_x(end) - dist_exit - 100;
    mask  = (terrain_x > start_scan) & (terrain_x < end_scan);
    sub_x = terrain_x(mask);
    sub_y = terrain_y(mask);
    min_dist_bw_peaks = max(400, limits.v_max * 1.5);
    idx_dist = ceil(min_dist_bw_peaks / (terrain_x(2)-terrain_x(1)));
    if numel(sub_y) < 3
        pks = []; locs = [];
    else
        [pks, locs] = findpeaks(sub_y, 'MinPeakDistance', idx_dist, 'MinPeakProminence', 25);
    end

    mid_x = sub_x(locs);
    mid_y = pks + limits.h_safe * 1.5;
    min_start_run = min_dist_bw_peaks;
    keep  = (mid_x - p3(1)) > min_start_run;
    mid_x = mid_x(keep);
    mid_y = mid_y(keep);
    if n_drop > 0 && numel(mid_x) > n_drop
        mid_x = mid_x(n_drop+1:end);
        mid_y = mid_y(n_drop+1:end);
    end
    n_peaks_avail = numel(mid_x);
    if isempty(mid_x)
        mid_x = p3(1) + min_start_run;
        mid_y = p3(2) + min_start_run*tan(init.gamma_rad) + limits.h_safe*1.0;
        n_peaks_avail = 0;
    end

    pn = [terrain_x(end), terrain_y(end) + limits.h_safe + 100];
    pn_m1_x = pn(1) - dist_exit;
    h_at_m1 = interp1(terrain_x, terrain_y, pn_m1_x, 'linear', 'extrap');
    pn_m1_y = max(pn(2), h_at_m1 + limits.h_safe * 1.5);
    pn_m1 = [pn_m1_x, pn_m1_y];

    cp_x = [p1(1), p2(1), p3(1), mid_x, pn_m1(1), pn(1)];
    cp_y = [p1(2), p2(2), p3(2), mid_y, pn_m1(2), pn(2)];
    cp_y_raw = cp_y;
    % Slope pre-conditioning: a CURVE-TARGETED minimal lift, rather than the
    % chord-band filter (enforce_node_angle_limits). Bounding the chord band is
    % sufficient for the curve but not necessary, since it also lifts nodes
    % where the curve never violates anything. This version measures the spline
    % slope itself and pushes only the dominant-derivative node of a violating
    % station, by just enough to bring the slope EXACTLY to the limit. It is
    % the same operator as the slope stage inside the safety loop, applied once
    % here, before the entry feasibility measurement.
    cp_y = local_min_slope_lift(cp_x, cp_y, limits.gamma_max, limits.gamma_min);

    if nargout >= 4
        A = struct('p1',p1,'p2',p2,'p3',p3,'pn',pn,'pn_m1',pn_m1,'dist_exit',dist_exit, ...
                   'sub_x',sub_x,'sub_y',sub_y,'pks',pks,'locs',locs, ...
                   'mid_x',mid_x,'mid_y',mid_y,'cp_y_raw',cp_y_raw);
    end
end

% ---------------------------------------------------------------------
function cp_y = local_min_slope_lift(cp_x, cp_y, gmax, gmin)
% Curve-targeted minimal slope lift (upward only, nodes 4 and beyond).
%  On each pass the spline slope is measured with a chord-length knot vector
%  and the analytic derivative basis. At a station above gamma_max the free
%  node with the most negative N' is selected, at a station below gamma_min the
%  one with the most positive N', and the minimal shift that brings the slope
%  exactly to the limit at that station is applied. Shifts accumulate across
%  stations by taking the maximum, and are clipped per pass at dy_max, which
%  prevents a numerical blow-up at stations with a small |N'| (the same cap as
%  the stage inside the safety loop). This repeats until convergence; since
%  nodes only move upward, clearance is never degraded.
%
%  cp_x, cp_y : control polygon; gmax, gmin: climb and dive limits (rad).
%  Returns the adjusted cp_y.
    k = 4;  n_cp = numel(cp_x);
    if n_cp < k + 2, return; end
    tol = deg2rad(0.05);
    tgx = tan(gmax);  tgn = tan(gmin);
    dymax = mean(diff(cp_x)) * tan(gmax) * 0.25;   % per-pass cap
    uu = linspace(0, 1, 400)';
    for it = 1:300
        dists = sqrt(diff(cp_x).^2 + diff(cp_y).^2);
        tc = [0, cumsum(dists)/sum(dists)];
        n_ik = n_cp - 1 - k;
        ik = zeros(1, n_ik);
        for j = 1:n_ik, ik(j) = mean(tc(j+1:j+k)); end
        U = [zeros(1, k+1), ik, ones(1, k+1)];
        Np = simple_basis_deriv_mat(n_cp-1, k, U, uu);
        Sxu = Np * cp_x';  Syu = Np * cp_y';
        sl = atan2(Syu, Sxu);
        dy = zeros(1, n_cp);
        vc = find(sl > gmax + tol);
        if ~isempty(vc)
            Npc = Np(vc, 4:n_cp);  Npc(Npc >= -1e-6) = Inf;
            [Npm, ci] = min(Npc, [], 2);
            has = isfinite(Npm);
            if any(has)
                d1 = (tgx * Sxu(vc(has)) - Syu(vc(has))) ./ Npm(has);
                dy = max(dy, accumarray(ci(has) + 3, max(0, min(d1, dymax)), [n_cp, 1], @max)');
            end
        end
        vd = find(sl < gmin - tol);
        if ~isempty(vd)
            Npd = Np(vd, 4:n_cp);  Npd(Npd <= 1e-6) = -Inf;
            [Npm2, ci2] = max(Npd, [], 2);
            has2 = isfinite(Npm2);
            if any(has2)
                d2 = (tgn * Sxu(vd(has2)) - Syu(vd(has2))) ./ Npm2(has2);
                dy = max(dy, accumarray(ci2(has2) + 3, max(0, min(d2, dymax)), [n_cp, 1], @max)');
            end
        end
        if all(dy <= 1e-9), break; end
        cp_y = cp_y + dy;
    end
end
