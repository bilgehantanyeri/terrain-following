function Q = launch_d_query(E, ka_pull, ka_push, cap, consistent, refine, R)
% LAUNCH_D_QUERY  Decide d from the cache for a given pair of curvature ceilings.
%
%  The geometric curves built by launch_d_exact (kpull/kpush/clr, all
%  independent of speed) are compared against the supplied ceilings. This way
%  the v0 test, the corner test and the braking target speed bisection all read
%  the SAME cache; a new spline is only built when the selected edge is refined.
%
%  Inputs:
%    E               : cache returned by launch_d_exact
%    ka_pull/ka_push : curvature ceilings at this speed (the 1.05 measurement
%                      margin is applied inside)
%    cap             : upper cap on d (min(d_hi, d_climb)); Inf for no cap
%    consistent      : true -> the edge being sought is the SUP (large d),
%                      false -> the INF (small d)
%    refine          : true -> refine the selected edge to about 0.5 m with
%                      real measurements (false: cache read only, which is what
%                      the speed bisection needs)
%    R (optional)    : reachable speed band context. If non-empty, the ceiling
%                      is computed FOR EACH d SAMPLE from the speed reachable
%                      over the distance travelled up to the peak curvature
%                      (launch_d_reach_ceil), instead of using fixed ceilings.
%                      The fixed 1.05 band is the zero-distance special case of
%                      this. For the required fields see launch_d_reach_ceil.
%
%  Output Q:
%    feasible : whether any d works with these ceilings (cache plus refinement)
%    d        : the selected d, if feasible; CONFIRMED BY A FINAL MEASUREMENT
%    dL, dR   : edge estimates of the feasible interval (the regime side is
%               the refined one)
%    min_ratio: constraint ratio at the best point (diagnostic; <=1 means
%               feasible)
%
%  Exactness note: verdicts are issued on the cache samples, and the cache
%  CONTAINS the golden section refinements of the curvature troughs, so a
%  "no d exists" decision rests on the true minimum of the curve. A narrow
%  terrain-induced feasible island (thinner than the grid spacing) can be
%  missed, but that error is only ever in the conservative direction, and every
%  selected d is confirmed by a final measurement, so an unsafe selection is
%  impossible.

    if nargin < 7, R = []; end
    m = E.marg;
    Q = struct('feasible', false, 'd', NaN, 'dL', NaN, 'dR', NaN, 'min_ratio', Inf);
    if isempty(E.d), return; end
    sel = E.d <= min(cap, E.d_hi);
    if ~any(sel), return; end

    if isempty(R)
        ratio = max(E.kpull/(ka_pull/m), E.kpush/(ka_push/m));
    else
        % POINT BY POINT test on the binned envelope: the peak curvature in
        % each distance bin is compared against the ceiling of the speed
        % reachable up to that bin. The bin ceiling is the tighter of the two
        % edge ceilings, which is safe regardless of the regime.
        NB = size(E.kbp, 1);
        ratio = zeros(1, numel(E.d));
        for i = 1:numel(E.d)
            edges = linspace(0, E.s_end(i), NB+1);
            [kpL, knL] = launch_d_reach_ceil(R, edges(1:NB));
            [kpR, knR] = launch_d_reach_ceil(R, edges(2:NB+1));
            kp_b = min(kpL, kpR);  kn_b = min(knL, knR);
            ratio(i) = max([E.kbp(:,i).' ./ (kp_b/m), E.kbn(:,i).' ./ (kn_b/m)]);
        end
    end
    Q.min_ratio = min(ratio(sel));
    ok = sel & (ratio <= 1) & (E.clr >= 0);
    if ~any(ok), return; end

    Q.feasible = true;
    io = find(ok);
    Q.dL = E.d(io(1));  Q.dR = E.d(io(end));
    if consistent, ip = io(end); else, ip = io(1); end
    Q.d = E.d(ip);
    if ~refine, return; end

    % --- refine the regime side edge with real measurements ---
    % a = known feasible, b = known infeasible (or the cap/floor boundary)
    a = E.d(ip);
    if consistent
        nb = find(~ok & E.d > a & sel, 1, 'first');
        if isempty(nb), b = min(cap, E.d_hi); else, b = E.d(nb); end
    else
        nb = find(~ok & E.d < a, 1, 'last');
        if isempty(nb), b = E.d_floor; else, b = E.d(nb); end
    end
    if abs(b - a) > 0.5
        % if the boundary point itself is feasible, jump straight to it
        if isempty(nb)
            if local_ok(b, E, ka_pull, ka_push, R), a = b; b = a; end
        end
        while abs(b - a) > 0.5
            mid = 0.5*(a + b);
            if local_ok(mid, E, ka_pull, ka_push, R), a = mid; else, b = mid; end
        end
    end
    Q.d = a;                                   % the final a is always a MEASURED feasible point
    if consistent, Q.dR = a; else, Q.dL = a; end
end

% ---------------------------------------------------------------------
function tf = local_ok(d, E, ka_pull, ka_push, R)
% True if the launch tube at spacing d clears the terrain and stays inside the
% curvature ceilings. With R empty the fixed ceilings ka_pull/ka_push are used;
% otherwise every distance bin of the curvature envelope is checked against the
% reachable-speed ceiling at its own distance.
    if isempty(R)
        [c, kp, kn] = launch_d_eval(d, E);
        tf = (c >= 0) && (kp <= ka_pull/E.marg) && (kn <= ka_push/E.marg);
    else
        [c, ~, ~, kbp, kbn, se] = launch_d_eval(d, E);
        NB = numel(kbp);
        edges = linspace(0, se, NB+1);
        [kpL, knL] = launch_d_reach_ceil(R, edges(1:NB));
        [kpR, knR] = launch_d_reach_ceil(R, edges(2:NB+1));
        kp_b = min(kpL, kpR);  kn_b = min(knL, knR);
        tf = (c >= 0) && all(kbp ./ (kp_b/E.marg) <= 1) && all(kbn ./ (kn_b/E.marg) <= 1);
    end
end
