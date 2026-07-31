function E = launch_d_exact(base_cx, base_cy, x1, h0, g0, terrain_x, terrain_y, ...
                            h_safe, ka_ref_pull, ka_ref_push, opts)
% LAUNCH_D_EXACT  ONE-OFF exact scan of the d axis (cache construction).
%
%  WHY THIS STRUCTURE: there is no closed form for d (the knot vector changes
%  with d, and y(x;d) is not linear). But the three constraint curves --
%  kpull(d), kpush(d), clr(d) -- are purely GEOMETRIC and do not depend on
%  speed; speed only changes the ceiling they are compared against. So the
%  fastest exact solution is:
%
%    1) measure the curves ONCE (coarse grid, window-limited 400 point
%       evaluation),
%    2) refine the troughs of the curvature curves by golden section search
%       (they are U-shaped: at small d the launch exit stiffens, at large d the
%        P4 turn does, and the maximum of one decreasing and one increasing
%        mechanism has a single trough),
%    3) read every later speed decision (v0 test, corner test, braking target
%       speed bisection) out of this cache almost for free (launch_d_query).
%
%  Because the trough points are added to the cache, a "no d carries this"
%  verdict is issued against the TRUE minimum of the curve, rather than from
%  two end points with an unsampled trough between them.
%
%  Inputs:
%    base_cx/cy       : full control polygon, after the slope filter
%    x1,h0,g0         : P1 and the entry angle
%    terrain_x/y      : terrain profile
%    h_safe           : safety margin
%    ka_ref_pull/push : reference ceilings used for refinement (the corner
%                       ceilings are recommended: being the widest, they make
%                       an "impossible at any speed" verdict definitive)
%    opts (optional)  : n0(21) n_uu(400) d_floor(100) g_iter(10) win('x4')
%                       marg(1.05) clr_win(win)
%
%  Output E: sorted samples (d, kpull, kpush, clr) plus the geometry payload,
%            so that launch_d_eval / launch_d_query can re-measure on demand.

    if nargin < 11, opts = struct(); end
    n0      = local_get(opts, 'n0', 21);
    n_uu    = local_get(opts, 'n_uu', 400);
    d_floor = local_get(opts, 'd_floor', 100);
    g_iter  = local_get(opts, 'g_iter', 10);
    win     = local_get(opts, 'win', 'x4');    % 'x4' entry selection | 'x3' Block D
    marg    = local_get(opts, 'marg', 1.05);   % acceptance margin (Block D uses 1.10)
    clr_win = local_get(opts, 'clr_win', win); % clearance window; can be set
                                               % separately (see launch_d_eval)

    E = struct('base_cx', base_cx, 'base_cy', base_cy, 'x1', x1, 'h0', h0, ...
               'g0', g0, 'tx', terrain_x, 'ty', terrain_y, 'h_safe', h_safe, ...
               'n_uu', n_uu, 'k', 4, 'd_floor', d_floor, 'marg', marg, 'win', win, ...
               'clr_win', clr_win);
    E.d_hi = (base_cx(4) - x1)/2 - 5;      % keeps P3 strictly to the left of P4
    E.d = [];  E.kpull = [];  E.kpush = [];  E.clr = [];
    E.kbp = [];  E.kbn = [];  E.s_end = [];  % distance-binned curvature envelope (8xN)
    if E.d_hi <= d_floor, return; end      % corridor too narrow even for d: empty cache

    % --- 1) coarse grid ---
    dg = linspace(d_floor, E.d_hi, n0);
    for i = 1:n0, E = local_add(E, dg(i)); end

    % --- 2) trough refinement: the two curves, plus a combined ratio curve ---
    E = local_golden(E, 'pull',  0, 0, g_iter);
    E = local_golden(E, 'push',  0, 0, g_iter);
    if ka_ref_pull > 0 && ka_ref_push > 0
        E = local_golden(E, 'ratio', ka_ref_pull, ka_ref_push, g_iter);
    end
end

% ---------------------------------------------------------------------
function E = local_add(E, d)
% Measure d and insert it into the cache, keeping the samples sorted. Samples
% closer than 5 cm to an existing one are skipped. Returns the updated cache E.
    if ~isempty(E.d) && min(abs(E.d - d)) < 0.05, return; end
    [c, kp, kn, kbp, kbn, se] = launch_d_eval(d, E);
    j = find(E.d < d, 1, 'last');  if isempty(j), j = 0; end
    E.d     = [E.d(1:j),     d,   E.d(j+1:end)];
    E.kpull = [E.kpull(1:j), kp,  E.kpull(j+1:end)];
    E.kpush = [E.kpush(1:j), kn,  E.kpush(j+1:end)];
    E.clr   = [E.clr(1:j),   c,   E.clr(j+1:end)];
    E.kbp   = [E.kbp(:,1:j), kbp(:), E.kbp(:,j+1:end)];
    E.kbn   = [E.kbn(:,1:j), kbn(:), E.kbn(:,j+1:end)];
    E.s_end = [E.s_end(1:j), se,  E.s_end(j+1:end)];
end

% ---------------------------------------------------------------------
function v = local_curve(E, which_curve, kap, kan)
% Return the refinement target curve, read from the CURRENT cache. E is passed
% in explicitly rather than captured in a closure, which would freeze a stale
% copy. which_curve selects the curve: 'pull', 'push', or anything else for the
% combined curve normalised by the reference ceilings kap and kan.
    switch which_curve
        case 'pull', v = E.kpull;
        case 'push', v = E.kpush;
        otherwise,   v = max(E.kpull/kap, E.kpush/kan);
    end
end

function E = local_golden(E, which_curve, kap, kan, g_iter)
% Golden section narrowing between the neighbours of the lowest cached point.
% Every trial point is ADDED to the cache, because the refinement result is
% permanent information. Returns the updated cache E.
    phi = 0.5*(sqrt(5) - 1);
    v = local_curve(E, which_curve, kap, kan);
    [~, im] = min(v);
    lo = E.d(max(im-1, 1));  hi = E.d(min(im+1, numel(E.d)));
    if hi - lo < 1.0, return; end
    a = lo;  b = hi;
    x1g = b - phi*(b - a);  x2g = a + phi*(b - a);
    E = local_add(E, x1g);  E = local_add(E, x2g);
    for it = 1:g_iter
        f1 = local_at(E, which_curve, kap, kan, x1g);
        f2 = local_at(E, which_curve, kap, kan, x2g);
        if f1 <= f2
            b = x2g;  x2g = x1g;  x1g = b - phi*(b - a);  E = local_add(E, x1g);
        else
            a = x1g;  x1g = x2g;  x2g = a + phi*(b - a);  E = local_add(E, x2g);
        end
        if b - a < 0.5, break; end
    end
end

function f = local_at(E, which_curve, kap, kan, d)
% Value of the target curve at the cached sample nearest to d.
    v = local_curve(E, which_curve, kap, kan);
    [~, i] = min(abs(E.d - d));
    f = v(i);
end

function v = local_get(s, f, dflt)
% Return field f of struct s if it exists and is non-empty, otherwise dflt.
    if isfield(s, f) && ~isempty(s.(f)), v = s.(f); else, v = dflt; end
end
