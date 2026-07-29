function [FinalPath, Profile, CP] = decoupled_optimizer(terrain_x, terrain_y, limits, initial_state, params)
% DECOUPLED_OPTIMIZER  Minimum-time terrain following trajectory, no solver.
%
%   [FinalPath, Profile, CP] = DECOUPLED_OPTIMIZER(terrain_x, terrain_y, ...
%                                    limits, initial_state, params)
%
%   Runs both stages of the method. Stage 1 builds a quartic B-spline altitude
%   profile from the launch state, the prominent terrain peaks and an exit tube,
%   then repairs it with a rule-based cycle that resolves terrain collisions,
%   curvature (load factor) violations and flight path angle violations using
%   upward-only control point shifts. Stage 2 calls FBGA to fit the time-optimal
%   airspeed, throttle and speed brake schedule onto that fixed geometry.
%
%   INPUTS
%     terrain_x       1xN double. Horizontal stations, strictly increasing (m).
%     terrain_y       1xN double. Terrain elevation at each station (m).
%
%     limits          struct. Angles in RADIANS.
%       .v_stall        stall speed (m/s)
%       .v_max          maximum operating speed (m/s)
%       .V_ne           never-exceed speed (m/s)
%       .Mach_limit     Mach limit (-)
%       .n_work_max     working load factor, positive (g)
%       .n_work_min     working load factor, negative (g)
%       .nz_max         structural load factor, positive (g)
%       .nz_min         structural load factor, negative (g)
%       .CL_max_pos     maximum lift coefficient, pull-up (-)
%       .CL_max_neg     maximum lift coefficient, push-over (-), negative
%       .gamma_max      steepest climb angle (rad)
%       .gamma_min      steepest dive angle (rad), negative
%       .h_safe         terrain clearance to hold (m)
%       .h_ceiling      altitude ceiling (m). OPTIONAL, defaults to 15000.
%       .v_corner       derived here as v_stall*sqrt(n_work_max); do not set.
%
%     initial_state   struct. The launch condition.
%       .v0             initial true airspeed (m/s)
%       .gamma_rad      initial flight path angle (rad)
%       .alpha0         initial angle of attack (rad), read by FBGA
%       .x, .y          launch position (m). Required: utils/launch_polygon.m
%                       anchors the launch tube on it.
%       The fields .d_override, .d_retry_stage, .drop_first_peaks and
%       .brake_prepend_depth are set by this function on its own recursive
%       retries. A caller must NOT set them: their absence is what marks a
%       call as top level.
%
%     params          struct. Aircraft and engine model.
%       .m              mass (kg)
%       .s_ref          reference wing area (m^2)
%       .CD_brake       speed brake drag increment (-)
%       .thrust         maximum thrust grid over Mach and altitude, read
%                       through utils/thrust_lookup.m
%
%   OUTPUTS  (all empty [] when the instance is infeasible, see below)
%     FinalPath       struct.
%       .x, .y          1xM spline stations and altitudes (m)
%
%     Profile         struct. All fields 1xM, aligned with FinalPath.
%       .V_final        flown airspeed (m/s)
%       .V_fwd          forward pass, full thrust (m/s)
%       .V_bwd          backward pass, idle thrust with speed brake (m/s)
%       .V_limit        per-station velocity limit curve (m/s)
%       .V_realized     airspeed with actuator lag applied (m/s)
%       .Nz             normal load factor (g)
%       .throttle_setting   throttle command, 0 to 1
%       .speed_brake        speed brake command, 0 to 1
%       .angle_of_attack    angle of attack (rad)
%       .max_slope_ratio    scalar. Worst flight path angle utilisation.
%
%     CP              2xK control polygon, [x; y] (m). Row 1 is horizontal.
%
%   FEASIBILITY
%     Infeasibility is never raised as an error. The function issues a MATLAB
%     warning carrying an INFEASIBLE_* identifier and returns [] for all three
%     outputs, so a caller must test for an empty return and read lastwarn:
%
%       INFEASIBLE_GEOMETRY        no admissible geometry over this terrain
%       INFEASIBLE_TRAJECTORY      repair cycle could not satisfy all limits
%       INFEASIBLE_KINEMATIC       a node passed the kinematic ceiling
%       INFEASIBLE_CLIMB_ENVELOPE  terrain unreachable at gamma_max
%       INFEASIBLE_ENTRY_SPEED     entry speed unflyable for any spacing
%       INFEASIBLE_IC_ENERGY       raised by fbga.m, entry speed too high
%
%     monte_carlo_main.m classifies outcomes by matching on these tokens, so
%     they must not be renamed.
%
%   GLOBALS
%     TF_REACH   1 selects the launch tube spacing against the reachable speed
%                band (the scheme described in the paper). Every entry script
%                sets it. Unset falls back to a fixed v0 +/- 5% band.
%     TF_DEBUG   diagnostic figures, see the switch below. Off by default.
%
%   See also FBGA, MONTE_CARLO_MAIN.

    try, set(groot, 'defaultTextInterpreter', 'latex'); catch, end
    try, set(groot, 'defaultAxesTickLabelInterpreter', 'latex'); catch, end
    try, set(groot, 'defaultLegendInterpreter', 'latex'); catch, end
    limits.v_corner = limits.v_stall * sqrt(limits.n_work_max);
    if ~isfield(limits, 'h_ceiling')
        limits.h_ceiling = 15000; % safety ceiling used when the caller does not supply one
    end

    % ---- Diagnostics switch, set from outside:  global TF_DEBUG ----
    %   [] / 0 : off (Monte Carlo runs are unaffected)
    %   1      : a "why" figure on every warning
    %   2      : + a "what was done" figure at every stage (top-level call only)
    %   3      : + stage figures at every recursion level (many figures)
    %
    %   Example:  global TF_DEBUG; TF_DEBUG = 2;
    %
    %   Alternative if a leading "clear" wipes the global:  setenv('TF_DEBUG','2')
    %   If both are empty the diagnostics are off; the global takes precedence.
    global TF_DEBUG                                       %#ok<GVMIS>
    lvl = 0;
    if ~isempty(TF_DEBUG)
        lvl = TF_DEBUG;
    else
        ev = getenv('TF_DEBUG');
        if ~isempty(ev), lvl = str2double(ev); end
    end
    if ~isscalar(lvl) || ~isfinite(lvl), lvl = 0; end
    dbg  = lvl >= 1;
    is_top = ~isfield(initial_state,'d_override') && ~isfield(initial_state,'d_retry_stage') && ...
             ~isfield(initial_state,'drop_first_peaks') && ~isfield(initial_state,'brake_prepend_depth');
    dbgs = (lvl >= 3) || (lvl >= 2 && is_top);
    % One-line banner naming the file that is actually being executed.
    if dbg && is_top
        fprintf('[DBG] TF_DEBUG=%g | running file: %s.m\n', lvl, mfilename('fullpath'));
    end
    % Recurse through this file's own name, so the retry / braking ladders always
    % re-enter this file even if it is copied under a different name.
    SELF = str2func(mfilename);
    % mfilename is resolved at run time, and the resolution can go wrong: when
    % the planner is invoked from inside evalc (as monte_carlo_main.m does) it
    % has been seen to return the CALLING SCRIPT's name. SELF then points at a
    % script and every retry dies with "Execution of script <name> as a function
    % is not supported" -- which looks like a planner crash but is a name
    % resolution bug. Verify the handle is a callable function; if it is not,
    % fall back to this file explicitly.
    try
        nargin(func2str(SELF));
    catch
        SELF = @decoupled_optimizer;
    end
    D = struct('terrain_x', terrain_x, 'terrain_y', terrain_y, 'limits', limits);

    a = tic;
    %% 1-3) POLYGON SETUP (launch tube + peaks + exit tube + slope filter)
    %  The construction itself lives in utils/launch_polygon.m. Because a braking or
    %  accelerating pre-segment shifts the start point, target-speed selection has to
    %  rerun this setup with the new initial condition (see local_vt_ok_newgeom).
    g = 9.81;
    n_drop = 0;
    if isfield(initial_state, 'drop_first_peaks'), n_drop = initial_state.drop_first_peaks; end
    [cp_x, cp_y, n_peaks_avail, A_poly] = launch_polygon(terrain_x, terrain_y, limits, initial_state, n_drop);
    p1 = A_poly.p1;  p2 = A_poly.p2;  p3 = A_poly.p3;
    k  = 4;

    if dbgs
        local_stage_fig('1-launch-tube', D, struct('p1',p1,'p2',p2,'p3',p3,'gamma0',initial_state.gamma_rad));
        local_stage_fig('2-peak-selection', D, struct('sub_x',A_poly.sub_x,'sub_y',A_poly.sub_y,'pks',A_poly.pks, ...
            'locs',A_poly.locs,'mid_x',A_poly.mid_x,'mid_y',A_poly.mid_y,'p3',p3, ...
            'n_drop',n_drop,'n_peaks_avail',n_peaks_avail));
        local_stage_fig('3-exit-tube', D, struct('pn',A_poly.pn,'pn_m1',A_poly.pn_m1,'dist_exit',A_poly.dist_exit));
    end
    D.cp_x = cp_x;  D.cp_y = cp_y;
    if dbgs
        n_cp0 = numel(cp_x);
        uu0 = linspace(0, 1, 1000)';
        d0 = sqrt(diff(cp_x).^2 + diff(cp_y).^2);
        t0 = [0, cumsum(d0)/sum(d0)];
        ik0 = zeros(1, n_cp0 - 1 - k);
        for j = 1:(n_cp0 - 1 - k), ik0(j) = mean(t0(j+1 : j+k)); end
        U0 = [zeros(1, k+1), ik0, ones(1, k+1)];
        Nm0 = simple_basis_mat(n_cp0-1, k, U0, uu0);
        local_stage_fig('4-slope-filter', D, struct('cp_y_raw',A_poly.cp_y_raw,'cp_y_sf',cp_y, ...
            'Sx',(Nm0*cp_x')','Sy',(Nm0*cp_y')'));
    end

    %% 1.5) LAUNCH TUBE OPTIMIZATION -- EXACT SELECTION OF d
    %  The single degree of freedom is d (the launch tube spacing). Both extremes
    %  hurt:
    %    - small d : the curve bends too sharply at the launch exit
    %    - large d : P3 moves close to P4 and the turn stiffens
    %  Maximum curvature over the entry window traces a U in d; the feasible set is
    %  the part of that trough below the ceiling, and the terrain clearance margin
    %  can carve into it further. There is no closed form, because the knot vector
    %  itself depends on d.
    %  Direction: dy_hata = offset of P4 from the gamma0 line (>0 pull, <0 push);
    %  it does not depend on d.
    %  Regime: if the directions agree take the large end of the set (sup F),
    %  otherwise the small end (inf F).
    %  The curvature ceiling is evaluated over a speed-margin band
    %  ([v0/1.05, v0*1.05]) using both n_work and CL_max.
    gamma0 = initial_state.gamma_rad;
    x1 = p1(1);  h0 = p1(2);
    x4 = cp_x(4);  y4_raw = cp_y(4);            % raw P4 (before any softening raise)
    toplam_mesafe = x4 - x1;

    % --- (a) Direction: vertical offset of P4 from the gamma0 line ---
    y_teorik = h0 + toplam_mesafe * tan(gamma0);
    dy_hata  = y4_raw - y_teorik;               % >0: P4 above the line (pull) | <0: below (push)

    % --- (b) Direction-dependent curvature ceiling (speed-margined, n_work + CL_max) ---
    %  Speed margin: the ceiling is evaluated not at the single point v0 but at the
    %  worst end of the band [v0/1.05, v0*1.05]. On the pull side the CL (stall)
    %  ceiling tightens at low speed, which guarantees V_min <= v0/1.05 at the
    %  selected curvature; the structural (n_work) ceiling and the push ceiling
    %  tighten at high speed (v0*1.05) instead.
    T_atm = 288.15 - 0.0065*h0;
    rho_h = 1.225 * (1 - 0.0065*h0/288.15)^5.2558797 * (288.15 / T_atm);
    k_allow = local_k_allow_margined(initial_state.v0, dy_hata, gamma0, rho_h, params, limits, g);

    % --- (c)+(d) Exact feasible set ---
    %  kpull(d), kpush(d) and clr(d) are purely geometric and speed independent, so
    %  they are swept once (launch_d_exact: coarse grid plus a golden-section refine
    %  of the trough, measured over a bounded window). The v0 test, the corner test
    %  and the braking target-speed search all read that same cache
    %  (launch_d_query), and every selected d is confirmed by a final measurement.
    base_cx = cp_x;  base_cy = cp_y;             % P4..exit are fixed; only P2-P3 depend on d
    kap_v0 = local_k_allow_margined(initial_state.v0, +1, gamma0, rho_h, params, limits, g);
    kan_v0 = local_k_allow_margined(initial_state.v0, -1, gamma0, rho_h, params, limits, g);
    vc_pull = sqrt(2*params.m*g*limits.n_work_max /(rho_h*params.s_ref*limits.CL_max_pos));
    vc_push = sqrt(2*params.m*g*abs(limits.n_work_min)/(rho_h*params.s_ref*abs(limits.CL_max_neg)));
    kap_c = local_k_allow_margined(vc_pull, +1, gamma0, rho_h, params, limits, g);
    kan_c = local_k_allow_margined(vc_push, -1, gamma0, rho_h, params, limits, g);
    % The clearance verdict is restricted to the tube (P1-P3) while the curvature
    % measurement still spans the whole entry window ([x1,x4]). Reason: this gate
    % runs before the repair loop and its verdict is terminal, whereas a clearance
    % gap between P3 and P4 is closed by the repair loop in a single step via
    % Lemma 1 (CP4 and beyond are free). The tube's own gap (CP1-3 are frozen) and
    % terrain that genuinely cannot be cleared are checked separately below by the
    % climb envelope pre-test -> INFEASIBLE_CLIMB_ENVELOPE.
    E_dex = launch_d_exact(base_cx, base_cy, x1, h0, gamma0, terrain_x, terrain_y, ...
                           limits.h_safe, kap_c, kan_c, struct('clr_win','x3'));

    % Upper cap from the climb envelope, applied as a cap on the selection query.
    % If that cap contradicts the feasible set, the curvature guarantee wins: the
    % envelope violation is then caught by the pre-test below, which hands the run
    % over to the retry ladder.
    tg0 = tan(gamma0);  tgm = tan(limits.gamma_max);
    d_climb = Inf;
    if tgm > tg0 + 1e-9
        need = cp_y(4:end) + limits.h_safe - h0 - (cp_x(4:end) - x1)*tgm;
        d_climb = min(-need / (2*(tgm - tg0)));   % need<0 -> positive upper bound
    end
    uyumlu = sign(gamma0)*sign(dy_hata) >= 0;

    % Flag-guarded option: instead of the fixed "v0 +/- 5%" band, evaluate the
    % ceiling with the speed band that is actually reachable by the time the peak
    % curvature is met (the tube is a straight line, so the aircraft can brake or
    % accelerate on the way there). As the distance goes to zero this reduces
    % exactly to the fixed band (launch_d_reach_ceil).
    % Enable with: global TF_REACH; TF_REACH = 1;
    % The context is built by local_reach_ctx and is rebuilt for the candidate speed
    % in the corner gate and in the candidate-speed checks; with the flag off it
    % returns empty and every query falls back to the fixed band.
    R_reach = local_reach_ctx(initial_state.v0, h0, x1, gamma0, rho_h, params, limits, g);

    Q0 = launch_d_query(E_dex, kap_v0, kan_v0, d_climb, uyumlu, true, R_reach);
    if ~Q0.feasible && isfinite(d_climb)
        Q0w = launch_d_query(E_dex, kap_v0, kan_v0, Inf, uyumlu, true, R_reach);
        if Q0w.feasible
            Q0 = Q0w;
            fprintf('[LAUNCH-DEXACT] the envelope cap (d_climb=%.0f) conflicts with the feasible set; curvature takes priority, d=%.0f (the envelope pre-test will decide).\n', ...
                d_climb, Q0.d);
        end
    end

    %% C_low gate: slow entry, and the full-thrust acceleration distance up to P4
    %% is not enough to reach corner speed.
    v_cp = vc_pull;
    slow_gap = false;
    if dy_hata >= 0 && initial_state.v0 < 0.99*v_cp
        vmid = 0.5*(initial_state.v0 + v_cp);
        Tb0  = thrust_lookup(params, vmid/sqrt(1.4*287*(288.15-0.0065*h0)), min(h0,21336));   % cached lookup (identical to interp2)
        Di0  = (params.m*g*cos(gamma0))^2 /(0.5*rho_h*vmid^2*params.s_ref*local_CLa(vmid/sqrt(1.4*287*(288.15-0.0065*h0))));
        K0   = (Tb0 - Di0)/params.m - g*sin(gamma0);
        aq   = rho_h*params.s_ref*local_CD0(vmid/sqrt(1.4*287*(288.15-0.0065*h0)))/(2*params.m);
        if K0/aq > v_cp^2
            s_acc = (1/(2*aq))*log((K0/aq - initial_state.v0^2)/(K0/aq - v_cp^2));
            slow_gap = s_acc > 0.9*toplam_mesafe;
        else
            slow_gap = true;   %% corner speed is unreachable at this flight path angle
        end
    end
    % If curvature at the narrowest tube (the d floor) already exceeds the v0
    % ceiling while the entry is also slow, an accelerating pre-segment is needed.
    if isempty(E_dex.d)
        ratio_floor = Inf;                       % corridor too narrow even for the smallest d
    else
        ratio_floor = max(E_dex.kpull(1)/(kap_v0/E_dex.marg), E_dex.kpush(1)/(kan_v0/E_dex.marg));
    end
    % No terminal verdict before the repair loop has run. If no speed carries the
    % launch exit, graceful degradation is skipped and the repair loop is entered
    % with the least bad d, because clearance / curvature / slope repair changes
    % exactly this geometry. The final verdict is left to the post-repair ladder:
    % first the d candidates (local_next_retry -> d_override), then peak dropping,
    % and only then INFEASIBLE.
    gate_fallback = false;
    if ~Q0.feasible || (slow_gap && ratio_floor > 1)
        if dy_hata >= 0, v_probe = vc_pull; else, v_probe = vc_push; end
        if ~local_launch_feasible_dex(v_probe, E_dex, gamma0, rho_h, params, limits, g)
            gate_fallback = true;
            fprintf(['[LAUNCH-GATE] no d carries at corner speed (best ratio %.2f); ' ...
                     'the verdict is deferred until after repair (continuing with the least bad d).\n'], Q0.min_ratio);
        end
    end
    if ~gate_fallback && (~Q0.feasible || (slow_gap && ratio_floor > 1))
            % ---- Graceful degradation: braking pre-segment + rebuild ----
            %  The entry speed is too high for this transition. Without going back
            %  to the geometry:
            %  (i)   find the highest entry speed that carries the launch exit
            %        (k_allow, d_max and the exit curvature are recomputed for each
            %        candidate),
            %  (ii)  take the closed-form braking distance from v0 down to that
            %        speed (idle + full speed brake; level braking if the descent is
            %        not possible at that flight path angle),
            %  (iii) verify the climb envelope from the shifted start point,
            %  (iv)  rebuild the same pipeline once more with the shifted IC,
            %  (v)   prepend the braking pre-segment with its analytic speed profile.
            depth = 0;
            if isfield(initial_state,'brake_prepend_depth'), depth = initial_state.brake_prepend_depth; end
            if depth >= 3
                if dbg, local_warn_fig('INFEASIBLE_ENTRY_SPEED (braking depth)', ...
                    'exit curvature still not carriable despite the three-stage braking pre-segment', D, ...
                    struct('depth',depth,'min_oran',Q0.min_ratio,'k_allow',k_allow,'esik',k_allow/1.05, ...
                           'slow_gap',slow_gap,'v_cp',v_cp,'v0',initial_state.v0,'d_hi',E_dex.d_hi)); end
                warning('INFEASIBLE_ENTRY_SPEED: the exit curvature cannot be carried even with a three-stage braking pre-segment.');
                FinalPath = []; Profile = []; CP = []; return;
            end
            %% Floor = local corner speed: k_allow(v) peaks there, so going below it
            %% lowers the ceiling again.
            if dy_hata >= 0
                v_lo = sqrt(2*params.m*g*limits.n_work_max /(rho_h*params.s_ref*limits.CL_max_pos));
            else
                v_lo = sqrt(2*params.m*g*abs(limits.n_work_min)/(rho_h*params.s_ref*abs(limits.CL_max_neg)));
            end
            v_floor = v_lo;   %% local corner floor, kept as the rejection threshold for the fillet fallback below
            accel_mode = slow_gap || (initial_state.v0 < v_lo);
            if ~local_launch_feasible_dex(v_lo, E_dex, gamma0, rho_h, params, limits, g)
                % Defensive only: the same test is already performed above as
                % gate_fallback, and if it fails this branch is not entered at all.
                % The two verdicts below separate the two ways the query can fail:
                % ratio > 1 (speed / curvature), or clearance < 0 for every sampled
                % d (the terrain corridor is closed). In the second case the entry
                % speed is not at fault, so a different warning is issued.
                clr_max = -Inf;
                if ~isempty(E_dex.clr), clr_max = max(E_dex.clr); end
                if isempty(E_dex.d) || clr_max < 0
                    if dbg, local_warn_fig('INFEASIBLE_GEOMETRY (corridor)', ...
                        'no tube spacing clears the terrain by h_safe -> the obstacle is the terrain, not the entry speed', D, ...
                        struct('clr_max',clr_max,'min_oran',Q0.min_ratio,'d_hi',E_dex.d_hi, ...
                               'dy_hata',dy_hata,'v0',initial_state.v0)); end
                    warning('INFEASIBLE_GEOMETRY: no tube spacing in the launch corridor can clear the terrain (best clearance %.1f m); the obstacle is the terrain, not the entry speed.', clr_max);
                    FinalPath = []; Profile = []; CP = []; return;
                end
                if dbg, local_warn_fig('INFEASIBLE_ENTRY_SPEED (corner)', ...
                    'launch exit not carriable even at corner speed -> the transition is unflyable for any planner', D, ...
                    struct('v_corner',v_lo,'v0',initial_state.v0,'accel_mode',accel_mode, ...
                           'min_oran',Q0.min_ratio,'k_allow',k_allow,'esik',k_allow/1.05, ...
                           'd_hi',E_dex.d_hi,'dy_hata',dy_hata,'slow_gap',slow_gap)); end
                warning('INFEASIBLE_ENTRY_SPEED: the launch exit cannot be carried even at corner speed; the transition is unflyable for any planner.');
                FinalPath = []; Profile = []; CP = []; return;
            end
            % ---- Target speed v_t: feasibility is measured on the NEW geometry ----
            %  The pre-segment shifts the start point to (x0p, h0p). With gamma0 > 0
            %  the aircraft climbs while braking (h0p = h0 + s*sin g0); the higher it
            %  ends up, the harder it becomes to descend to P4 (dy_hata more
            %  negative), and the peak set changes as well. Selecting v_t on the OLD
            %  geometry is therefore misleading: it looks like little braking is
            %  enough, the new geometry disagrees, and each stage shaves off only a
            %  sliver of speed until the braking depth is exhausted.
            %  Instead, for each v_t candidate s*(v_t) is obtained in closed form,
            %  the polygon is rebuilt with the shifted IC, and the exact d sweep is
            %  run there.
            %  There is no monotonicity: a lower v loosens the ceiling (good) but
            %  lengthens s*, so more altitude is gained (bad). Hence a scan rather
            %  than a bisection: among the feasible candidates the one needing the
            %  least manoeuvring is selected.
            ctx = struct('terrain_x',terrain_x,'terrain_y',terrain_y,'limits',limits, ...
                         'params',params,'g',g,'x1',x1,'h0',h0,'gamma0',gamma0, ...
                         'v0',initial_state.v0,'accel_mode',accel_mode,'rho_h',rho_h, ...
                         'a_snd0',sqrt(1.4*287*(288.15 - 0.0065*h0)));
            if accel_mode
                v_cands = linspace(min(1.01*initial_state.v0, v_lo), v_lo, 8);   % least acceleration first
            else
                v_cands = linspace(0.98*initial_state.v0, max(v_lo, 0.30*initial_state.v0), 8);  % least braking first
            end
            v_t = NaN;
            for vi = 1:numel(v_cands)
                if local_vt_ok_newgeom(v_cands(vi), ctx)
                    v_t = v_cands(vi);  break;          % first candidate that passes = least manoeuvring
                end
            end
            if isnan(v_t)
                %% No candidate carries the new geometry -> full manoeuvre down to
                %% corner speed as a last resort. The recursion re-checks the new
                %% geometry from scratch; if that is not enough, the braking-depth
                %% and peak-dropping ladders still apply.
                v_t = v_lo;
                if dbg, fprintf('[DBG] v_t scan empty -> full manoeuvre down to corner speed (v_t=%.0f)\n', v_t); end
            end
            a_snd0 = sqrt(1.4*287*(288.15 - 0.0065*h0));
            v_mid  = 0.5*(initial_state.v0 + v_t);
            M_mid  = v_mid/a_snd0;
            %% Candidate flight path angle scan (nose-up, with a C1-continuous fillet):
            %  For candidates with gc != gamma0 the pre-segment is built without a
            %  kink: a curvature ramp from gamma0 to gc (local_kappa_ramp) followed
            %  by a straight line at gc. The ramp peaks at
            %  k_f = 0.85 * k_allow_pull(v0) (bounded by both n_work and CL; flying
            %  at the full ceiling would give Nz = nz_max, while the 0.85 margin
            %  keeps Nz near 3.5 g).
            %  A ramp rather than a constant-curvature arc: kappa starts at zero and
            %  returns to zero, so Nz and alpha do not step and the segment joins the
            %  spline's kappa(0) = 0 start continuously.
            %  In BRAKE mode climbing strengthens the deceleration (gravity helps and
            %  s* shortens); in ACCEL mode the reachability of v_t is verified
            %  separately. The lowest-angle candidate that clears the terrain wins
            %  (minimum deviation from the plan).
            g_cands = [gamma0, linspace(max(gamma0, 0), limits.gamma_max, 10)];
            found_pre = false;
            k_f_base = 0.85 * local_k_allow_margined(initial_state.v0, 1, gamma0, rho_h, params, limits, g);
            for gc = g_cands
                dgam = gc - gamma0;
                if dgam < 1e-9
                    k_f = 0;  s_arc = 0;  R = [];               %% gc = gamma0: no transition needed
                    x_ae = x1;  y_ae = h0;
                else
                    k_f  = k_f_base;                            %% peak curvature of the ramp
                    R    = local_kappa_ramp(gamma0, gc, k_f, x1, h0);
                    s_arc = R.L;  x_ae = R.x(end);  y_ae = R.y(end);
                end
                if accel_mode
                    CD_m  = local_CD0(M_mid);                   %% speed brake retracted
                    a2c   = rho_h*params.s_ref*CD_m/(2*params.m);
                    Tbar  = thrust_lookup(params, M_mid, min(h0,21336));   % cached lookup (identical to interp2)
                    q_m   = 0.5*rho_h*v_mid^2;
                    Dind  = (params.m*g*cos(gc))^2 /(q_m*params.s_ref*local_CLa(M_mid));
                    veq2c = ((Tbar - Dind)/params.m - g*sin(gc))/a2c;
                    if veq2c <= v_t^2, continue; end            %% v_t is unreachable at this angle
                else
                    CD_m  = local_CD0(M_mid) + params.CD_brake;
                    a2c   = rho_h*params.s_ref*CD_m/(2*params.m);
                    Tbar  = 0;
                    veq2c = -g*sin(gc)/a2c;
                    if v_t^2 <= veq2c, continue; end            %% below the descent terminal speed: try a steeper angle
                end
                %% --- Numerical speed integration along the fillet (Dind uses the true arc Nz) ---
                v2 = initial_state.v0^2;  hit_vt = false;
                if s_arc > 0
                    n_int = 40;  ds_i = s_arc/n_int;
                    for ii = 1:n_int
                        s_i   = (ii - 0.5)*ds_i;                %% ramp: gam and kappa vary with s
                        gam_i = interp1(R.s, R.gam, s_i, 'linear', 'extrap');
                        kap_i = interp1(R.s, R.kap, s_i, 'linear', 'extrap');
                        nz_i  = cos(gam_i) + kap_i*v2/g;
                        Dind_i = (nz_i*params.m*g)^2 / (0.5*rho_h*v2*params.s_ref*local_CLa(sqrt(v2)/a_snd0));
                        if accel_mode
                            Ti = Tbar;  CDp = local_CD0(sqrt(v2)/a_snd0);
                        elseif ~hit_vt
                            Ti = 0;     CDp = local_CD0(sqrt(v2)/a_snd0) + params.CD_brake;
                        else
                            Ti = 0;     CDp = local_CD0(sqrt(v2)/a_snd0);   %% v_t reached: speed brake retracted
                        end
                        v2 = max(v2 + (2*(Ti - 0.5*rho_h*v2*params.s_ref*CDp - Dind_i)/params.m ...
                                       - 2*g*sin(gam_i))*ds_i, 1);
                        if ~accel_mode && v2 <= v_t^2, hit_vt = true; end
                    end
                end
                v_ae2 = v2;
                %% --- Straight leg: finish to v_t in closed form (includes the s_c < s_arc fallback) ---
                if accel_mode
                    if v_ae2 >= v_t^2                           %% v_t already exceeded inside the arc: no straight leg needed
                        s_line = 0;  v_end = sqrt(v_ae2);
                    else
                        s_line = (1/(2*a2c))*log((veq2c - v_ae2)/(veq2c - v_t^2));
                        v_end  = v_t;
                    end
                else
                    if hit_vt                                    %% braking already finished inside the arc (s_c < s_arc)
                        s_line = 0;  v_end = sqrt(v_ae2);
                        if v_end < v_floor, continue; end        %% dropped below the corner floor: reject this candidate
                    else
                        s_line = (1/(2*a2c))*log((v_ae2 - veq2c)/(v_t^2 - veq2c));
                        v_end  = v_t;
                    end
                end
                s_c = s_arc + s_line;                           %% total pre-segment arc length
                x0c = x_ae + s_line*cos(gc);
                h0c = y_ae + s_line*sin(gc);
                %% (i) the pre-segment (arc + straight leg) must clear the terrain
                %%     piecewise; a straight-line check at gc is not conservative for
                %%     the arc, because the arc lies below that line
                if s_arc > 0
                    terr_a  = interp1(terrain_x, terrain_y, R.x, 'linear', 'extrap');
                    clr_arc = all(R.y >= terr_a + limits.h_safe);
                else
                    clr_arc = true;
                end
                pre_mask = (terrain_x >= x_ae) & (terrain_x <= x0c);
                clr_pre  = clr_arc && all(y_ae + (terrain_x(pre_mask) - x_ae)*tan(gc) >= ...
                               terrain_y(pre_mask) + limits.h_safe);
                %% (ii) climb envelope from the shifted start point (new end point)
                envp    = h0c + tan(limits.gamma_max)*max(terrain_x - x0c, 0);
                clr_env = all((envp >= terrain_y + limits.h_safe) | (terrain_x < x0c));
                %% (iii) corridor margin + ceiling (including the x advance of the arc)
                ok_len  = x0c <= terrain_x(1) + 0.6*(terrain_x(end) - terrain_x(1));
                if clr_pre && clr_env && ok_len && h0c <= limits.h_ceiling
                    g_br = gc; a2 = a2c; veq2 = veq2c; s_star = s_c;
                    kf_pre = k_f; s_arc_pre = s_arc; x_ae_pre = x_ae; y_ae_pre = y_ae;
                    R_pre = R;                                   %% curvature ramp table
                    v_ae2_pre = v_ae2; v_end_pre = v_end; Tbar_pre = Tbar;
                    x0p = x0c; h0p = h0c; found_pre = true; break;
                end
            end
            if ~found_pre
                if n_peaks_avail >= 2   % pre-segment does not fit before the first peak -> drop it and try the next
                    ir = initial_state; ir.drop_first_peaks = n_drop + 1;
                    [FinalPath, Profile, CP] = SELF(terrain_x, terrain_y, limits, ir, params); return;
                end
                if dbg, local_warn_fig('INFEASIBLE_ENTRY_SPEED (pre-segment does not fit)', ...
                    'no nose-up angle fits the corridor or the envelope', D, ...
                    struct('mode',ternary_mode(accel_mode),'v0',initial_state.v0,'v_t',v_t, ...
                           'v_floor',v_floor,'k_f_base',k_f_base,'aday_sayisi',numel(g_cands), ...
                           'gamma_max_deg',rad2deg(limits.gamma_max))); end
                warning('INFEASIBLE_ENTRY_SPEED (%s): the pre-segment does not fit the corridor/envelope even with the nose raised all the way to gamma_max (v0=%.0f -> v_t=%.0f).', ...
                        ternary_mode(accel_mode), initial_state.v0, v_t);
                FinalPath = []; Profile = []; CP = []; return;
            end
            % Stage 3b diagnostics: the accepted pre-segment (braking / accelerating)
            if dbgs
                if s_arc_pre > 0, arc_x = R_pre.x;  arc_y = R_pre.y;
                else,             arc_x = x1;       arc_y = h0;
                end
                local_stage_fig('3b-pre-segment', D, struct('x1',x1,'h0',h0,'gamma0',gamma0, ...
                    'g_br',g_br,'kf',kf_pre,'s_arc',s_arc_pre,'x_ae',x_ae_pre,'y_ae',y_ae_pre, ...
                    'arc_x',arc_x,'arc_y',arc_y, ...
                    'x0p',x0p,'h0p',h0p,'v0',initial_state.v0,'v_t',v_end_pre,'s_star',s_star, ...
                    'accel',accel_mode));
            end
            init2 = initial_state;
            init2.x = x0p;  init2.y = h0p;  init2.v0 = v_end_pre;  init2.gamma_rad = g_br;
            init2.brake_prepend_depth = depth + 1;
            [FinalPath, Profile, CP] = SELF(terrain_x, terrain_y, limits, init2, params);
            if isempty(FinalPath), return; end
            orow = isrow(FinalPath.x);
            fx = FinalPath.x(:).';  fy = FinalPath.y(:).';
            dxs  = fx(2) - fx(1);
            %% Station spacing: a constant ds chosen so that dx = dxs on the straight
            %  leg. Along the arc dx deviates by the cos(gamma) ratio, about 1%,
            %  which stays inside the dx-jump band; the joint is C1-continuous.
            ds_pre = dxs / cos(g_br);
            npre = max(2, round(s_star/ds_pre));
            sseg = linspace(0, s_star, npre+1);  sseg = sseg(1:end-1);
            on_arc = sseg < s_arc_pre;
            gampre = g_br*ones(1, numel(sseg));
            kappre = zeros(1, numel(sseg));          %% curvature is zero on the straight leg
            xpre = x_ae_pre + (sseg - s_arc_pre)*cos(g_br);
            ypre = y_ae_pre + (sseg - s_arc_pre)*sin(g_br);
            if any(on_arc)
                sa = sseg(on_arc);                   %% stations that lie on the transition ramp
                gampre(on_arc) = interp1(R_pre.s, R_pre.gam, sa, 'linear', 'extrap');
                kappre(on_arc) = interp1(R_pre.s, R_pre.kap, sa, 'linear', 'extrap');
                xpre(on_arc)   = interp1(R_pre.s, R_pre.x,   sa, 'linear', 'extrap');
                ypre(on_arc)   = interp1(R_pre.s, R_pre.y,   sa, 'linear', 'extrap');
            end
            %% Speed: integrated numerically on the arc stations (Dind with the true
            %% Nz), closed form on the straight leg.
            dsl = diff([sseg, s_star]);
            vpre = zeros(1, numel(sseg));
            brkpre = zeros(1, numel(sseg));  thrpre = zeros(1, numel(sseg));
            v2i = initial_state.v0^2;  hit2 = false;
            for ii = 1:numel(sseg)
                if on_arc(ii)
                    vpre(ii)   = sqrt(v2i);
                    thrpre(ii) = double(accel_mode);
                    brkpre(ii) = double(~accel_mode && ~hit2);
                    nz_ii   = cos(gampre(ii)) + kappre(ii)*v2i/g;
                    Dind_ii = (nz_ii*params.m*g)^2 / (0.5*rho_h*v2i*params.s_ref*local_CLa(sqrt(v2i)/a_snd0));
                    if accel_mode
                        Ti = Tbar_pre;  CDp = local_CD0(sqrt(v2i)/a_snd0);
                    elseif ~hit2
                        Ti = 0;         CDp = local_CD0(sqrt(v2i)/a_snd0) + params.CD_brake;
                    else
                        Ti = 0;         CDp = local_CD0(sqrt(v2i)/a_snd0);
                    end
                    v2i = max(v2i + (2*(Ti - 0.5*rho_h*v2i*params.s_ref*CDp - Dind_ii)/params.m ...
                                     - 2*g*sin(gampre(ii)))*dsl(ii), 1);
                    if ~accel_mode && v2i <= v_t^2, hit2 = true; end
                else
                    vpre(ii)   = sqrt(max((v_ae2_pre - veq2)*exp(-2*a2*(sseg(ii) - s_arc_pre)) + veq2, 1));
                    thrpre(ii) = double(accel_mode);
                    brkpre(ii) = double(~accel_mode);
                end
            end
            nzpre = cos(gampre) + kappre.*(vpre.^2/g);   %% ramp: Nz is continuous, not a step
            Nold = numel(fx);  Ns = numel(xpre);
            fx = [xpre, fx];  fy = [ypre, fy];
            if orow, FinalPath.x = fx;  FinalPath.y = fy;
            else,    FinalPath.x = fx.'; FinalPath.y = fy.'; end
            fnp = fieldnames(Profile);
            for ff = 1:numel(fnp)
                val = Profile.(fnp{ff});
                if isvector(val) && numel(val) == Nold && (isnumeric(val) || islogical(val))
                    if islogical(val), pre = false(1, Ns);
                    elseif strcmp(fnp{ff}, 'V_final'), pre = vpre;
                    elseif strcmp(fnp{ff}, 'V_fwd'),   pre = vpre;
                    elseif strcmp(fnp{ff}, 'V_bwd'),   pre = vpre;
                    elseif strcmp(fnp{ff}, 'Nz'),      pre = nzpre;                    %% on the arc Nz = cos(g) + k_f v^2/g
                    elseif strcmp(fnp{ff}, 'throttle_setting'), pre = thrpre;
                    elseif strcmp(fnp{ff}, 'speed_brake'),      pre = brkpre;
                    elseif strcmp(fnp{ff}, 'angle_of_attack')                          %% L = Nz*W (manoeuvre load on the arc)
                        a_pre = sqrt(1.4*287*(288.15 - 0.0065*h0));
                        CLa_p = 2.2371 + 0.34008*(vpre/a_pre) - 0.2615*(vpre/a_pre).^2 + 0.01085*(vpre/a_pre).^3;
                        pre   = (nzpre*params.m*g) ./ (0.5*rho_h*vpre.^2*params.s_ref .* CLa_p);
                    elseif strcmp(fnp{ff}, 'V_limit')
                        pre = min(limits.V_ne, limits.Mach_limit*sqrt(1.4*287*(288.15-0.0065*h0)))*ones(1, Ns);
                    else,                              pre = val(1)*ones(1, Ns);
                    end
                    if iscolumn(val), Profile.(fnp{ff}) = [pre.'; val];
                    else,             Profile.(fnp{ff}) = [pre,   val];
                    end
                end
            end
            if isfield(Profile, 'max_slope_ratio')
                Profile.max_slope_ratio = max(Profile.max_slope_ratio, ...
                    max(abs(tan(gamma0)), abs(tan(g_br)))/tan(limits.gamma_max));
            end
            s_prev = 0;
            if isfield(Profile,'brake_prepend'), s_prev = Profile.brake_prepend.s_star_total; end
            Profile.brake_prepend = struct('s_star', s_star, 's_star_total', s_star + s_prev, ...
                                           's_arc', s_arc_pre, 'k_fillet', kf_pre, 'gamma_in', gamma0, ...
                                           'v0_in', initial_state.v0, 'v_target', v_end_pre, 'gamma_brake', g_br, ...
                                           'mode', ternary_mode(accel_mode));
            fprintf('[PRE-SEGMENT %s] v0=%.0f -> v_out=%.0f m/s | s*=%.0f m (arc %.0f m, k_f=%.2e) | start shifted to x=%.0f m.\n', ...
                    ternary_mode(accel_mode), initial_state.v0, v_end_pre, s_star, s_arc_pre, kf_pre, x0p);
            return;
        end

    % --- (e) Selection: the regime end was picked in Q0 and confirmed by a final measurement ---
    %  Q0.dL/dR are the edges of the feasible set (the regime side refined to about
    %  0.5 m); the d_min/d_max naming is kept for the retry ladder and the logs.
    if gate_fallback
        % The feasible set is empty: rather than issuing a verdict, enter the repair
        % loop with the least bad d. The d_min/d_max range is left deliberately wide
        % so the post-repair retry ladder (d_retry_cands) has candidates to try.
        [d_optimal, d_min, d_max] = local_least_bad_d(E_dex, kap_c, kan_c, d_climb, A_poly);
        fprintf('[LAUNCH-GATE] entering repair with the least bad d=%.0f (range [%.0f, %.0f]).\n', ...
                d_optimal, d_min, d_max);
    else
        d_min = Q0.dL;  d_max = Q0.dR;  d_optimal = Q0.d;
    end
    if isfinite(d_climb) && d_climb < d_max - 1
        fprintf('[LAUNCH-DCLIMB] climb envelope cap active: d=%.0f (set [%.0f, %.0f], d_climb=%.0f)\n', ...
            d_optimal, d_min, d_max, d_climb);
    end
    if isfield(initial_state, 'd_override')          % d imposed by the retry ladder
        d_optimal = min(max(initial_state.d_override, 100), max(d_max, 100));
    end
    % d candidates tried when a run fails. Over rising terrain a larger d means a
    % longer stretch flown at gamma0, which pushes the gamma_max climb envelope
    % down, so the same seed can be infeasible at d = 493 and solvable at d = 100.
    % Small d values are therefore tried first; once the candidates are exhausted
    % the first peak is dropped (retry-drop).
    d_min_eff = max(100, d_min);
    d_retry_cands = [d_min_eff, d_min_eff + 50, 0.5*(d_min_eff + d_max)];

    % --- (f) Final assignment of P2 and P3 (collinear along gamma0, so kappa(0)=0 is preserved) ---
    cp_x(2) = x1 + d_optimal;     cp_y(2) = h0 + d_optimal   * tan(gamma0);
    cp_x(3) = x1 + 2*d_optimal;   cp_y(3) = h0 + 2*d_optimal * tan(gamma0);

    % --- diagnostic output ---
    if uyumlu, dbg_rejim = 'CONSISTENT(supF)'; else, dbg_rejim = 'CONFLICTING(infF)'; end
    if dbg
        dclimb = NaN; if isfinite(d_climb), dclimb = d_climb; end
        D.cp_x = cp_x;  D.cp_y = cp_y;
        % The stage 5 panel draws the actual selection: the cached
        % kpull(d)/kpush(d)/clr(d) curves, both ceilings and the feasible region.
        D.d = struct('d_min',d_min,'d_max',d_max,'d_optimal',d_optimal,'d_climb',dclimb, ...
                     'gamma0',gamma0,'x1',x1,'h0',h0,'dy_hata',dy_hata,'k_allow',k_allow, ...
                     'toplam_mesafe',toplam_mesafe,'rejim',dbg_rejim, ...
                     'k',k,'base_cx',base_cx,'base_cy',base_cy, ...
                     'E',E_dex,'kap',kap_v0,'kan',kan_v0,'marg',E_dex.marg, ...
                     'h_safe',limits.h_safe);
        if dbgs, local_stage_fig('5-d-selection', D, D.d); end
    end

    %% B-SPLINE BASIS MATRIX PRECOMPUTATION
    % uu, k, ik and N_mat are defined here, ahead of the pre-feasibility test below.
    n_cp = length(cp_x);
    uu = linspace(0, 1, 1000)';  
    dists = sqrt(diff(cp_x).^2 + diff(cp_y).^2); 
    L_chord = sum(dists);
    t_chord = [0, cumsum(dists)/L_chord];
    for j = 1:(n_cp - 1 - k)
        ik(j) = mean(t_chord(j+1 : j+k));
    end
    U = [zeros(1, k+1), ik, ones(1, k+1)];
    N_mat   = simple_basis_mat(n_cp-1, k, U, uu);        % vectorised
    N_prime = simple_basis_deriv_mat(n_cp-1, k, U, uu);  % vectorised
    Sx = (N_mat * cp_x')';
    Sx_u_const = N_prime * cp_x';        % d(Sx)/du, constant under vertical shifts
    Sx_figure = Sx;
    Sy_figure = (N_mat * cp_y')';
    % Sample the terrain under the spline once
    Terr_at_Spline = interp1(terrain_x, terrain_y, Sx, 'linear', 'extrap');

    % =====================================================================
    %% GLOBAL PHYSICAL PRE-FEASIBILITY CHECK
    % =====================================================================
    % Pre-check of the tube region (x <= P3): the spline there is locked to the
    % P1-P2-P3 straight line, and the repair loop can only raise indices >= 4, so
    % it cannot fix a terrain violation under the tube (the max(4,.) redirection
    % would merely pile load onto cp4). If the tube does not clear, go straight to
    % the d / peak ladder.
    tmask0 = (terrain_x >= x1) & (terrain_x <= cp_x(3));
    if ~all(h0 + (terrain_x(tmask0) - x1)*tan(gamma0) >= terrain_y(tmask0) + limits.h_safe)
        ir = local_next_retry(initial_state, d_retry_cands, d_optimal, n_peaks_avail, n_drop);
        if ~isempty(ir)
            [FinalPath, Profile, CP] = SELF(terrain_x, terrain_y, limits, ir, params); return;
        end
        if dbg
            tl = h0 + (terrain_x(tmask0) - x1)*tan(gamma0);
            df = terrain_y(tmask0) + limits.h_safe - tl;
            [wd, iw] = max(df);  txw = terrain_x(tmask0);
            local_warn_fig('INFEASIBLE_CLIMB_ENVELOPE (launch tube)', ...
                'the P1-P3 segment does not clear the terrain; the repair loop CANNOT reach this region (CP1-3 frozen)', D, ...
                struct('d_optimal',d_optimal,'d_min',d_min,'d_max',d_max, ...
                       'gamma0_deg',rad2deg(gamma0),'P3_x',cp_x(3),'en_kotu_acik_m',wd, ...
                       'x_worst',txw(iw),'y_worst',tl(iw)));
        end
        warning('INFEASIBLE_CLIMB_ENVELOPE: the launch tube (d=%.0f) cannot maintain terrain clearance.', d_optimal);
        FinalPath = []; Profile = []; CP = [];
        return;
    end
    % Maximum physically reachable climb envelope from P3 onwards
    climb_env = cp_y(3) + (Sx - cp_x(3)) * tan(limits.gamma_max);
    climb_env(Sx <= cp_x(3)) = cp_y(3); % the envelope is not binding before P3
    climb_env = min(climb_env, limits.h_ceiling);
    
    terrain_plus_safe = Terr_at_Spline + limits.h_safe;
    deficit = terrain_plus_safe - climb_env;
    
    if dbg
        D.Sx = Sx;  D.Sy = Sy_figure;  D.climb_env = climb_env;  D.terr_at_spline = Terr_at_Spline;
        D.clearance = Sy_figure - Terr_at_Spline;
        if dbgs, local_stage_fig('6-climb-envelope', D, struct('deficit',deficit)); end
    end
    if any(deficit > 1e-3)
        ir = local_next_retry(initial_state, d_retry_cands, d_optimal, n_peaks_avail, n_drop);
        if ~isempty(ir)
            if dbg, fprintf('[DBG] climb-envelope failed -> retry (d=%.0f, drop=%d)\n', ...
                    local_getf(ir,'d_override',NaN), local_getf(ir,'drop_first_peaks',0)); end
            [FinalPath, Profile, CP] = SELF(terrain_x, terrain_y, limits, ir, params); return;
        end
        if dbg
            [wd, iw] = max(deficit);
            local_warn_fig('INFEASIBLE_CLIMB_ENVELOPE (P3 envelope)', ...
                'terrain not clearable even climbing from P3 at gamma_max; the d ladder is exhausted too', D, ...
                struct('d_optimal',d_optimal,'d_min',d_min,'d_max',d_max,'en_kotu_acik_m',wd, ...
                       'P3_x',cp_x(3),'P3_y',cp_y(3),'gamma_max_deg',rad2deg(limits.gamma_max), ...
                       'h_ceiling',limits.h_ceiling,'x_worst',Sx(iw),'y_worst',climb_env(iw)));
        end
        % Infeasibility is signalled with warning() + empty returns, never error().
        warning('INFEASIBLE_CLIMB_ENVELOPE: The aircraft cannot clear the terrain even by climbing at gamma_max from point P3.');
        FinalPath = []; Profile = []; CP = [];
        return;
    end
    % =====================================================================

    %% 4) REPAIR LOOP: TERRAIN CLEARANCE + CURVATURE SOFTENING + KINEMATIC SLOPE
    %  Structure:
    %   - no continue in the clearance branch, so the elastic band runs every pass
    %   - the elastic band sits outside the if/else, inside the loop, after both
    %     branches
    %   - break only when all three are clean: clearance && curvature && slope
    %   - so if clearance repair breaks the slope, the elastic band fixes it in the
    %     same pass
    Kp = 50;
    C_min = 0.5;
    dx_knot_avg = mean(diff(cp_x));
    dy_max = dx_knot_avg * tan(limits.gamma_max) * 0.25;

    % =====================================================================
    % ANALYTIC TACTICAL CEILING (h_tactical) + ITERATION LIMIT
    %  The ceiling rests on two arguments:
    %   (1) Tactical: on a terrain following mission the aircraft must stay under
    %       the radar horizon, so climbing far above the terrain defeats the
    %       mission (an operational criterion).
    %   (2) Kinematic (provable): the climb limit of the aircraft is gamma_max. If
    %       a control point has to be pushed above this ceiling, the resulting
    %       trajectory slope exceeds gamma_max and is physically unflyable.
    %
    %  h_tactical = max(terrain) + h_safe + the climb reachable from P3 to the exit
    %  at gamma_max.
    % =====================================================================
    climb_reach = (cp_x(end) - cp_x(3)) * tan(limits.gamma_max);  % from P3 to the exit at gamma_max
    h_tactical = max(terrain_y) + limits.h_safe + climb_reach;
    % never exceed the atmospheric ceiling
    h_tactical = min(h_tactical, limits.h_ceiling);

    % Iteration limit: because the ceiling above is enforced (there is a ceiling
    % overshoot check inside the loop), the loop either crosses it and stops with
    % INFEASIBLE_KINEMATIC or converges with all three constraints clean. max_iter
    % is only a finite safety bound.
    H_max_budget = max(1000, (h_tactical - min(cp_y(4:end))) * (n_cp - 3));
    % Cap of 20000: real convergence finishes within a few hundred iterations,
    % while the formula can yield 1e5 or more. The effective cut-off is the
    % zero-movement watchdog below; this cap is the last line of defence.
    max_iter = min(ceil(H_max_budget / C_min), 20000);

    tan_gmax = tan(limits.gamma_max);
    tan_gmin = tan(limits.gamma_min);
 
    is_safe = false;
    launch_fix_count = 0;    % counter of post-repair launch re-optimisations (block D)
    Terr_at_Spline = interp1(terrain_x, terrain_y, Sx, 'linear', 'extrap');

    if dbg   % repair loop traces
        D.h_tactical = h_tactical;
        trc = struct('it',[],'min_cl',[],'max_cpy',[],'n_clear',[],'n_pull',[],'n_pull_lw',[],'n_push',[],'n_slope',[]);
        cpy_trc = [];  cpy_trc_it = [];
    end
 
    % N_prime: numerical derivative basis. This is gradient(.,uu) applied to every
    % column at once, i.e. central differences (f(i+1)-f(i-1))/(uu(i+1)-uu(i-1)) in
    % the interior and one-sided differences at the two ends.
    N_prime = zeros(size(N_mat));
    N_prime(1,:)       = (N_mat(2,:)   - N_mat(1,:))     / (uu(2) - uu(1));
    N_prime(end,:)     = (N_mat(end,:) - N_mat(end-1,:)) / (uu(end) - uu(end-1));
    N_prime(2:end-1,:) = (N_mat(3:end,:) - N_mat(1:end-2,:)) ./ (uu(3:end) - uu(1:end-2));

    for iter = 1:max_iter
        moved_any = false;   % did any CP move this pass? (zero-movement watchdog)
        Sy = (N_mat * cp_y')';
        Clearance = Sy - Terr_at_Spline;
        [min_cl, ~] = min(Clearance);
        clearance_ok = (min_cl >= limits.h_safe);

        if dbg   % curvature has not been measured yet this pass: drop stale data so it cannot leak into a figure
            curv_measured = false;
            if isfield(D,'kappa'), D = rmfield(D, {'kappa','gamma','k_allow_pull','k_allow_push'}); end
        end
 
        % ---------- A) TERRAIN CLEARANCE ----------
        if ~clearance_ok
            viol_idx = find(Clearance < limits.h_safe);
            E_vec = limits.h_safe - Clearance(viol_idx)';
            [N_max_vec, target_cp_idx] = max(N_mat(viol_idx, :), [], 2);
            target_cp_idx = max(4, target_cp_idx);
            N_max_vec = max(1e-4, N_max_vec);
            dy_req = E_vec ./ N_max_vec;
            dy_cp = accumarray(target_cp_idx, dy_req, [n_cp, 1], @max)';
            % Apply C_min only to the points that actually move: points without a
            % violation have dy_cp = 0 and must not pick up C_min. Active points are
            % clamped from below by C_min and from above by dy_max, so every active
            % clearance step is at least C_min and the vertical budget bound holds.
            active_mask = dy_cp > 0;
            dy_cp(active_mask) = max(dy_cp(active_mask), C_min);
            dy_cp(active_mask) = min(dy_cp(active_mask), dy_max);
            cp_y = cp_y + dy_cp;
            moved_any = moved_any || any(dy_cp > 0);
            % No continue: the elastic band below must run this pass as well.
            % Curvature is skipped (measuring it while clearance is violated is
            % meaningless) and curvature_ok stays false so the break cannot fire.
            curvature_ok = false;
        else
            % ---------- B) CURVATURE ----------
            dy_curve = zeros(1, n_cp);
            [~, gamma, kappa] = calc_derivatives(Sx, Sy);
            % --- Altitude-dependent corner speed (each spline station uses its own density) ---
            T0 = 288.15; rho0_sea = 1.225;
            T_s   = T0 - 0.0065 .* Sy;
            rho_s = rho0_sea .* (1 - 0.0065 .* Sy ./ T0).^5.2558797 .* (T0 ./ T_s);
            v_corner_sq  = 2 * params.m * g * limits.n_work_max ./ (rho_s .* params.s_ref .* limits.CL_max_pos);
            k_allow_pull = g * (limits.nz_max - cos(gamma)) ./ v_corner_sq;
            k_allow_push = g * (limits.nz_min - cos(gamma)) ./ v_corner_sq;
            eps = 1e-2;                                   %% eps margin (see the Remark in the paper)
            k_allow_pull = (1-eps) * k_allow_pull;
            k_allow_push = (1-eps) * k_allow_push;
            viol_pull_idx = find(kappa > k_allow_pull);
            % Pull violations inside the launch window (Sx <= P3) cannot be repaired
            % by raising control points: the only freedom there is d and the entry
            % speed. CP1-3 are frozen, so the max(4,.) constraint would redirect the
            % correction onto cp4, and raising cp4 increases the tube exit curvature
            % - positive feedback that ratchets the profile up to the ceiling. These
            % violations are left to block D, where the launch curvature is measured
            % against the v0 ceiling and d is either rebuilt or the run is declared
            % infeasible.
            viol_pull_all = viol_pull_idx;                                        % before filtering, for diagnostics
            viol_pull_idx = viol_pull_idx(Sx(viol_pull_idx) > cp_x(3));
            if dbg, curv_measured = true; end
            viol_push_idx = find(kappa < k_allow_push);
            curvature_ok = isempty(viol_pull_idx) && isempty(viol_push_idx);
    
            if ~curvature_ok
                if ~isempty(viol_pull_idx)
                    k_error_norm = (kappa(viol_pull_idx) - k_allow_pull(viol_pull_idx)) ./ k_allow_pull(viol_pull_idx);
                    C_adapt_pull = min(Kp .* k_error_norm, dy_max) + C_min;
                    [~, cp_target_pull] = max(N_mat(viol_pull_idx, :), [], 2);
                    cp_target_pull = max(4, cp_target_pull);
                    dy_pull_max = accumarray(cp_target_pull, C_adapt_pull, [n_cp, 1], @max)';
                    dy_curve = max(dy_curve, dy_pull_max);
                end
                if ~isempty(viol_push_idx)
                    k_error_norm = (abs(kappa(viol_push_idx)) - abs(k_allow_push(viol_push_idx))) ./ abs(k_allow_push(viol_push_idx));
                    C_adapt_push = min(Kp .* k_error_norm, dy_max) + C_min;
                    [~, cp_target_push] = max(N_mat(viol_push_idx, :), [], 2);
                    % A push (crest) violation is repaired by raising the NEIGHBOURS.
                    % Raising the crest CP itself would sharpen the crest, which is
                    % positive feedback. If the left neighbour falls inside the frozen
                    % region (idx < 4) that side is skipped rather than redirected.
                    push_prev = cp_target_push - 1;
                    keep_prev = push_prev >= 4;
                    push_next = max(4, min(n_cp, cp_target_push + 1));
                    if any(keep_prev)
                        dy_push_prev_max = accumarray(push_prev(keep_prev), C_adapt_push(keep_prev), [n_cp, 1], @max)';
                        dy_curve = max(dy_curve, dy_push_prev_max);
                    end
                    dy_push_next_max = accumarray(push_next, C_adapt_push, [n_cp, 1], @max)';
                    dy_curve = max(dy_curve, dy_push_next_max);
                end
                cp_y = cp_y + dy_curve;
                moved_any = moved_any || any(dy_curve > 0);
            end
        end
 
        % ---------- C) BI-DIRECTIONAL KINEMATIC SLOPE FILTER (ELASTIC BAND) ----------
        % Runs on every pass, including after the clearance branch. It targets the
        % true spline slope rather than the polygon slope and pulls it exactly onto
        % the tan(gamma) limit, never further. It only moves points up, so it cannot
        % break clearance; by the convex hull property the spline slope follows.
        Sy_u = N_prime * cp_y';
        slope_sp = atan2(Sy_u, Sx_u_const);
        dy_slope = zeros(1, n_cp);

        % --- CLIMB (gamma_max): raise the PREVIOUS CP (N' < 0) ---
        % Vectorised over stations: the candidate set is N' < -1e-6 with idx >= 4,
        % min() returns the first index on ties, and the per-CP corrections are
        % accumulated with max().
        vc = find(slope_sp > limits.gamma_max);
        if ~isempty(vc)
            Npc = N_prime(vc, 4:n_cp);
            Npc(Npc >= -1e-6) = Inf;                 % not a candidate -> keep it out of the min
            [Npm, ci] = min(Npc, [], 2);
            has = isfinite(Npm);
            if any(has)
                delta = (tan_gmax * Sx_u_const(vc(has)) - Sy_u(vc(has))) ./ Npm(has);
                upd = accumarray(ci(has) + 3, max(0, min(delta, dy_max)), [n_cp, 1], @max)';
                dy_slope = max(dy_slope, upd);
            end
        end

        % --- DESCENT (gamma_min): raise the NEXT CP (N' > 0) ---
        vd = find(slope_sp < limits.gamma_min);
        if ~isempty(vd)
            Npd = N_prime(vd, 4:n_cp);
            Npd(Npd <= 1e-6) = -Inf;                 % not a candidate -> keep it out of the max
            [Npm2, ci2] = max(Npd, [], 2);
            has2 = isfinite(Npm2);
            if any(has2)
                delta2 = (tan_gmin * Sx_u_const(vd(has2)) - Sy_u(vd(has2))) ./ Npm2(has2);
                upd2 = accumarray(ci2(has2) + 3, max(0, min(delta2, dy_max)), [n_cp, 1], @max)';
                dy_slope = max(dy_slope, upd2);
            end
        end

        cp_y = cp_y + dy_slope;
        % If the elastic band moved a CP, the curvature measurement above is stale,
        % so it must be re-verified on the next pass before a break is allowed.
        % Otherwise a slope raise on the final pass could exit as "safe" while an
        % unmeasured curvature violation is present.
        if any(dy_slope > 0)
            curvature_ok = false;
            moved_any = true;
        end

        % ---------- TACTICAL CEILING CHECK (early exit) ----------
        % Placed after the elastic band: if a control point has crossed h_tactical
        % it had to be pushed to an altitude that cannot be produced within
        % gamma_max, so the trajectory is kinematically infeasible. Stopping here
        % avoids spinning up to max_iter (tens of thousands of iterations) on
        % unsolvable scenarios and lowers the average run time.
        % Note: h_tactical already includes the climb margin, so feasible solutions
        % stay below this ceiling and are not cut off by this check.
        if max(cp_y(4:end)) > h_tactical
            is_safe = false;
            ir = local_next_retry(initial_state, d_retry_cands, d_optimal, n_peaks_avail, n_drop);
            if ~isempty(ir)
                [FinalPath, Profile, CP] = SELF(terrain_x, terrain_y, limits, ir, params); return;
            end
            if dbg
                D.Sx = Sx; D.Sy = Sy; D.cp_x = cp_x; D.cp_y = cp_y; D.clearance = Clearance;
                if curv_measured
                    D.kappa = kappa; D.gamma = gamma;
                    D.k_allow_pull = k_allow_pull; D.k_allow_push = k_allow_push;
                end
                [~, iw] = max(cp_y(4:end));  iw = iw + 3;
                if dbgs, local_stage_fig('7-repair-loop', D, struct('trc',trc,'cpy_trc',cpy_trc,'cpy_trc_it',cpy_trc_it)); end
                local_warn_fig('INFEASIBLE_KINEMATIC', ...
                    'a control point crossed the tactical/kinematic ceiling', D, ...
                    struct('iter',iter,'h_tactical',h_tactical,'max_cp_y',max(cp_y(4:end)), ...
                           'tavani_asan_CP',iw,'d_optimal',d_optimal, ...
                           'x_worst',cp_x(iw),'y_worst',cp_y(iw)), trc);
            end
            warning('INFEASIBLE_KINEMATIC: A control point exceeded the tactical/kinematic ceiling (%.0f m); the trajectory cannot be generated within gamma_max.', h_tactical);
            FinalPath = []; Profile = []; CP = [];
            return;
        end

        % ---------- SLOPE CHECK (for the break test) -- analytic N' ----------
        Sy_u_chk = N_prime * cp_y';
        slope_ok = max(abs(atan2(Sy_u_chk, Sx_u_const))) <= limits.gamma_max + deg2rad(0.05);

        if dbg   % summary of this pass plus the current fields
            D.Sx = Sx;  D.Sy = Sy;  D.cp_x = cp_x;  D.cp_y = cp_y;
            D.clearance = Clearance;  D.slope = slope_sp;
            if curv_measured
                D.kappa = kappa;  D.gamma = gamma;
                D.k_allow_pull = k_allow_pull;  D.k_allow_push = k_allow_push;
                npull   = numel(viol_pull_idx);
                npull_l = numel(viol_pull_all) - numel(viol_pull_idx);
                npush   = numel(viol_push_idx);
            else
                npull = NaN; npull_l = NaN; npush = NaN;   % curvature is not measured in the clearance branch
            end
            trc.it(end+1)        = iter;
            trc.min_cl(end+1)    = min_cl;
            trc.max_cpy(end+1)   = max(cp_y(4:end));
            trc.n_clear(end+1)   = nnz(Clearance < limits.h_safe);
            trc.n_pull(end+1)    = npull;
            trc.n_pull_lw(end+1) = npull_l;
            trc.n_push(end+1)    = npush;
            trc.n_slope(end+1)   = nnz(slope_sp > limits.gamma_max | slope_sp < limits.gamma_min);
            if numel(cpy_trc_it) < 500
                cpy_trc(end+1,:)   = cp_y;   %#ok<AGROW>
                cpy_trc_it(end+1)  = iter;   %#ok<AGROW>
            end
        end

        % ---------- D) LAUNCH EXIT RE-VERIFICATION (after repair) ----------
        % If the repair loop raised P4 (or any CP whose basis support reaches into
        % [x1,x4]), the launch exit curvature can climb above the value accepted
        % during selection. The curvature branch above cannot see this: its ceiling
        % holds at corner speed, whereas over the first metres V ~ v0 < v_corner, so
        % a curvature that passes the corner ceiling can still exceed the CL(v0)
        % ceiling and stall in the FBGA stage. Therefore every all-clean candidate
        % is re-checked against k_allow(v0); on a violation d is re-selected on the
        % current (repaired) polygon and the loop continues with the new geometry.
        % The number of such alternations is capped to prevent oscillation.
        if clearance_ok && curvature_ok && slope_ok
            % Measured only over the tube region [P1, P3] that d controls. The exit
            % curvature between P3 and P4 is governed by the repair loop rather than
            % by d, so including it would burn alternations on violations that d
            % cannot fix. The sign is matched to the current dy_hata direction
            % (pull/push is one-sided).
            dy_hata = cp_y(4) - (h0 + toplam_mesafe*tan(gamma0));
            k_allow = local_k_allow_margined(initial_state.v0, dy_hata, gamma0, rho_h, params, limits, g);
            if isempty(R_reach)
                % fixed-band test: tube region [P1,P3] only, one-sided, constant v0 band
                seg_launch = Sx <= cp_x(3);
                if dy_hata >= 0
                    k_launch = max([kappa(seg_launch), 0]);
                else
                    k_launch = max([-kappa(seg_launch), 0]);
                end
                launch_viol = k_launch > k_allow;
            else
                % Reachable-band test, the final word over the full window: once the
                % repair loop is done, the whole entry window [P1,P4] is verified on
                % both sides against bucketed reachable-speed ceilings. The repair
                % loop only bounds curvature by the corner ceiling, but the P3->P4
                % turn demands a speed near corner, and with a low v0 the aircraft
                % may not reach it before the turn (V_min unreachable -> stall in the
                % FBGA stage, which otherwise slips past the checks because the speed
                % profile is clamped to the V_min floor and only looks like a
                % spurious speed jump). The reachable ceiling catches that here.
                seg = (Sx <= cp_x(4));
                sW = max(0, Sx(seg) - x1) / max(cos(gamma0), 0.2);
                kW = kappa(seg);
                s_endW = max(sW(end), 1);  NBw = 8;
                ibw = min(NBw, max(1, ceil(sW / (s_endW/NBw))));
                kbpw = zeros(1, NBw);  kbnw = zeros(1, NBw);
                for jw = 1:NBw
                    mjw = (ibw == jw);
                    if any(mjw), kbpw(jw) = max([kW(mjw), 0]); kbnw(jw) = max([-kW(mjw), 0]); end
                end
                edw = linspace(0, s_endW, NBw+1);
                [kpLw, knLw] = launch_d_reach_ceil(R_reach, edw(1:NBw));
                [kpRw, knRw] = launch_d_reach_ceil(R_reach, edw(2:NBw+1));
                kpbw = min(kpLw, kpRw);  knbw = min(knLw, knRw);
                launch_viol = any(kbpw > kpbw) || any(kbnw > knbw);
                k_launch = max([kbpw ./ kpbw, kbnw ./ knbw]);   % diagnostic: worst ratio
            end
            if launch_viol
                launch_fix_count = launch_fix_count + 1;
                if launch_fix_count > 3
                    ir = local_next_retry(initial_state, d_retry_cands, d_optimal, n_peaks_avail, n_drop);
                    if ~isempty(ir)
                        [FinalPath, Profile, CP] = SELF(terrain_x, terrain_y, limits, ir, params); return;
                    end
                    if dbg, local_warn_fig('INFEASIBLE_TRAJECTORY (block D alternation)', ...
                        'as the repair loop raises P4 the launch exit curvature exceeds its ceiling; no d reconciles them', D, ...
                        struct('iter',iter,'alternations',launch_fix_count-1,'k_launch',k_launch, ...
                               'k_allow_v0',k_allow,'d_optimal',d_optimal,'v0',initial_state.v0)); end
                    warning('INFEASIBLE_TRAJECTORY: The launch-tube curvature could not be reconciled with the repair loop (kappa=%.3e > ceiling %.3e, %d alternations).', ...
                        k_launch, k_allow, launch_fix_count-1);
                    FinalPath = []; Profile = []; CP = [];
                    return;
                end
                % (1)+(2) Exact re-selection. kappa(d) is not monotone in this
                %  window, so a bisection would rest on a false assumption and the
                %  full sweep is used instead. The entry cache (E_dex) is stale
                %  because the repair loop moved CP4 and beyond, so it is rebuilt on
                %  the current polygon. The window is deliberately [P1,P3]: the
                %  P3->P4 stretch is governed by the repair loop, not by d. The 1.10
                %  acceptance margin covers the operator difference between the
                %  400-point sweep and the 1000-point final measurement.
                kapD = local_k_allow_margined(initial_state.v0, +1, gamma0, rho_h, params, limits, g);
                kanD = local_k_allow_margined(initial_state.v0, -1, gamma0, rho_h, params, limits, g);
                % With the reachable-band flag on, re-selection also uses the full
                % window ('x4') and the reachable ceilings: a shorter d pulls P3 back
                % and spreads the P3->P4 turn, lowering its curvature, so re-selection
                % does have a lever on this violation. If no d carries, the ladder
                % below falls through to dropping a peak (P4 -> P5).
                if isempty(R_reach), winD = 'x3'; else, winD = 'x4'; end
                E_D  = launch_d_exact(cp_x, cp_y, x1, h0, gamma0, terrain_x, terrain_y, ...
                                      limits.h_safe, kapD, kanD, ...
                                      struct('win',winD, 'marg',1.10, 'n0',17, 'g_iter',8));
                QD = launch_d_query(E_D, kapD, kanD, Inf, sign(gamma0)*sign(dy_hata) >= 0, true, R_reach);
                if ~QD.feasible
                    ir = local_next_retry(initial_state, d_retry_cands, d_optimal, n_peaks_avail, n_drop);
                    if ~isempty(ir)
                        [FinalPath, Profile, CP] = SELF(terrain_x, terrain_y, limits, ir, params); return;
                    end
                    if dbg, local_warn_fig('INFEASIBLE_TRAJECTORY (no d carries it)', ...
                        'on the repaired polygon NO d carries the launch curvature (exact sweep)', D, ...
                        struct('iter',iter,'min_oran',QD.min_ratio,'d_hi',E_D.d_hi, ...
                               'k_allow_v0',k_allow,'k_launch',k_launch,'v0',initial_state.v0)); end
                    warning('INFEASIBLE_TRAJECTORY: (post-repair) the exact sweep found no d that carries the launch-tube curvature (best ratio %.2f).', ...
                        QD.min_ratio);
                    FinalPath = []; Profile = []; CP = [];
                    return;
                end
                d_new = QD.d;                    % confirmed by the final measurement
                d_max = QD.dR;                   % kept for the retry ladder and the logs
                % (4) Zero progress: if we came back to the same d, alternating is pointless
                if abs(d_new - d_optimal) < 1.0
                    ir = local_next_retry(initial_state, d_retry_cands, d_optimal, n_peaks_avail, n_drop);
                    if ~isempty(ir)
                        [FinalPath, Profile, CP] = SELF(terrain_x, terrain_y, limits, ir, params); return;
                    end
                    if dbg, local_warn_fig('INFEASIBLE_TRAJECTORY (zero progress)', ...
                        'the re-selected d equals the previous one -> alternating cannot progress', D, ...
                        struct('iter',iter,'d_new',d_new,'d_eski',d_optimal,'kabul_esigi',kapD/1.10, ...
                               'k_allow_v0',k_allow,'k_launch',k_launch)); end
                    warning('INFEASIBLE_TRAJECTORY: (post-repair) launch re-selection makes no progress (d=%.0f m unchanged, kappa=%.3e > ceiling %.3e).', ...
                        d_new, k_launch, k_allow);
                    FinalPath = []; Profile = []; CP = [];
                    return;
                end
                % (5) Fail-fast pre-check of the new tube: the P1-P3 line must clear
                %     the terrain, the climb envelope from the new P3 must clear it
                %     too, and the P3->P4 chord must not exceed gamma_max. The repair
                %     loop can never raise P1-P3, so entering the loop with any of
                %     these broken would only spin until max_iter.
                x3n = x1 + 2*d_new;  y3n = h0 + 2*d_new*tan(gamma0);
                tmask = (terrain_x >= x1) & (terrain_x <= x3n);
                ok_tube = all(h0 + (terrain_x(tmask) - x1)*tan(gamma0) >= ...
                              terrain_y(tmask) + limits.h_safe);
                env2 = min(y3n + max(terrain_x - x3n, 0)*tan(limits.gamma_max), limits.h_ceiling);
                ok_env = all((env2 >= terrain_y + limits.h_safe) | (terrain_x <= x3n));
                ok_chord = (cp_y(4) - y3n) <= (cp_x(4) - x3n)*tan(limits.gamma_max);
                if ~ok_tube || ~ok_env || ~ok_chord
                    ir = local_next_retry(initial_state, d_retry_cands, d_optimal, n_peaks_avail, n_drop);
                    if ~isempty(ir)
                        [FinalPath, Profile, CP] = SELF(terrain_x, terrain_y, limits, ir, params); return;
                    end
                    if dbg, local_warn_fig('INFEASIBLE_CLIMB_ENVELOPE (new tube pre-check)', ...
                        'with the re-selected d the tube fails the terrain / envelope / chord pre-check', D, ...
                        struct('iter',iter,'d_new',d_new,'ok_tube',ok_tube,'ok_env',ok_env, ...
                               'ok_chord',ok_chord,'P3yeni_x',x3n,'P3yeni_y',y3n)); end
                    warning('INFEASIBLE_CLIMB_ENVELOPE: (post-repair) the new launch tube (d=%.0f) fails the terrain/envelope/slope pre-check (tube=%d envelope=%d chord=%d).', ...
                        d_new, ok_tube, ok_env, ok_chord);
                    FinalPath = []; Profile = []; CP = [];
                    return;
                end
                d_optimal = d_new;
                cp_x(2) = x1 + d_optimal;     cp_y(2) = h0 + d_optimal   * tan(gamma0);
                cp_x(3) = x1 + 2*d_optimal;   cp_y(3) = h0 + 2*d_optimal * tan(gamma0);
                fprintf('[LAUNCH-REOPT %d] post-repair launch kappa=%.3e > ceiling %.3e -> rebuilt with d=%.0f m.\n', ...
                    launch_fix_count, k_launch, k_allow, d_optimal);
                if dbgs
                    D.cp_x = cp_x; D.cp_y = cp_y; D.Sx = Sx; D.Sy = (N_mat*cp_y')';
                    local_stage_fig('8-block-D', D, struct('count',launch_fix_count,'k_launch',k_launch, ...
                        'k_allow',k_allow,'d_old',d_new,'d_new',d_optimal));
                end
                % (6) P2/P3 changed -> rebuild the knot vector and the basis matrices
                dists = sqrt(diff(cp_x).^2 + diff(cp_y).^2);
                L_chord = sum(dists);
                t_chord = [0, cumsum(dists)/L_chord];
                for j = 1:(n_cp - 1 - k)
                    ik(j) = mean(t_chord(j+1 : j+k));
                end
                U = [zeros(1, k+1), ik, ones(1, k+1)];
                N_mat   = simple_basis_mat(n_cp-1, k, U, uu);        % vectorised
                N_prime = simple_basis_deriv_mat(n_cp-1, k, U, uu);  % vectorised
                Sx = (N_mat * cp_x')';
                Sx_u_const = N_prime * cp_x';                                  % analytic derivative (same as in the main setup)
                Terr_at_Spline = interp1(terrain_x, terrain_y, Sx, 'linear', 'extrap');
                % numerical N' for the slope filter (vectorised gradient(.,uu))
                N_prime(1,:)       = (N_mat(2,:)   - N_mat(1,:))     / (uu(2) - uu(1));
                N_prime(end,:)     = (N_mat(end,:) - N_mat(end-1,:)) / (uu(end) - uu(end-1));
                N_prime(2:end-1,:) = (N_mat(3:end,:) - N_mat(1:end-2,:)) ./ (uu(3:end) - uu(1:end-2));
                % (7) P3 moved -> the tactical ceiling is stale, refresh it
                climb_reach = (cp_x(end) - cp_x(3)) * tan(limits.gamma_max);
                h_tactical = min(max(terrain_y) + limits.h_safe + climb_reach, limits.h_ceiling);
                curvature_ok = false;    % no break this pass: verify the new geometry from scratch
                moved_any = true;        % geometry changed: do not trip the zero-movement watchdog
            end
        end

        % ---------- ZERO-MOVEMENT WATCHDOG ----------
        % If no CP moved while the constraints are still violated, the loop body is
        % deterministic and would repeat the same state forever (for instance a
        % slope violation just after P3, where the slope filter's candidate pool for
        % i >= 4 is empty). Exit at once instead of crawling to max_iter.
        if ~moved_any && ~(clearance_ok && curvature_ok && slope_ok)
            ir = local_next_retry(initial_state, d_retry_cands, d_optimal, n_peaks_avail, n_drop);
            if ~isempty(ir)
                [FinalPath, Profile, CP] = SELF(terrain_x, terrain_y, limits, ir, params); return;
            end
            if dbg
                if dbgs, local_stage_fig('7-repair-loop', D, struct('trc',trc,'cpy_trc',cpy_trc,'cpy_trc_it',cpy_trc_it)); end
                local_warn_fig('INFEASIBLE_GEOMETRY (frozen)', ...
                    'no control point moves yet a constraint is unmet -> violation in a region the repair cannot reach', D, ...
                    struct('iter',iter,'clearance_ok',clearance_ok,'curvature_ok',curvature_ok, ...
                           'slope_ok',slope_ok,'min_clearance',min_cl,'h_safe',limits.h_safe, ...
                           'P3_x',cp_x(3),'d_optimal',d_optimal), trc);
            end
            warning('INFEASIBLE_GEOMETRY: The repair loop is frozen -- no CP is moving any more, yet the constraints are still unsatisfied (violation in a region that cannot be repaired).');
            FinalPath = []; Profile = []; CP = [];
            return;
        end

        % ---------- BREAK: finish once all three constraints are clean ----------
        if clearance_ok && curvature_ok && slope_ok
            is_safe = true;
            break;
        end
    end
 
    if ~is_safe
        ir = local_next_retry(initial_state, d_retry_cands, d_optimal, n_peaks_avail, n_drop);
        if ~isempty(ir)
            [FinalPath, Profile, CP] = SELF(terrain_x, terrain_y, limits, ir, params); return;
        end
        if dbg
            if dbgs, local_stage_fig('7-repair-loop', D, struct('trc',trc,'cpy_trc',cpy_trc,'cpy_trc_it',cpy_trc_it)); end
            local_warn_fig('INFEASIBLE_TRAJECTORY (iteration limit)', ...
                'repair loop budget exhausted; clearance, curvature and slope not satisfied together', D, ...
                struct('max_iter',max_iter,'clearance_ok',clearance_ok,'curvature_ok',curvature_ok, ...
                       'slope_ok',slope_ok,'C_min',C_min,'dy_max',dy_max,'h_tactical',h_tactical), trc);
        end
        warning('INFEASIBLE_TRAJECTORY: The kinematic iteration limit (%d) was reached. Clearance, curvature and slope could not all be satisfied at once.', max_iter);
        FinalPath = []; Profile = []; CP = [];
        return;
    end
    
    % Case 2: converged, but the slope of the P3 -> P4 segment exceeds gamma_max.
    % This is scheme-level infeasibility: with the launch tube fixed, P4 cannot be
    % pulled down and P3 cannot be pulled up.
    % --- Spline slope between P3 and P4 (not the polygon slope) ---
    Sy_chk2 = (N_mat * cp_y')';
    [~, gamma_chk2, ~] = calc_derivatives(Sx, Sy_chk2);
    seg = (Sx >= cp_x(3)) & (Sx <= cp_x(4));
    max_slope_p3p4 = max(abs(gamma_chk2(seg)));
    if max_slope_p3p4 > limits.gamma_max + deg2rad(0.1)
        is_safe = false;
        ir = local_next_retry(initial_state, d_retry_cands, d_optimal, n_peaks_avail, n_drop);
        if ~isempty(ir)
            [FinalPath, Profile, CP] = SELF(terrain_x, terrain_y, limits, ir, params); return;
        end
        if dbg
            D.Sy = Sy_chk2;  D.gamma = gamma_chk2;  D.slope = gamma_chk2;
            [~, iw] = max(abs(gamma_chk2 .* seg));
            local_warn_fig('INFEASIBLE_GEOMETRY (P3-P4 slope)', ...
                'the spline slope between P3 and P4 exceeds gamma_max; not correctable because the launch tube is fixed', D, ...
                struct('max_egim_deg',rad2deg(max_slope_p3p4),'gamma_max_deg',rad2deg(limits.gamma_max), ...
                       'P3_x',cp_x(3),'P4_x',cp_x(4),'P3_y',cp_y(3),'P4_y',cp_y(4), ...
                       'd_optimal',d_optimal,'x_worst',Sx(iw),'y_worst',Sy_chk2(iw)));
        end
        warning('INFEASIBLE_GEOMETRY: P3-P4 spline slope %.1f deg > gamma_max %.1f deg.', ...
            rad2deg(max_slope_p3p4), rad2deg(limits.gamma_max));
        FinalPath = []; Profile = []; CP = [];
        return;
    end
    
    if dbgs, local_stage_fig('7-repair-loop', D, struct('trc',trc,'cpy_trc',cpy_trc,'cpy_trc_it',cpy_trc_it)); end

    %% 5) VISUALISATION AND VELOCITY PROFILE SOLVER
    Sy = (N_mat * cp_y')';
    [~, gamma, kappa, ~, path_dderiv] = calc_derivatives(Sx, Sy);
    ds = [sqrt(diff(Sx).^2 + diff(Sy).^2), 0];   
    
    [~, gamma_final, ~] = calc_derivatives(Sx, Sy);   
    max_slope_ratio = max(abs(tan(gamma_final))) / tan(limits.gamma_max);
    
    [V_final, V_limit, Nz_profile, throttle_setting, speed_brake, angle_of_attack, V_acc, V_dec,...
    V_min, V_reach, kappa_ceiling, kappa_floor, ~, ~, stall_mask, V_realized] = fbga( ...
    Sx, Sy, gamma, kappa, path_dderiv, ds, params, initial_state, limits);

    stall_idx = find(stall_mask);   % mask returned by fbga5 (pull and push stall)

    FinalPath.x                     = Sx;
    FinalPath.y                     = Sy;
    Profile.V_final                 = V_final;
    Profile.V_fwd                   = V_acc;
    Profile.V_bwd                   = V_dec;
    Profile.V_limit                 = V_limit;
    Profile.Nz                      = Nz_profile;
    Profile.throttle_setting        = throttle_setting;
    Profile.speed_brake             = speed_brake;
    Profile.angle_of_attack         = angle_of_attack;
    Profile.V_realized              = V_realized;
    Profile.max_slope_ratio         = max_slope_ratio;
    CP                              = [cp_x; cp_y];

    if dbgs
        D.Sx = Sx; D.Sy = Sy; D.cp_x = cp_x; D.cp_y = cp_y;
        D.kappa = kappa; D.gamma = gamma; D.slope = gamma;
        D.clearance = Sy - Terr_at_Spline;
        local_stage_fig('9-final', D, struct('iter',iter,'slope_ratio',max_slope_ratio));
    end



end


function [d_opt, d_lo, d_hi_out] = local_least_bad_d(E, ka_pull, ka_push, cap, A)
% Picks the "least bad" d when no feasible d exists, so that the repair loop can
%  be entered instead of a verdict being issued.
%  Priority: samples that satisfy clearance (tube terrain clearance is the one
%  region the repair loop cannot fix), and among those the one with the lowest
%  curvature ratio. If no sample satisfies clearance, the lowest-ratio sample is
%  taken.
%  The returned d_lo/d_hi_out are deliberately wide, so that the post-repair retry
%  ladder has candidates to draw from.
    d_opt = [];  d_lo = [];  d_hi_out = [];
    if ~isempty(E.d)
        sel = E.d <= min(cap, E.d_hi);
        if ~any(sel), sel = true(size(E.d)); end
        ratio = max(E.kpull/(ka_pull/E.marg), E.kpush/(ka_push/E.marg));
        cand  = sel & (E.clr >= 0);
        if ~any(cand), cand = sel; end
        r = ratio;  r(~cand) = Inf;
        [~, i] = min(r);
        d_opt   = E.d(i);
        d_lo    = max(E.d_floor, min(E.d(sel)));
        d_hi_out= min(cap, E.d_hi);
    end
    if isempty(d_opt)   % cache empty (corridor narrower than d_floor): provisional tube spacing
        d_prov = A.p2(1) - A.p1(1);
        d_opt  = max(100, d_prov);
        d_lo   = d_opt;  d_hi_out = d_opt;
    end
    if ~isfinite(d_hi_out) || d_hi_out < d_lo, d_hi_out = d_lo; end
end

% ---- Failure retry ladder ----
%  d alternatives are tried first (with the same peak set; over rising terrain a
%  smaller d means an earlier climb and therefore a wider envelope). Once the
%  candidates are exhausted the first peak is dropped (retry-drop) and the d ladder
%  is reset. Called only on failure, so the geometry of solved scenarios is never
%  affected.
function ir = local_next_retry(initial_state, d_cands, d_used, n_peaks_avail, n_drop)
    global TF_DEBUG                                       %#ok<GVMIS>
    ir = [];
    st = 0;
    if isfield(initial_state, 'd_retry_stage'), st = initial_state.d_retry_stage; end
    while st < numel(d_cands)
        st = st + 1;
        if abs(d_cands(st) - d_used) >= 5    % skip candidates too close to the d already used in this run
            ir = initial_state; ir.d_retry_stage = st; ir.d_override = d_cands(st);
            return;
        end
    end
    if n_peaks_avail >= 2                    % d candidates exhausted -> drop the first peak and reset the ladder
        ir = initial_state; ir.drop_first_peaks = n_drop + 1; ir.d_retry_stage = 0;
        if isfield(ir, 'd_override'), ir = rmfield(ir, 'd_override'); end
    end
    % retry ladder trace (single place)
    if ~isempty(TF_DEBUG) && TF_DEBUG >= 1 && ~isempty(ir)
        if isfield(ir,'d_override'), dv = ir.d_override; else, dv = NaN; end
        if isfield(ir,'drop_first_peaks'), dp = ir.drop_first_peaks; else, dp = 0; end
        fprintf('[DBG] RETRY: d %.0f -> %.0f | drop_first_peaks=%d | stage=%d\n', ...
                d_used, dv, dp, ir.d_retry_stage);
    end
end

% ---- Graceful degradation helpers ----
% Speed feasibility is read from the pre-swept exact geometric curves:
% kpull(d)/kpush(d)/clr(d) do not depend on speed, only the ceilings (kap/kan) do,
% so a query is almost free and the spline is never rebuilt.
%  sf (optional, default 1): selection margin. The braking target speed v_t has to
%  hold on a geometry that has not been built yet (the pre-segment shifts the start
%  point, giving a new peak set and a new P4). Picking v_t right at the edge of the
%  feasible band leaves no room there, so every stage brakes only marginally and
%  the braking depth is exhausted (the INFEASIBLE_ENTRY_SPEED braking-depth case);
%  sf makes that margin explicit. It is used only when SELECTING v_t; the "no speed
%  works" verdict (the corner test) is issued with sf = 1, i.e. at the true
%  physical limit.
function tf = local_launch_feasible_dex(vt, E, gamma0, rho_h, params, limits, g, sf)
    if nargin < 8 || isempty(sf), sf = 1; end
    kap = local_k_allow_margined(vt, +1, gamma0, rho_h, params, limits, g) / sf;
    kan = local_k_allow_margined(vt, -1, gamma0, rho_h, params, limits, g) / sf;
    % The ceilings are evaluated with the candidate speed's reachable band. Using
    % the fixed band here while the selection uses the reachable one would make this
    % gate needlessly strict: it would ignore the acceleration available inside the
    % tube on a slow entry and produce a false negative.
    Rv  = local_reach_ctx(vt, E.h0, E.x1, gamma0, rho_h, params, limits, g);
    Qv  = launch_d_query(E, kap, kan, Inf, true, false, Rv);
    tf  = Qv.feasible;
end

% ---------------------------------------------------------------------
% Reachable-speed context for a given entry speed and altitude: the constants that
%  launch_d_reach_ceil expects, using the same formulas as the setup in section 1.5.
%  With TF_REACH off it returns empty and every query falls back to the fixed
%  v +/- 5% band, leaving the behaviour unchanged.
function R = local_reach_ctx(v, h0, x1, gamma0, rho_h, params, limits, g)
    global TF_REACH                                            %#ok<GVMIS>
    R = [];
    if isempty(TF_REACH) || ~TF_REACH, return; end
    M0  = v / sqrt(1.4*287*(288.15 - 0.0065*h0));
    aB  = rho_h*params.s_ref*(local_CD0(M0) + params.CD_brake)/(2*params.m);
    aT  = rho_h*params.s_ref*local_CD0(M0)/(2*params.m);
    TbR = thrust_lookup(params, M0, min(h0, 21336));
    DiR = (params.m*g*cos(gamma0))^2 / (0.5*rho_h*v^2*params.s_ref*local_CLa(M0));
    R = struct('v0', v, 'cg', max(cos(gamma0), 0.2), 'x1', x1, ...
               'aB', aB, 'veqB2', -g*sin(gamma0)/aB, ...
               'aT', aT, 'KA', ((TbR - DiR)/params.m - g*sin(gamma0))/aT, ...
               'g', g, 'cgam', cos(gamma0), 'rho', rho_h, 'S', params.s_ref, ...
               'm', params.m, 'CLp', limits.CL_max_pos, 'CLn', limits.CL_max_neg, ...
               'nmax', limits.n_work_max, 'nmin', limits.n_work_min, ...
               'vstall', limits.v_stall, 'vmax', limits.v_max);
end

% ---------------------------------------------------------------------
% Feasibility of a v_t candidate on the NEW geometry.
%  The pre-segment shifts the start point: x0p = x1 + s*cos(g0),
%  h0p = h0 + s*sin(g0). On a climbing entry h0p > h0, which makes the descent to
%  P4 harder, and the peak filter (mid_x - p3 > min_start_run) returns a different
%  peak set after the shift. The polygon is therefore rebuilt and the exact d sweep
%  is run on it. A coarse cache (n0 = 13) is enough, because the question here is
%  only whether a feasible d exists, not which one; the final d is selected by the
%  full sweep inside the recursion.
function ok = local_vt_ok_newgeom(vt, c)
    ok = false;
    g0 = c.gamma0;  g = c.g;
    v_mid = 0.5*(c.v0 + vt);
    M_mid = v_mid / c.a_snd0;
    if c.accel_mode
        a2   = c.rho_h*c.params.s_ref*local_CD0(M_mid)/(2*c.params.m);
        Tbar = thrust_lookup(c.params, M_mid, min(c.h0, 21336));
        Dind = (c.params.m*g*cos(g0))^2 / (0.5*c.rho_h*v_mid^2*c.params.s_ref*local_CLa(M_mid));
        veq2 = ((Tbar - Dind)/c.params.m - g*sin(g0))/a2;
        if veq2 <= vt^2 || veq2 <= c.v0^2, return; end        % vt is unreachable at this angle
        s_star = (1/(2*a2))*log((veq2 - c.v0^2)/(veq2 - vt^2));
    else
        a2   = c.rho_h*c.params.s_ref*(local_CD0(M_mid) + c.params.CD_brake)/(2*c.params.m);
        veq2 = -g*sin(g0)/a2;
        if vt^2 <= veq2 || c.v0^2 <= veq2, return; end        % below the descent terminal speed
        s_star = (1/(2*a2))*log((c.v0^2 - veq2)/(vt^2 - veq2));
    end
    if ~isfinite(s_star) || s_star < 0, return; end

    x0p = c.x1 + s_star*cos(g0);
    h0p = c.h0 + s_star*sin(g0);
    L   = c.terrain_x(end) - c.terrain_x(1);
    if x0p > c.terrain_x(1) + 0.6*L, return; end              % corridor margin (same as in the main flow)
    if h0p > c.limits.h_ceiling || h0p < 0, return; end

    init2 = struct('x', x0p, 'y', h0p, 'gamma_rad', g0, 'v0', vt);
    [bx, by] = launch_polygon(c.terrain_x, c.terrain_y, c.limits, init2, 0);
    if numel(bx) < 6 || bx(4) <= x0p + 210, return; end       % no meaningful corridor left for P4

    T2   = 288.15 - 0.0065*h0p;
    rho2 = 1.225 * (1 - 0.0065*h0p/288.15)^5.2558797 * (288.15/T2);
    kap  = local_k_allow_margined(vt, +1, g0, rho2, c.params, c.limits, g);
    kan  = local_k_allow_margined(vt, -1, g0, rho2, c.params, c.limits, g);
    E2   = launch_d_exact(bx, by, x0p, h0p, g0, c.terrain_x, c.terrain_y, ...
                          c.limits.h_safe, kap, kan, struct('n0', 13, 'g_iter', 6));
    tgm = tan(c.limits.gamma_max);  tg0 = tan(g0);
    cap = Inf;
    if tgm > tg0 + 1e-9
        need = by(4:end) + c.limits.h_safe - h0p - (bx(4:end) - x0p)*tgm;
        cap  = min(-need/(2*(tgm - tg0)));
    end
    dy2 = by(4) - (h0p + (bx(4) - x0p)*tan(g0));
    % The ceilings of the candidate geometry are evaluated with vt's reachable band
    % as well, using the altitude and density at the shifted start point. With the
    % flag off R2 is empty and the fixed-band behaviour applies.
    R2  = local_reach_ctx(vt, h0p, x0p, g0, rho2, c.params, c.limits, g);
    Q2  = launch_d_query(E2, kap, kan, cap, sign(g0)*sign(dy2) >= 0, false, R2);
    if ~Q2.feasible && isfinite(cap)
        Q2 = launch_d_query(E2, kap, kan, Inf, sign(g0)*sign(dy2) >= 0, false, R2);  % leave the verdict to the envelope pre-test
    end
    ok = Q2.feasible;
end

function m = ternary_mode(am)
    if am, m = 'ACCEL'; else, m = 'BRAKE'; end
end

function R = local_kappa_ramp(gamma0, gc, k_peak, x1, h0)
% LOCAL_KAPPA_RAMP  Nose-up transition of the pre-segment, built as a curvature ramp.
%
%  Why a ramp: a constant-curvature arc (kappa = k_f) makes the path curvature step.
%  Flying straight (kappa = 0, Nz = cos g0) the aircraft would suddenly be asked for
%  k_f, and at the end of the arc the demand would drop back to zero. That is an Nz
%  step of about 0.8*(n_avail - cos g0), typically around 2.3 g, together with a step
%  in angle of attack. No limit is exceeded, but it violates the very reason for
%  making the launch tube collinear, namely kappa(0) = 0 so that there is no abrupt
%  load step.
%
%  Instead of holding the curvature constant it is ramped from zero back to zero:
%      kappa(s) = k_peak * sin^2(pi*s/L),   s in [0, L]
%  This gives kappa(0) = kappa(L) = 0, so the segment joins both the current state of
%  the aircraft and the spline's kappa(0) = 0 start continuously. Nz and alpha ramp
%  rather than step. The total turn angle is
%      dgam = int_0^L kappa ds = k_peak * L / 2   ->   L = 2*dgam / k_peak
%  so at the same PEAK load the transition is exactly twice as long as a constant
%  arc, while the peak Nz is unchanged (k_peak is what k_f used to be).
%
%  gam(s) is closed form; x(s) and y(s) are cumulative integrals of cos/sin gam.
    dgam = gc - gamma0;
    L    = 2*dgam / k_peak;
    n    = 201;
    s    = linspace(0, L, n);
    kap  = k_peak * sin(pi*s/L).^2;
    gam  = gamma0 + k_peak*( s/2 - (L/(4*pi))*sin(2*pi*s/L) );   % integral of kappa ds
    R = struct('L', L, 's', s, 'kap', kap, 'gam', gam, ...
               'x', x1 + cumtrapz(s, cos(gam)), ...
               'y', h0 + cumtrapz(s, sin(gam)), 'k_peak', k_peak);
end

% ---------------------------------------------------------------------
function ka = local_k_allow_margined(v0, dy_hata, gamma0, rho_h, params, limits, g)
% Launch curvature ceiling: bounded by both n_work and CL_max, with a speed margin.
%  Pull: the CL (stall) ceiling is evaluated at v_lo = v0/1.05, so a manoeuvre at
%        that ceiling has V_min of exactly v0/1.05 (target: V_min <= v0/1.05, a 5%
%        stall margin); the structural n_work ceiling tightens at v_hi = v0*1.05
%        instead (the acceleration margin).
%  Push: both terms tighten at v_hi, so a single evaluation point is enough.
%
%  The ceiling is the load factor ATTAINABLE AT THAT SPEED, not n_work_max:
%    n_aero(v) = 0.5*rho*v^2*S*CL_max/(m*g) is the aerodynamically reachable load
%    factor at that speed. In the k_cl term below v^2 cancels, because
%        g*n_aero(v)/v^2 = 0.5*rho*S*CL_max/m
%    so speed does not appear explicitly, yet the expression is identical to
%    k_cl = g*(n_aero(v_lo) - cos g0)/v_lo^2. min(k_nw, k_cl) therefore settles on
%    n_aero below corner speed and on n_work above it, so no load factor is ever
%    demanded that the aircraft cannot produce at that speed. (Measured:
%    v0 = 140 -> n_z = 2.58; v0 = 160 -> 3.37; v0 >= 200 -> 4.00 = n_work_max.)
    v_lo = v0/1.05;  v_hi = v0*1.05;
    if dy_hata >= 0
        k_nw = g*(limits.n_work_max - cos(gamma0)) / v_hi^2;
        k_cl = 0.5*rho_h*params.s_ref*limits.CL_max_pos/params.m - g*cos(gamma0)/v_lo^2;
        ka   = max(1e-9, min(k_nw, k_cl));
    else
        q_hi = 0.5*rho_h*v_hi^2;
        nz_n = max(limits.n_work_min, q_hi*params.s_ref*limits.CL_max_neg/(params.m*g));
        ka   = max(1e-9, abs(g*(nz_n - cos(gamma0)) / v_hi^2));
    end
end

function c = local_CLa(M)
    c = 2.2371 + 0.34008*M - 0.2615*M.^2 + 0.01085*M.^3;
end

function c = local_CD0(M)
    c = 0.0065 - 0.0022187*M - 0.01649*M.^2 + 0.043848*M.^3 - 0.028402*M.^4 + 0.005493*M.^5;
end

% =====================================================================
%  DIAGNOSTIC PLOTS  --  all contained in this file, no extra files needed.
%
%  Single switch from outside:   global TF_DEBUG
%      TF_DEBUG = 1  -> a "why" figure on every warning
%      TF_DEBUG = 2  -> also a "what was done" figure at every stage
%      TF_DEBUG = [] or 0 -> off (Monte Carlo runs are unaffected)
%
%  D : context accumulated through the function (terrain, cp, spline, kappa, ...).
%  E : the scalars that matter at that point (printed in a text box).
% =====================================================================

function local_warn_fig(tag, msg, D, E, trc)
% Shows in a single figure why a warning was raised. A plotting error never breaks
% the optimizer.
    if nargin < 4, E = struct(); end
    if nargin < 5, trc = []; end
    try
        local_warn_fig_body(tag, msg, D, E, trc);
    catch err
        fprintf(2, '[DBG] warning figure could not be drawn (%s): %s\n', tag, err.message);
    end
end

% ---------------------------------------------------------------------
function local_warn_fig_body(tag, msg, D, E, trc)
%   1 geometry  | 2 clearance | 3 numbers
%   4 curvature | 5 slope     | 6 repair-loop trace (if any)
    if nargin < 4, E = struct(); end
    if nargin < 5, trc = []; end
    f = figure('Color','w','Name',['REASON: ' tag],'NumberTitle','off','Position',[50 50 1400 800]);
    % The groot default set at the top of the file is LaTeX, but these figure texts
    % use TeX syntax (\kappa, h_{safe}, cp_y ...), so switch this figure back to TeX
    % (the LaTeX interpreter rejects those strings and leaves the labels blank).
    % The try/catch is for Octave, which does not recognise figure-level 'default*'
    % properties ('invalid default property specification') and would otherwise
    % break the figure: on MATLAB the setting applies, on Octave it is skipped.
    try, set(f, 'defaultTextInterpreter','tex', 'defaultLegendInterpreter','tex', 'defaultAxesTickLabelInterpreter','tex'); catch, end

    % --- (1) GEOMETRY ---
    ax = subplot(2,3,1); hold(ax,'on'); grid(ax,'on'); box(ax,'on');
    local_terr(ax, D);
    if isfield(D,'cp_x') && isfield(D,'cp_y')
        plot(ax, D.cp_x, D.cp_y, 'o--', 'Color',[.75 0 0], 'MarkerFaceColor','w', ...
             'MarkerSize',5, 'DisplayName','control points');
    end
    if isfield(D,'Sx') && isfield(D,'Sy')
        plot(ax, D.Sx, D.Sy, '-', 'Color',[0 .447 .741], 'LineWidth',2.2, 'DisplayName','B-spline');
    end
    if isfield(D,'d')
        x1 = D.d.x1; h0 = D.d.h0; g0 = D.d.gamma0;
        xt = linspace(x1, x1 + 2*D.d.d_optimal, 40);
        plot(ax, xt, h0 + (xt-x1)*tan(g0), '-', 'Color',[0 .447 .741], 'LineWidth',3.5, ...
             'DisplayName','launch tube P1-P3 (FROZEN)');
    end
    if isfield(D,'climb_env') && isfield(D,'Sx') && numel(D.climb_env)==numel(D.Sx)
        plot(ax, D.Sx, D.climb_env, '--', 'Color',[.18 .55 .18], 'LineWidth',1.4, ...
             'DisplayName','\gamma_{max} climb envelope');
    end
    if isfield(D,'h_tactical')
        plot(ax, get(ax,'XLim'), [D.h_tactical D.h_tactical], ':', 'Color',[.6 .1 .6], ...
             'LineWidth',1.6, 'DisplayName','h_{tactical}');
    end
    if isfield(E,'x_worst')
        yl = get(ax,'YLim');  yw = mean(yl);
        if isfield(E,'y_worst'), yw = E.y_worst; end
        plot(ax, E.x_worst, yw, 'x', 'Color',[.75 0 0], 'MarkerSize',18, 'LineWidth',3, ...
             'DisplayName','VIOLATION SITE');
    end
    xlabel(ax,'x [m]'); ylabel(ax,'altitude [m]'); title(ax,'Geometry');
    local_leg(ax, 'best', 6);

    % --- (2) CLEARANCE ---
    ax = subplot(2,3,2); hold(ax,'on'); grid(ax,'on'); box(ax,'on');
    if isfield(D,'clearance') && isfield(D,'Sx')
        hs = D.limits.h_safe;
        plot(ax, D.Sx, D.clearance, '-', 'Color',[0 .447 .741], 'LineWidth',1.8, 'DisplayName','S_y - terrain');
        plot(ax, get(ax,'XLim'), [hs hs], '--', 'Color',[.75 0 0], 'LineWidth',1.4, 'DisplayName','h_{safe}');
        b = D.clearance < hs;
        if any(b), plot(ax, D.Sx(b), D.clearance(b), '.', 'Color',[.75 0 0], 'MarkerSize',9, 'DisplayName','violation'); end
        title(ax, sprintf('Terrain clearance (min = %.1f m)', min(D.clearance)));
        local_leg(ax, 'best', 6);
    else
        text(ax,.5,.5,'no clearance data (failed before the repair loop)','Units','normalized','HorizontalAlignment','center');
        title(ax,'Terrain clearance');
    end
    xlabel(ax,'x [m]'); ylabel(ax,'clearance [m]');

    % --- (3) NUMBERS ---
    ax = subplot(2,3,3); axis(ax,'off'); hold(ax,'on');
    lines = local_kv(E);
    for i = 1:numel(lines)
        text(ax, 0.02, 0.97 - (i-1)*0.062, lines{i}, 'Units','normalized', ...
             'VerticalAlignment','top', 'FontName','FixedWidth','FontSize',9, ...
             'Interpreter','none');
    end
    title(ax,'Counts');

    % --- (4) CURVATURE ---
    ax = subplot(2,3,4); hold(ax,'on'); grid(ax,'on'); box(ax,'on');
    if isfield(D,'kappa') && isfield(D,'Sx') && numel(D.kappa)==numel(D.Sx)
        plot(ax, D.Sx, D.kappa, '-', 'Color',[0 .447 .741], 'LineWidth',1.6, 'DisplayName','\kappa');
        if isfield(D,'k_allow_pull')
            plot(ax, D.Sx, D.k_allow_pull, '--', 'Color',[.75 0 0], 'DisplayName','\kappa_{max}');
            plot(ax, D.Sx, D.k_allow_push, '--', 'Color',[.85 .33 .10], 'DisplayName','\kappa_{min}');
            vp = D.kappa > D.k_allow_pull;
            lw = false(size(vp));
            if isfield(D,'cp_x'), lw = D.Sx <= D.cp_x(3); end
            if any(vp & ~lw), plot(ax, D.Sx(vp&~lw), D.kappa(vp&~lw), '.', 'Color',[.75 0 0], 'MarkerSize',11, 'DisplayName','pull violation (repair loop fixes)'); end
            if any(vp &  lw), plot(ax, D.Sx(vp&lw),  D.kappa(vp&lw),  's', 'Color',[.6 .1 .6], 'MarkerSize',7, 'LineWidth',1.4, 'DisplayName','pull violation in LAUNCH (repair loop CANNOT reach)'); end
            vq = D.kappa < D.k_allow_push;
            if any(vq), plot(ax, D.Sx(vq), D.kappa(vq), '.', 'Color',[.85 .33 .10], 'MarkerSize',11, 'DisplayName','push ihlali'); end
        end
        if isfield(D,'cp_x')
            plot(ax, [D.cp_x(3) D.cp_x(3)], get(ax,'YLim'), ':', 'Color',[.3 .3 .3], 'LineWidth',1.4, 'DisplayName','P3');
        end
        if isfield(D,'d')
            plot(ax, get(ax,'XLim'), [D.d.k_allow D.d.k_allow], '-.', 'Color',[.18 .55 .18], 'DisplayName','\kappa_{allow}(v_0)');
        end
        local_leg(ax, 'best', 6);
    else
        text(ax,.5,.5,'no curvature data (not measured on the clearance branch)','Units','normalized','HorizontalAlignment','center');
    end
    xlabel(ax,'x [m]'); ylabel(ax,'\kappa [1/m]'); title(ax,'Curvature and ceilings');

    % --- (5) SLOPE ---
    ax = subplot(2,3,5); hold(ax,'on'); grid(ax,'on'); box(ax,'on');
    if isfield(D,'slope') && isfield(D,'Sx') && numel(D.slope)==numel(D.Sx)
        gmx = rad2deg(D.limits.gamma_max);  gmn = rad2deg(D.limits.gamma_min);
        sd = rad2deg(D.slope(:)');
        plot(ax, D.Sx, sd, '-', 'Color',[0 .447 .741], 'LineWidth',1.6, 'DisplayName','\gamma(x)');
        plot(ax, get(ax,'XLim'), [gmx gmx], '--', 'Color',[.75 0 0], 'DisplayName','\gamma_{max}');
        plot(ax, get(ax,'XLim'), [gmn gmn], '--', 'Color',[.85 .33 .10], 'DisplayName','\gamma_{min}');
        b = sd > gmx+.05 | sd < gmn-.05;
        if any(b), plot(ax, D.Sx(b), sd(b), '.', 'Color',[.75 0 0], 'MarkerSize',10, 'DisplayName','violation'); end
        local_leg(ax, 'best', 6);
    else
        text(ax,.5,.5,'no slope data','Units','normalized','HorizontalAlignment','center');
    end
    xlabel(ax,'x [m]'); ylabel(ax,'\gamma [deg]'); title(ax,'Slope');

    % --- (6) REPAIR LOOP TRACE ---
    ax = subplot(2,3,6); hold(ax,'on'); grid(ax,'on'); box(ax,'on');
    if ~isempty(trc) && ~isempty(trc.it)
        plot(ax, trc.it, trc.max_cpy, '-', 'Color',[.75 0 0], 'LineWidth',1.8, 'DisplayName','max cp_y [m]');
        if isfield(D,'h_tactical')
            plot(ax, get(ax,'XLim'), [D.h_tactical D.h_tactical], ':', 'Color',[.6 .1 .6], 'LineWidth',1.6, 'DisplayName','h_{tactical}');
        end
        local_leg(ax, 'best', 6);
        title(ax,'cp_y monotonically increasing = runaway');
        xlabel(ax,'repair loop iteration'); ylabel('max cp_y [m]');
    else
        axis(ax,'off');
        text(ax,.5,.5,'repair loop was never entered','Units','normalized','HorizontalAlignment','center');
    end

    % top title
    axt = axes('Position',[0 .955 1 .04]); axis(axt,'off');
    text(axt,.5,.4,sprintf('%s   |   %s', tag, msg), 'HorizontalAlignment','center', ...
         'FontSize',11,'FontWeight','bold','Interpreter','none');
    drawnow;
end

% ---------------------------------------------------------------------
function local_stage_fig(tag, D, E)
% Shows what each stage did (TF_DEBUG >= 2). A plotting error never breaks the flow.
    if nargin < 3, E = struct(); end
    try
        local_stage_fig_body(tag, D, E);
    catch err
        fprintf(2, '[DBG] stage figure could not be drawn (%s): %s\n', tag, err.message);
    end
end

% ---------------------------------------------------------------------
function local_stage_fig_body(tag, D, E)
    f = figure('Color','w','Name',['STAGE ' tag],'NumberTitle','off','Position',[100 80 1000 620]);
    % The groot default is LaTeX while these figure texts use TeX syntax, so switch
    % back to TeX. The try/catch is for Octave, which does not recognise figure-level
    % 'default*' properties ('invalid default property specification') and would
    % otherwise break the figure: on MATLAB the setting applies, on Octave it is
    % skipped.
    try, set(f, 'defaultTextInterpreter','tex', 'defaultLegendInterpreter','tex', 'defaultAxesTickLabelInterpreter','tex'); catch, end
    ax = axes('Parent',f); hold(ax,'on'); grid(ax,'on'); box(ax,'on');
    local_terr(ax, D);

    switch tag
        case '1-launch-tube'
            xt = linspace(E.p1(1), E.p3(1)*1.15 + 1, 40);
            plot(ax, xt, E.p1(2) + (xt-E.p1(1))*tan(E.gamma0), '--', 'Color',[0 .447 .741], 'DisplayName','\gamma_0 dogrusu');
            plot(ax, [E.p1(1) E.p2(1) E.p3(1)], [E.p1(2) E.p2(2) E.p3(2)], '-o', ...
                 'Color',[0 .447 .741], 'LineWidth',2.5, 'MarkerFaceColor',[0 .447 .741], 'DisplayName','P1-P2-P3');
            text(ax, E.p1(1), E.p1(2), '  P1'); text(ax, E.p3(1), E.p3(2), '  P3');
            xlim(ax,[E.p1(1) E.p3(1)*1.2+1]);
            title(ax, sprintf('STAGE 1: launch tube collinear (\\kappa(0)=0), \\gamma_0 = %.1f deg', rad2deg(E.gamma0)));

        case '2-peak-selection'
            if ~isempty(E.locs)
                plot(ax, E.sub_x(E.locs), E.pks, '^', 'MarkerFaceColor',[.75 0 0], 'MarkerEdgeColor','k', ...
                     'MarkerSize',9, 'DisplayName','findpeaks peaks');
            end
            plot(ax, E.mid_x, E.mid_y, 'o', 'MarkerFaceColor','w','MarkerEdgeColor',[.75 0 0], ...
                 'LineWidth',1.5,'MarkerSize',7,'DisplayName','selected CP (peak + 1.5 h_{safe})');
            plot(ax, [E.p3(1) E.p3(1)], get(ax,'YLim'), ':', 'Color',[.3 .3 .3],'DisplayName','P3');
            title(ax, sprintf('STAGE 2: peak selection  (first peaks skipped = %d, peaks remaining = %d)', E.n_drop, E.n_peaks_avail));

        case '3-exit-tube'
            plot(ax, [E.pn_m1(1) E.pn(1)], [E.pn_m1(2) E.pn(2)], '-o', 'Color',[.18 .55 .18], ...
                 'LineWidth',2.5, 'MarkerFaceColor',[.18 .55 .18], 'DisplayName','P_{n-1} - P_n');
            xlim(ax, [E.pn_m1(1)-1.5*E.dist_exit, E.pn(1)]);
            title(ax, sprintf('STAGE 3: exit tube  (d_{exit} = %.0f m)', E.dist_exit));

        case '4-slope-filter'
            plot(ax, D.cp_x, E.cp_y_raw, 'o:', 'Color',[.6 .6 .6], 'MarkerFaceColor','w', 'DisplayName','CP (BEFORE filter)');
            plot(ax, D.cp_x, E.cp_y_sf,  'o-', 'Color',[.75 0 0], 'MarkerFaceColor','w', 'DisplayName','CP (filtre SONRASI)');
            plot(ax, E.Sx, E.Sy, '-', 'Color',[0 .447 .741], 'LineWidth',2, 'DisplayName','initial B-spline');
            for i = 1:numel(D.cp_x)
                if abs(E.cp_y_sf(i)-E.cp_y_raw(i)) > 1e-6
                    plot(ax, [D.cp_x(i) D.cp_x(i)], [E.cp_y_raw(i) E.cp_y_sf(i)], 'k-', 'LineWidth',1.2, 'HandleVisibility','off');
                end
            end
            title(ax, 'STAGE 4: nodal slope filter (elastic band) -- pushes UPWARD only');

        case '5-d-selection'
            % Launch exit curvature versus d, plus the selected d.
            % Note: cla() does not remove the terrain layer (its handles are hidden
            % via HandleVisibility off), which would leave the axes on the terrain
            % scale (thousands of m) and flatten kappa (~1e-3).
            delete(allchild(ax)); hold(ax,'on'); grid(ax,'on'); box(ax,'on');
            C = E.E;                                   % exact sweep cache
            tp = E.kap/E.marg;  tn = E.kan/E.marg;     % the two separate acceptance thresholds
            % (1) feasible region: both curvature ceilings and the terrain margin hold
            okd = (C.kpull <= tp) & (C.kpush <= tn) & (C.clr >= 0);
            ymax = max([C.kpull(:); C.kpush(:); tp; tn]) * 1.25;
            yl = [0, ymax];
            if any(okd)                                % shade the contiguous runs
                b = [false, okd, false];  st = find(diff(b) == 1);  en = find(diff(b) == -1) - 1;
                for q = 1:numel(st)
                    xs = [C.d(st(q)), C.d(en(q))];
                    if diff(xs) < 1e-6, xs = xs + [-2 2]; end
                    patch(ax, [xs fliplr(xs)], [0 0 ymax ymax], [.55 .82 .55], ...
                          'FaceAlpha',.35, 'EdgeColor','none', 'DisplayName','FEASIBLE d (curvature + terrain)');
                end
            end
            % (2) the measured curves with their own ceilings
            plot(ax, C.d, C.kpull, '-o', 'Color',[0 .447 .741], 'LineWidth',2, 'MarkerSize',3, 'DisplayName','max \kappa (pull)');
            plot(ax, C.d, C.kpush, '-o', 'Color',[.85 .33 .10], 'LineWidth',2, 'MarkerSize',3, 'DisplayName','max -\kappa (push)');
            plot(ax, [C.d(1) C.d(end)], [tp tp], '--', 'Color',[0 .447 .741], 'LineWidth',1.4, 'DisplayName','ceiling pull/1.05');
            plot(ax, [C.d(1) C.d(end)], [tn tn], '--', 'Color',[.85 .33 .10], 'LineWidth',1.4, 'DisplayName','ceiling push/1.05');
            % (3) d values violating the terrain margin (not selectable even if curvature passes)
            bad = C.clr < 0;
            if any(bad)
                plot(ax, C.d(bad), zeros(1,nnz(bad)) + 0.02*ymax, 'v', 'Color',[.75 0 0], ...
                     'MarkerFaceColor',[.75 0 0], 'MarkerSize',5, 'DisplayName','terrain margin VIOLATED');
            end
            % (4) set edges and the selection
            plot(ax, [E.d_min E.d_min], yl, ':', 'Color',[.18 .55 .18], 'LineWidth',1.6, 'DisplayName',sprintf('inf F=%.0f',E.d_min));
            plot(ax, [E.d_max E.d_max], yl, ':', 'Color',[.5 0 .5],   'LineWidth',1.6, 'DisplayName',sprintf('sup F=%.0f',E.d_max));
            if ~isnan(E.d_climb) && E.d_climb <= C.d(end)
                plot(ax, [E.d_climb E.d_climb], yl, '-.', 'Color',[.9 .5 0], 'LineWidth',1.6, 'DisplayName',sprintf('d_{climb}=%.0f',E.d_climb));
            end
            plot(ax, [E.d_optimal E.d_optimal], yl, '-', 'Color',[.75 0 0], 'LineWidth',2.2, 'DisplayName',sprintf('SELECTED d=%.0f',E.d_optimal));
            set(ax, 'YLim', yl);
            xlabel(ax,'d [m]'); ylabel(ax,'entry window curvature [1/m],  x \leq x_4');
            title(ax, sprintf('STAGE 5: EXACT d selection -- %s | \\Deltay=%.0f m | feasible d: %d/%d samples', ...
                E.rejim, E.dy_hata, nnz(okd), numel(C.d)));
            try, local_leg(ax, 'best', 7); catch, end
            drawnow; return;   % return early so the shared tail does not overwrite xlabel

        case '3b-pre-segment'
            % Accepted braking / accelerating pre-segment: original heading versus the added arc + straight leg
            xt = linspace(E.x1, E.x0p + max(2*(E.x0p - E.x1), 600), 40);
            plot(ax, xt, E.h0 + (xt - E.x1)*tan(E.gamma0), '--', 'Color',[0 .447 .741], 'DisplayName','original heading (\gamma_0)');
            if E.s_arc > 0
                plot(ax, E.arc_x, E.arc_y, '-', 'Color',[.85 0 .55], 'LineWidth',2.4, ...
                    'DisplayName','curvature ramp (\gamma_0 -> g_c)');
            end
            plot(ax, [E.x_ae E.x0p], [E.y_ae E.h0p], '-', 'Color',[.85 0 .55], 'LineWidth',2.4, 'DisplayName','on-segment dogrusu');
            plot(ax, E.x1, E.h0, 'ko', 'MarkerFaceColor','k', 'DisplayName','original start');
            plot(ax, E.x0p, E.h0p, 'o', 'Color',[.18 .55 .18], 'MarkerFaceColor',[.18 .55 .18], 'MarkerSize',8, 'DisplayName','new start');
            if E.accel, ms_ = 'ACCEL: low entry speed raised at full thrust';
            else,       ms_ = 'BRAKE: high entry speed reduced with idle thrust and speed brake'; end
            title(ax, sprintf('STAGE 3b: pre-segment (%s) | v: %.0f -> %.0f m/s | \\gamma: %.1f -> %.1f deg | s* = %.0f m (arc %.0f m)', ...
                ms_, E.v0, E.v_t, rad2deg(E.gamma0), rad2deg(E.g_br), E.s_star, E.s_arc));

        case '6-climb-envelope'
            plot(ax, D.Sx, D.climb_env, '-', 'Color',[.18 .55 .18], 'LineWidth',2, 'DisplayName','\gamma_{max} envelope (from P3)');
            plot(ax, D.Sx, D.terr_at_spline + D.limits.h_safe, '--', 'Color',[.75 0 0], 'DisplayName','terrain + h_{safe}');
            [wd, iw] = max(E.deficit);
            if wd > 0
                plot(ax, D.Sx(iw), D.climb_env(iw), 'x', 'Color',[.75 0 0], 'MarkerSize',16,'LineWidth',3,'DisplayName','violation');
            end
            title(ax, sprintf('STAGE 6: climb envelope pre-check  (worst gap = %.1f m)', wd));

        case '7-repair-loop'
            cla(ax);  T = E.trc;
            a1 = subplot(2,2,1); hold(a1,'on'); grid(a1,'on'); box(a1,'on');
            plot(a1, T.it, T.min_cl, 'b-','LineWidth',1.5);
            plot(a1, get(a1,'XLim'), [D.limits.h_safe D.limits.h_safe], 'r--');
            xlabel(a1,'iteration'); ylabel(a1,'min clearance [m]'); title(a1,'clearance');

            a2 = subplot(2,2,2); hold(a2,'on'); grid(a2,'on'); box(a2,'on');
            plot(a2, T.it, T.max_cpy, 'r-','LineWidth',1.8);
            local_ylim_fit(a2, T.max_cpy);
            ht = NaN; if isfield(D,'h_tactical'), ht = D.h_tactical; end
            if ~isnan(ht)
                yl = get(a2,'YLim');
                if ht <= yl(2)*1.05, plot(a2, get(a2,'XLim'), [ht ht], 'm:','LineWidth',1.8); end
                title(a2, sprintf('is cp_y climbing? (runaway check)   h_{tactical} = %.0f m', ht));
            else
                title(a2,'is cp_y climbing? (runaway check)');
            end
            xlabel(a2,'iteration'); ylabel(a2,'max cp_y [m]');

            a3 = subplot(2,2,3); hold(a3,'on'); grid(a3,'on'); box(a3,'on');
            plot(a3, T.it, T.n_clear,   '-', 'Color',[0 .447 .741], 'LineWidth',1.4, 'DisplayName','clearance');
            plot(a3, T.it, T.n_pull,    '-', 'Color',[.75 0 0],     'LineWidth',1.4, 'DisplayName','pull (repair loop)');
            plot(a3, T.it, T.n_pull_lw, '-', 'Color',[.6 .1 .6],    'LineWidth',2.0, 'DisplayName','pull LAUNCH (excluded by the repair loop)');
            plot(a3, T.it, T.n_push,    '-', 'Color',[.85 .33 .10], 'LineWidth',1.4, 'DisplayName','push');
            plot(a3, T.it, T.n_slope,   '-', 'Color',[.18 .55 .18], 'LineWidth',1.4, 'DisplayName','slope');
            local_leg(a3, 'northeast', 7);
            xlabel(a3,'iteration'); ylabel(a3,'violating station'); title(a3,'are the violations closing?');

            a4 = subplot(2,2,4); hold(a4,'on'); grid(a4,'on'); box(a4,'on');
            if ~isempty(E.cpy_trc)
                mv = find(max(E.cpy_trc,[],1) - min(E.cpy_trc,[],1) > 1e-6);
                for jj = 1:numel(mv)
                    plot(a4, E.cpy_trc_it, E.cpy_trc(:, mv(jj)), 'LineWidth',1.3, ...
                         'DisplayName', sprintf('CP%d', mv(jj)));
                end
                if ~isempty(mv), local_ylim_fit(a4, E.cpy_trc(:, mv)); local_leg(a4, 'northwest', 7); end
            end
            xlabel(a4,'iteration'); ylabel(a4,'cp_y [m]'); title(a4,'which CP is rising?');
            set(f,'Name','STAGE 7: safety repair loop');
            drawnow; return;

        case '8-block-D'
            plot(ax, D.cp_x, D.cp_y, 'o--', 'Color',[.75 0 0], 'MarkerFaceColor','w', 'DisplayName','CP');
            plot(ax, D.Sx, D.Sy, '-', 'Color',[0 .447 .741], 'LineWidth',2, 'DisplayName','B-spline');
            title(ax, sprintf('STAGE 8: Block D  #%d  |  launch \\kappa = %.3e > ceiling %.3e  ->  d: %.0f -> %.0f', ...
                E.count, E.k_launch, E.k_allow, E.d_old, E.d_new));

        case '9-final'
            plot(ax, D.cp_x, D.cp_y, 'o--', 'Color',[.75 0 0], 'MarkerFaceColor','w', 'DisplayName','CP');
            plot(ax, D.Sx, D.Sy, '-', 'Color',[0 .447 .741], 'LineWidth',2.4, 'DisplayName','RESULT B-spline');
            title(ax, sprintf('STAGE 9: converged  (%d repair loop iterations, max slope ratio %.2f)', E.iter, E.slope_ratio));
    end

    if ~strcmp(tag,'7-repair-loop')
        xlabel(ax,'x [m]'); ylabel(ax,'altitude [m]');
        try, local_leg(ax, 'best', 7); catch, end
    end
    drawnow;
end

% ---------------------------------------------------------------------
function local_terr(ax, D)
% Shared base layer: terrain plus the safety margin.
    if ~isfield(D,'terrain_x'), return; end
    tx = D.terrain_x; ty = D.terrain_y;
    fill(ax, [tx fliplr(tx)], [ty (min(ty)-100)*ones(size(ty))], [.45 .45 .45], ...
         'FaceAlpha',.18, 'EdgeColor','none', 'HandleVisibility','off');
    plot(ax, tx, ty, 'Color',[.45 .45 .45], 'LineWidth',1.3, 'DisplayName','terrain');
    plot(ax, tx, ty + D.limits.h_safe, '--', 'Color',[.75 0 0], 'LineWidth',1.0, 'DisplayName','terrain + h_{safe}');
end

% ---------------------------------------------------------------------
function local_leg(ax, loc, fs)
% Legend that works on MATLAB and Octave (Octave does not accept the 'FontSize' name-value pair).
    try
        lg = legend(ax, 'Location', loc);
        try, set(lg, 'FontSize', fs); catch, end
    catch
    end
end

% ---------------------------------------------------------------------
function local_ylim_fit(ax, v)
% Fit the axis to the data, so distant lines such as h_tactical do not flatten the trace.
    v = v(:);  v = v(isfinite(v));
    if isempty(v), return; end
    lo = min(v); hi = max(v);  pad = max(1, 0.08*(hi-lo));
    if hi - lo < 1e-6, pad = max(1, 0.02*abs(hi)); end
    set(ax, 'YLim', [lo-pad, hi+pad]);
end

% ---------------------------------------------------------------------
function c = local_kv(E)
% Turn the scalar fields into a readable list of lines (the number box in the figure).
% Returns a cellstr, so text() renders multiple lines on both MATLAB and Octave.
    c = {};
    if ~isstruct(E), return; end
    fn = fieldnames(E);
    for i = 1:numel(fn)
        v = E.(fn{i});
        if isnumeric(v) && isscalar(v)
            if v ~= 0 && abs(v) < 1e-3, c{end+1} = sprintf('%-18s = %.4e', fn{i}, v);   %#ok<AGROW>
            else,                       c{end+1} = sprintf('%-18s = %.6g', fn{i}, v);   %#ok<AGROW>
            end
        elseif islogical(v) && isscalar(v), c{end+1} = sprintf('%-18s = %d', fn{i}, v); %#ok<AGROW>
        elseif ischar(v),                   c{end+1} = sprintf('%-18s = %s', fn{i}, v); %#ok<AGROW>
        end
    end
    if isempty(c), c = {'(no count)'}; end
end

% ---------------------------------------------------------------------
function v = local_getf(s, f, dv)
% Read a struct field, returning the given default when it is absent (diagnostics only).
    if isstruct(s) && isfield(s, f), v = s.(f); else, v = dv; end
end
