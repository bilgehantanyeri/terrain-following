function [V_fin, V_lim, Nz, eta_profile, brake_profile, alpha_profile, V_acc, V_dec, ...
          V_min, V_reach, kap_ceiling_pos, kap_floor_neg, CL_req, alpha_req, stall_mask, ...
          V_real] ...
          = fbga(x, y, gam, kap, path_dderiv, dx, p, init, limits)
% FBGA  Forward-Backward Generation Algorithm velocity
% profiler for a fixed geometric path.
%
% Given a path that is already fixed, this builds a per-station velocity limit
% curve from load factor, stall and Mach limits, runs a full-thrust forward
% pass and an idle-plus-speedbrake backward pass, takes the minimum of the two
% against the limit curve, and then backs out the throttle, speed brake and
% angle of attack commands. A separate unclamped pass (V_reach) serves as the
% stall detector and does not feed back into the profile.
%
% Inputs:
%   x, y        : path coordinates at each station (m)
%   gam         : flight path angle at each station (rad)
%   kap         : path curvature at each station (1/m)
%   path_dderiv : second derivative of the path (accepted for the common
%                 calling signature; not used here)
%   dx          : arc length increment between stations (m)
%   p           : aircraft parameter struct (m, g0, s_ref, CD_brake,
%                 tau_brake_spool, thrust grid)
%   init        : initial state (v0, alpha0)
%   limits      : limit struct (V_ne, Mach_limit, CL_max_pos, CL_max_neg,
%                 n_work_max, n_work_min, v_stall, v_max)
%
% Outputs:
%   V_fin           : final velocity profile (m/s)
%   V_lim           : smoothed velocity limit curve, the ceiling (m/s)
%   Nz              : normal load factor along the profile (g)
%   eta_profile     : filtered throttle command in [0, 1]
%   brake_profile   : filtered speed brake command in [0, 1]
%   alpha_profile   : angle of attack along the profile (rad)
%   V_acc, V_dec    : forward and backward pass velocities (m/s)
%   V_min           : smoothed stall floor (m/s)
%   V_reach         : unclamped reachable velocity, the stall diagnostic (m/s)
%   kap_ceiling_pos : positive curvature ceiling at V_reach (1/m)
%   kap_floor_neg   : negative curvature floor at V_reach (1/m)
%   CL_req          : lift coefficient demanded by the geometry
%   alpha_req       : unclamped angle of attack demanded by the geometry (rad)
%   stall_mask      : true at stations where the geometry is unflyable
%   V_real          : speed trace flown by the REALIZED (filtered) commands;
%                     the consistent triple is (V_real, eta_profile,
%                     brake_profile) - integrating the dynamics with those
%                     commands reproduces V_real by construction. V_fin stays
%                     the planner's ideal reference; the gap between the two
%                     is the actuator-lag cost plus open-loop drift.
%
% Two globals control diagnostics: FBGA_DEBUG dumps intermediates into
% FBGA_DBG, and FBGA_PLOT enables the plotting block at the end.
    N = length(x);

    % --- 1. ATMOSPHERE ---
    T0 = 288.15; rho0 = 1.225;
    T = T0 - 0.0065 .* y;
    P_P0 = (1 - 0.0065 .* y ./ T0).^5.2558797;
    rho_vec = rho0 .* P_P0 .* (T0 ./ T);
    a_sound_vec = sqrt(1.4 * 287 * T);
    v_kin_max = min(limits.V_ne, limits.Mach_limit .* a_sound_vec);

    % --- 2. DYNAMIC LIMITS (V_lim & V_min) ---
    A_pos = 0.5 .* rho_vec .* p.s_ref .* limits.CL_max_pos - p.m .* kap;
    v_min_local = zeros(1, N);
    valid_pos = A_pos > 0;
    v_min_local(valid_pos) = sqrt((p.m * p.g0 .* cos(gam(valid_pos))) ./ A_pos(valid_pos));
    v_min_local(~valid_pos) = Inf;

    A_neg = 0.5 .* rho_vec .* p.s_ref .* limits.CL_max_neg - p.m .* kap;
    v_max_local = v_kin_max;
    valid_neg = A_neg > 0;
    v_max_local(valid_neg) = min(v_max_local(valid_neg), sqrt((p.m * p.g0 .* cos(gam(valid_neg))) ./ A_neg(valid_neg)));

    kap_pos_idx = kap > 0;
    nz_avail_pos = limits.n_work_max - cos(gam(kap_pos_idx));
    v_max_local(kap_pos_idx) = min(v_max_local(kap_pos_idx), sqrt(max(0, nz_avail_pos) .* p.g0 ./ kap(kap_pos_idx)));

    kap_neg_idx = kap < 0;
    nz_avail_neg = limits.n_work_min - cos(gam(kap_neg_idx));
    v_max_local(kap_neg_idx) = min(v_max_local(kap_neg_idx), sqrt(min(0, nz_avail_neg) .* p.g0 ./ kap(kap_neg_idx)));

    V_lim_raw = v_max_local;  V_min_raw = v_min_local;
    V_lim = smoothdata(V_lim_raw, 'gaussian', 10);  V_lim = min(V_lim, V_lim_raw);
    % Smoothing CANNOT be clipped the same way for the ceiling and the floor:
    % clipping the ceiling downwards is conservative, clipping the floor
    % downwards is not. Clipping the floor down would take it below its
    % physical value at the curvature apexes, and once the forward and backward
    % passes clamp onto that relaxed floor the profile settles a hair below the
    % raw floor, which an independent check reads as V/V_min < 1 (typically at
    % the exit apex, e.g. a spurious stall at V/Vmin = 0.999). So the floor is
    % never allowed below its raw value (max). An inverted band (floor above
    % ceiling, the numerical signature of a collapse point) is resolved by
    % lifting the ceiling rather than by relaxing the floor; a genuine
    % inversion is caught by the overspeed check, not by stall.
    V_min = smoothdata(V_min_raw, 'gaussian', 10);  V_min = max(V_min, V_min_raw);
    V_lim = max(V_lim, V_min);

    % --- 3. FORWARD PASS (FULL THRUST); the V_min floor applies here ---
    V_acc = zeros(1, N); V_acc(1) = init.v0;
    alpha_acc = zeros(1, N); alpha_acc(1) = init.alpha0;
    for i=1:N-1
        v = V_acc(i); mach = v / a_sound_vec(i); q = 0.5 * rho_vec(i) * v^2;
        CLa = (2.2371 + 0.34008 * mach - 0.2615 * mach^2 + 0.01085 * mach^3);   % per rad
        CD0 = 0.0065 - 0.0022187*mach - 0.01649*mach^2 + 0.043848*mach^3 - 0.028402*mach^4 + 0.005493*mach^5;
        n_req = (v^2 * kap(i) / p.g0) + cos(gam(i)); L_req = n_req * p.m * p.g0;
        T_max = thrust_lookup(p, mach, y(i));   % cached interpolant
        alpha_0 = alpha_acc(i);
        f_val = T_max * sin(alpha_0) + q * p.s_ref * CLa * alpha_0 - L_req;
        f_der = T_max * cos(alpha_0) + q * p.s_ref * CLa;
        alpha = alpha_0 - (f_val / f_der);
        alpha = max(limits.CL_max_neg/CLa, min(alpha, limits.CL_max_pos/CLa));
        CD = CD0 + CLa * alpha^2;
        accel = (T_max - q * p.s_ref * CD) / p.m - p.g0 * sin(gam(i));
        V_acc(i+1) = min(sqrt(max(v^2 + 2 * accel * dx(i), V_min(i+1)^2)), V_lim(i+1));
        alpha_acc(i+1) = alpha;
    end

    % ====================================================================
    % --- 3b. STALL DETECTION: UNCLAMPED REACHABLE SPEED -----------------
    %   A separate, independent diagnostic block. It does NOT touch the
    %   V_acc profile. Here alpha is clamped at the PHYSICAL limit
    %   (CL_max/CLa) but there is NO lower (V_min) clamp, so this pass sees
    %   the true reachable speed.
    % ====================================================================
    V_reach   = zeros(1, N);  V_reach(1) = init.v0;
    alpha_req = zeros(1, N);            % alpha requested by Newton (unclamped)
    CL_req    = zeros(1, N);            % C_L demanded by the geometry
    for i = 1:N-1
        v = V_reach(i); mach = v / a_sound_vec(i); q = 0.5 * rho_vec(i) * v^2;
        CLa = max(0.1, 2.2371 + 0.34008*mach - 0.2615*mach^2 + 0.01085*mach^3);   % per rad, guarded positive
        CD0 = 0.0065 - 0.0022187*mach - 0.01649*mach^2 + 0.043848*mach^3 - 0.028402*mach^4 + 0.005493*mach^5;
        n_req = v^2 * kap(i) / p.g0 + cos(gam(i)); L_req = n_req * p.m * p.g0;
        T_max = thrust_lookup(p, mach, y(i));   % cached interpolant

        a0 = alpha_req(max(1,i-1));                          % warm start
        fv = T_max*sin(a0) + q*p.s_ref*CLa*a0 - L_req;
        fd = T_max*cos(a0) + q*p.s_ref*CLa;
        alpha_req(i) = a0 - fv/fd;                           % unclamped: the stall indicator
        CL_req(i)    = L_req / (q * p.s_ref);                % == n_req*m*g/(q*S)

        a_max = limits.CL_max_pos / CLa;                     % physical upper clamp (+CL_max)
        a_min = limits.CL_max_neg / CLa;                     % physical lower clamp (-CL_max)
        alpha = max(a_min, min(alpha_req(i), a_max));

        CD = CD0 + CLa*alpha^2;
        accel = (T_max - q*p.s_ref*CD)/p.m - p.g0*sin(gam(i));
        V_reach(i+1) = min( sqrt(max(v^2 + 2*accel*dx(i), 1)), V_lim(i+1) );   % NO lower clamp
    end
    % last station
    v = V_reach(N); mach = v/a_sound_vec(N); q = 0.5*rho_vec(N)*v^2;
    CLa = max(0.1, 2.2371 + 0.34008*mach - 0.2615*mach^2 + 0.01085*mach^3);
    CL_req(N) = (v^2*kap(N)/p.g0 + cos(gam(N)))*p.m*p.g0/(q*p.s_ref);
    alpha_req(N) = CL_req(N)/CLa;

    % --- ANALYTIC STALL CEILING/FLOOR (exact, cos(gamma) INCLUDED) ---
    kap_ceiling_pos = (rho_vec.*p.s_ref.*limits.CL_max_pos)./(2*p.m) - p.g0.*cos(gam)./(V_reach.^2);
    kap_floor_neg   = (rho_vec.*p.s_ref.*limits.CL_max_neg)./(2*p.m) - p.g0.*cos(gam)./(V_reach.^2);

    % --- STALL MASKS (three equivalent routes) ---
    stall_pull = (kap > 0) & (kap > kap_ceiling_pos);    % positive stall
    stall_push = (kap < 0) & (kap < kap_floor_neg);      % negative stall
    stall_mask = stall_pull | stall_push;
    stall_CL   = (CL_req > limits.CL_max_pos) | (CL_req < limits.CL_max_neg);   % equivalent check
    stall_Vmin = (V_reach < V_min) & isfinite(V_min);                          % equivalent check

    % --- REPORT + CONSISTENCY CHECK OF THE THREE DETECTORS ---
    stall_idx = find(stall_mask);
    if isempty(stall_idx)
        % no stall detected, nothing to report
    else
        i1 = stall_idx(1);
        agree_CL   = isequal(stall_pull | stall_push, stall_CL);
        agree_Vmin = isequal(stall_pull, stall_Vmin & (kap>0));
        fprintf('   Detector consistency  kappa>ceiling==C_L>lim: %d   kappa>ceiling==V_reach<V_min: %d\n', ...
            agree_CL, agree_Vmin);
    end
    % ====================================================================

    % --- 4. BACKWARD PASS (IDLE) ---
    V_dec = zeros(1, N); V_dec(end) = V_acc(end);
    alpha_dec = zeros(1, N); alpha_dec(end) = alpha_acc(end);
    for i=N:-1:2
        v = V_dec(i); mach = v / a_sound_vec(i); q = 0.5 * rho_vec(i) * v^2;
        CLa = (2.2371 + 0.34008 * mach - 0.2615 * mach^2 + 0.01085 * mach^3);   % per rad
        CD0 = 0.0065 - 0.0022187*mach - 0.01649*mach^2 + 0.043848*mach^3 - 0.028402*mach^4 + 0.005493*mach^5;
        n_req = (v^2 * kap(i) / p.g0) + cos(gam(i)); L_req = n_req * p.m * p.g0;
        alpha = L_req / (q * p.s_ref * CLa);
        alpha = max(limits.CL_max_neg/CLa, min(alpha, limits.CL_max_pos/CLa));
        CD = CD0 + CLa * alpha^2 + p.CD_brake;
        decel = (-q * p.s_ref * CD) / p.m - p.g0 * sin(gam(i));
        V_dec(i-1) = min(sqrt(max(v^2 - 2 * decel * dx(i-1), V_min(i-1)^2)), V_lim(i-1));
        alpha_dec(i-1) = alpha;
    end

    % --- 5. OPTIMAL SPEED + RAW COMMANDS ---
    V_optimal = zeros(1, N);
    for i = 1:N, V_optimal(i) = min([V_acc(i), V_dec(i), V_lim(i)]); end
    % A hot initial state is silently CLIPPED here: if V_dec(1) < v0 the
    % backward pass says no amount of braking from station 1 makes the
    % downstream constraints, and min() simply starts the profile below the
    % speed the aircraft actually arrives with. The planned profile then
    % contradicts the real flight from the first station on (V_real exposes
    % the gap). Normally the ELIM-3 screen or the launch brake-prepend keeps
    % such states out; warn so a caller that bypasses those screens still
    % sees it - per repo convention the token is machine-checked via lastwarn.
    if V_optimal(1) < init.v0 - 0.5
        warning('INFEASIBLE_IC_ENERGY: the initial speed exceeds the backward-pass ceiling (v0=%.1f > %.1f m/s); the profile was clipped at entry, so a real flight cannot hold it.', ...
                init.v0, V_optimal(1));
    end
    eta_cmd = zeros(1, N); brake_cmd = zeros(1, N);

    global FBGA_DEBUG FBGA_DBG FBGA_PLOT
    if ~isempty(FBGA_DEBUG) && FBGA_DEBUG
        FBGA_DBG.x=x; FBGA_DBG.y=y; FBGA_DBG.kap=kap; FBGA_DBG.gam=gam; FBGA_DBG.dx=dx;
        FBGA_DBG.V_lim_raw=V_lim_raw; FBGA_DBG.V_lim=V_lim; FBGA_DBG.V_min_raw=V_min_raw; FBGA_DBG.V_min=V_min;
        FBGA_DBG.v_kin_max=v_kin_max; FBGA_DBG.V_acc=V_acc; FBGA_DBG.V_dec=V_dec; FBGA_DBG.V_optimal=V_optimal;
        FBGA_DBG.V_reach=V_reach; FBGA_DBG.stall_mask=stall_mask; FBGA_DBG.init_v0=init.v0;
    end

    % The boundary arc is the velocity ceiling V_lim itself, whichever branch
    % binds at the station (load-factor, negative-CL, Mach or V_ne). Riding it
    % demands dv/ds = dV_lim/ds, not dv/ds = 0; the two coincide only where the
    % ceiling is locally level. The profile rides the SMOOTHED, clamped
    % ceiling, so the correct slope is the discrete slope of that curve, taken
    % in the v^2 form the pass integrator uses (v_{i+1}^2 = v_i^2 + 2*a*ds):
    % commands recovered from this acceleration reproduce the ceiling exactly,
    % station to station. Off-arc neighbours must not leak into the
    % difference: forward difference along the arc, backward at the exit
    % station, zero at an isolated tangency (a smooth apex is level to first
    % order, so zero is exact there).
    tol = 1e-2; idx_lim = abs(V_optimal - V_lim) < tol;
    a_ceil = zeros(1, N);
    for i = 1:N
        if ~idx_lim(i), continue; end
        if i < N && idx_lim(i+1)
            a_ceil(i) = (V_lim(i+1)^2 - V_lim(i)^2) / (2 * dx(i));
        elseif i > 1 && idx_lim(i-1)
            a_ceil(i) = (V_lim(i)^2 - V_lim(i-1)^2) / (2 * dx(i-1));
        end
    end
    for i = 1:N
        if idx_lim(i)
            v_l = V_optimal(i); h_l = y(i); gm_l = gam(i);
            nz_l = (v_l^2 * kap(i) / p.g0) + cos(gm_l);
            a_l = a_sound_vec(i); rho_l = rho_vec(i); m_l = v_l / a_l; q_l = 0.5 * rho_l * v_l^2;
            CLa_l = (2.2371 + 0.34008*m_l - 0.2615*m_l^2 + 0.01085*m_l^3);          % per rad
            CD0_l = 0.0065 - 0.0022187*m_l - 0.01649*m_l^2 + 0.043848*m_l^3 - 0.028402*m_l^4 + 0.005493*m_l^5;
            T_max_l = thrust_lookup(p, m_l, h_l);   % cached interpolant
            L_req = nz_l * p.m * p.g0;

            % Tangential residual that riding the ceiling demands. Same
            % arc-length form the two passes integrate, so a_ceil = 0 recovers
            % the pure force balance:  T*cos(alpha) - D = R_tan.
            R_tan = p.m * (a_ceil(i) + p.g0 * sin(gm_l));

            % alpha is not a free control, it is fixed algebraically by the
            % lift identity; but that identity carries T*sin(alpha), so alpha
            % and eta close on each other. With sin(alpha) ~ alpha the identity
            % inverts to alpha = L_req/(eta*T_max + B), and substituting it into
            % the tangential balance collapses the pair to ONE cubic in
            % u = eta*T_max + B:
            %     u^3 - C*u^2 - B*L_req^2 = 0,     C = B + P + R_tan
            % g(0) = -B*L_req^2 < 0 and g'(u) = u(3u - 2C), so exactly one
            % positive real root exists: no root selection, no initial guess, no
            % iteration. The two saturation tests below are the exact sign
            % conditions g(B) > 0 and g(A+B) < 0, so the three branches
            % partition the station set with no overlap.
            B_l = q_l * p.s_ref * CLa_l;      % lift-curve slope, force units
            P_l = q_l * p.s_ref * CD0_l;      % parasite drag
            al_idle = L_req / B_l;                        % alpha at idle
            al_full = L_req / (T_max_l + B_l);            % alpha at full thrust

            if R_tan < -(P_l + B_l*al_idle^2)
                % Idle alone overshoots the ceiling, so the brake carries the
                % balance. With T = 0 the lift identity gives alpha outright and
                % the brake follows in closed form: no cubic needed.
                al = max(limits.CL_max_neg/CLa_l, min(al_idle, limits.CL_max_pos/CLa_l));
                d_sb = (-R_tan - P_l - B_l*al^2) / (q_l * p.s_ref * p.CD_brake);
                eta_cmd(i) = 0; brake_cmd(i) = max(0, min(d_sb, 1));
            elseif T_max_l < R_tan + P_l + B_l*al_full^2
                % Full thrust cannot hold the ceiling: the station is thrust
                % limited, which is exactly the forward pass regime.
                eta_cmd(i) = 1; brake_cmd(i) = 0; al = al_full;
            else
                % Interior throttle. Cardano on the single positive root; the
                % discriminant is positive here because the brake test above
                % already excluded the region where C could turn negative.
                C_l = B_l + P_l + R_tan;
                BL2 = B_l * L_req^2;
                h_l = C_l^3/27 + BL2/2;
                disc = BL2 * (C_l^3/27 + BL2/4);
                sq = sqrt(max(disc, 0));
                % nthroot, NOT ^(1/3): the second radicand is routinely negative
                % and the principal complex root would silently poison eta.
                u_l = C_l/3 + nthroot(h_l + sq, 3) + nthroot(h_l - sq, 3);
                u_l = u_l - (u_l^3 - C_l*u_l^2 - BL2) / max(3*u_l^2 - 2*C_l*u_l, eps);   % one Newton polish
                eta_cmd(i) = max(0, min((u_l - B_l) / T_max_l, 1));
                brake_cmd(i) = 0;
                al = L_req / u_l;
            end
        elseif V_optimal(i) == V_acc(i)
            eta_cmd(i) = 1; brake_cmd(i) = 0;
        else
            eta_cmd(i) = 0; brake_cmd(i) = 1;
        end
    end

    if ~isempty(FBGA_DEBUG) && FBGA_DEBUG
        % Raw commands, before the PT1 lag of section 6 blurs them.
        FBGA_DBG.eta_cmd=eta_cmd; FBGA_DBG.brake_cmd=brake_cmd;
        FBGA_DBG.v_kin_max=v_kin_max; FBGA_DBG.a_ceil=a_ceil; FBGA_DBG.idx_lim=idx_lim;
    end

    % --- 6. ACTUATOR LAG: SAFE-SIDE ANTICIPATION + EXACT PT1 INVERSION ---
    % Replaces the look-ahead PT1, which had two defects. (1) Its window,
    % 3*tau * tau * v, carried units of seconds where a dimensionless factor
    % was intended, so at tau = 0.2 the anticipation was five times shorter
    % than the nominal three time constants and the brake arrived late.
    % (2) The window was symmetric: it advanced throttle-up as eagerly as
    % brake-up. Advancing a DECELERATING edge is conservative (the aircraft
    % reaches the next limit slower); advancing an ACCELERATING edge pushes
    % the profile through the ceiling it is still riding. Hence one-sided
    % anticipation: eta takes the window minimum, brake the window maximum,
    % so decelerating edges move early and accelerating edges stay put.
    %
    % The PT1 is then inverted station by station: command the value that
    % lands the actuator state exactly on the target one station ahead,
    % clamped to [0,1]. Wherever the clamp is inactive the realized state
    % EQUALS the target - in particular along ceiling arcs, where the target
    % is the interior cubic solution - and wherever it saturates the actuator
    % moves at its physical maximum rate, for which the one-sided window has
    % already provided a head start. The window is ONE time constant: that is
    % where the force-impulse lost to the exponential tail after a step is
    % repaid by the early start, so the velocity error integrates to zero
    % across the edge. A longer window erodes the interior arc values it is
    % protecting (the ceiling arcs are themselves only a few time constants
    % long) and buys vanishing safety at a linear fidelity cost. eta_smooth
    % and brake_smooth below are the REALIZED actuator states under this
    % commanding, so everything downstream stays physically achievable.
    tau = p.tau_brake_spool;
    if length(dx) > 1, m_dx = mean(dx); else, m_dx = dx; end
    eta_tgt = eta_cmd; brake_tgt = brake_cmd;
    for i = 1:N-1
        n_adv = min(N - i, round(max(V_optimal(i), 1) * tau / m_dx));
        if n_adv > 0
            eta_tgt(i)   = min(eta_cmd(i:i+n_adv));
            brake_tgt(i) = max(brake_cmd(i:i+n_adv));
        end
    end
    eta_smooth = zeros(1, N); brake_smooth = zeros(1, N);
    eta_smooth(1) = eta_tgt(1); brake_smooth(1) = brake_tgt(1);
    for i = 2:N
        dt = dx(i-1) / max(V_optimal(i), 1);
        a_f = 1 - exp(-dt / tau);
        c_e = eta_smooth(i-1)   + (eta_tgt(i)   - eta_smooth(i-1))   / a_f;
        c_b = brake_smooth(i-1) + (brake_tgt(i) - brake_smooth(i-1)) / a_f;
        c_e = min(1, max(0, c_e)); c_b = min(1, max(0, c_b));
        eta_smooth(i)   = eta_smooth(i-1)   + a_f * (c_e - eta_smooth(i-1));
        brake_smooth(i) = brake_smooth(i-1) + a_f * (c_b - brake_smooth(i-1));
    end

    % --- 6b. REALIZED SPEED TRACE ---
    % One forward integration with the realized actuator states, so the
    % output triple (V_real, eta_profile, brake_profile) satisfies the
    % point-mass dynamics by construction. Deviations from V_fin are NOT
    % clamped away here - the trace exists precisely to expose them. Small
    % angle model, matching the command extraction above.
    V_real = zeros(1, N); V_real(1) = init.v0;
    for i = 1:N-1
        v = V_real(i); mach = v / a_sound_vec(i); q = 0.5 * rho_vec(i) * v^2;
        CLa = max(0.1, 2.2371 + 0.34008*mach - 0.2615*mach^2 + 0.01085*mach^3);
        CD0 = 0.0065 - 0.0022187*mach - 0.01649*mach^2 + 0.043848*mach^3 - 0.028402*mach^4 + 0.005493*mach^5;
        L_req = (v^2 * kap(i) / p.g0 + cos(gam(i))) * p.m * p.g0;
        T_max = thrust_lookup(p, mach, y(i));   % cached interpolant
        et = eta_smooth(i); sb = brake_smooth(i);
        if et > 1e-12
            al = L_req / (et*T_max + q*p.s_ref*CLa);
        else
            al = L_req / (q*p.s_ref*CLa);
        end
        al = max(limits.CL_max_neg/CLa, min(al, limits.CL_max_pos/CLa));
        accel = (et*T_max - q*p.s_ref*(CD0 + CLa*al^2 + sb*p.CD_brake)) / p.m - p.g0*sin(gam(i));
        V_real(i+1) = sqrt(max(v^2 + 2*accel*dx(i), 1));
    end

    % --- 7. FINAL PASS: ALPHA ---
    % Solved at the REALIZED speed and the realized throttle, so the alpha
    % output belongs to the same flight as (V_real, eta, brake). Previously it
    % mixed the ideal speed with the filtered throttle in one formula.
    alpha_final = zeros(1, N); alpha_final(1) = alpha_acc(1);
    for i = 1:N
        v = V_real(i); mach = v / a_sound_vec(i); q = 0.5 * rho_vec(i) * v^2;
        CLa = (2.2371 + 0.34008*mach - 0.2615*mach^2 + 0.01085*mach^3);             % per rad
        n_req = (v^2 * kap(i) / p.g0) + cos(gam(i)); L_req = n_req * p.m * p.g0;
        T_max = thrust_lookup(p, mach, y(i));   % cached interpolant
        T_curr = eta_smooth(i) * T_max;
        alpha_0 = alpha_final(max(1, i-1));
        f_val = T_curr * sin(alpha_0) + q * p.s_ref * CLa * alpha_0 - L_req;
        f_der = T_curr * cos(alpha_0) + q * p.s_ref * CLa;
        alpha = alpha_0 - (f_val / f_der);
        alpha_final(i) = max(limits.CL_max_neg/CLa, min(alpha, limits.CL_max_pos/CLa));
    end

    % --- 8. OUTPUT ASSIGNMENT ---
    V_fin = V_optimal;
    Nz = (V_fin.^2 .* kap ./ p.g0) + cos(gam);
    eta_profile = eta_smooth; brake_profile = brake_smooth; alpha_profile = alpha_final;

    % The plotting block below is OFF BY DEFAULT and is enabled through the
    % FBGA_PLOT global. Drawing two figures per solve would slow batch and
    % Monte Carlo runs down badly. The numerical outputs assigned just above
    % are NOT AFFECTED either way.
    % To enable:  global FBGA_PLOT; FBGA_PLOT = true;
    if ~isempty(FBGA_PLOT) && FBGA_PLOT
    n_z_bound_pos = min(limits.n_work_max, (0.5 .* rho_vec .* V_fin.^2 .* p.s_ref .* limits.CL_max_pos) ./ (p.m * p.g0));
    n_z_bound_neg = max(limits.n_work_min, (0.5 .* rho_vec .* V_fin.^2 .* p.s_ref .* limits.CL_max_neg) ./ (p.m * p.g0));
    % --- PLOTTING ---
    V_acc_neq_line_idx = V_acc ~= V_fin;
    V_acc_eq_line_idx  = V_acc == V_fin;
    V_dec_neq_line_idx = V_dec ~= V_fin;
    V_dec_eq_line_idx  = V_dec == V_fin;
    V_acc_plot = zeros(1, length(V_fin));
    V_dec_plot = zeros(1, length(V_fin));
    V_acc_plot(V_acc_eq_line_idx) = V_fin(V_acc_eq_line_idx);
    V_acc_plot(V_acc_neq_line_idx) = NaN;
    V_dec_plot(V_dec_eq_line_idx) = V_fin(V_dec_eq_line_idx);
    V_dec_plot(V_dec_neq_line_idx) = NaN;

    fig6 = figure("Color", "w",'Position', [100 50 600 600], "Name", "6 : Velocity Profile Optimization");
    subplot(4, 1, 1);
    plot(x, V_lim, 'r--', 'LineWidth', 3.5);hold on;grid on;
    xlabel("range [m]", "FontSize", 13);ylabel("Velocity [m/s]", "FontSize", 13);
    title("\textbf{Velocity Limit Curve}", "FontSize", 15, "Interpreter", "latex");
    legend("$v_{lim}$", "FontSize", 11, "Location", "best", "Interpreter", "latex");

    subplot(4, 1, 2);
    plot(x, V_lim, 'r--', 'LineWidth', 2.5);hold on;grid on;
    plot(x, V_acc, 'Color', 'blue', 'LineWidth', 3.5);
    xlabel("range [m]", "FontSize", 13);ylabel("Velocity [m/s]", "FontSize", 13);
    title("\textbf{Full Thrust Forward Integration}", "FontSize", 15, "Interpreter", "latex");
    legend("$v_{lim}$", "$v_{acc}$", "FontSize", 11, "Location", "best", "Interpreter", "latex");
    ylim([limits.v_stall limits.V_ne + 20]);

    subplot(4, 1, 3);
    plot(x, V_lim, 'r--', 'LineWidth', 2.5);hold on;grid on;
    plot(x, V_dec_plot, 'Color', [0.8 0.5 0.0], 'LineWidth', 3.5);
    plot(x, V_acc_plot, 'Color', 'blue', 'LineWidth', 2.0);
    plot(x(V_acc_neq_line_idx), V_acc(V_acc_neq_line_idx), "LineStyle", "--", 'Color', 'blue', 'LineWidth', 2.0, "HandleVisibility", "off");
    xlabel("range [m]", "FontSize", 13);ylabel("Velocity [m/s]", "FontSize", 13);
    title("\textbf{Idle Thrust Backward Integration}", "FontSize", 15, "Interpreter", "latex");
    legend("$v_{lim}$", "$v_{dec}$", "$v_{acc}$", "FontSize", 11, "Location", "best", "Interpreter", "latex");
    ylim([limits.v_stall limits.V_ne + 20]);

    subplot(4, 1, 4);
    plot(x, eta_profile, 'Color', 'b', 'LineWidth', 2.5);hold on;grid on;
    plot(x, brake_profile, 'Color', 'r', 'LineWidth', 2.0, 'LineStyle', '-.');
    yline(0, 'k:', 'LineWidth', 1.5, 'HandleVisibility','off');
    yline(1, 'k:', 'LineWidth', 1.5, 'HandleVisibility','off');
    xlabel("range [m]", "FontSize", 13);ylabel("Control Setting", "FontSize", 13);
    title("\textbf{Throttle and Speed Brake Profiles}", "FontSize", 15, "Interpreter", "latex");
    legend('Throttle $\eta$', 'Speed Brake $\delta_{brake}$', 'Location', 'best', 'FontSize', 11, "Interpreter", "latex");
    ylim([-0.1 1.1]);

    figure('Color', 'w', 'Name', 'Dynamic Load Factor Profile');
    plot(x, n_z_bound_pos, 'r--', 'LineWidth', 2.0); hold on; grid on;
    plot(x, n_z_bound_neg, 'r--', 'LineWidth', 2.0);
    plot(x, Nz, 'b', 'LineWidth', 2.5);
    x_patch = [x, fliplr(x)];
    y_patch = [n_z_bound_neg, fliplr(n_z_bound_pos)];
    patch(x_patch, y_patch, 'r', 'FaceAlpha', 0.05, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    xlabel('Downrange Distance [m]', 'Interpreter', 'latex', 'FontSize', 12);
    ylabel('Normal Load Factor $n_z$ [g]', 'Interpreter', 'latex', 'FontSize', 12);
    title('\textbf{Dynamically Constrained Structural Load Profile}', 'Interpreter', 'latex', 'FontSize', 14);
    legend('Dynamic $n_z$ Boundaries', 'Required $n_z$', 'Interpreter', 'latex', 'Location', 'best');
    ylim([limits.n_work_min - 0.5, limits.n_work_max + 0.5]);
    end   % end of the FBGA_PLOT guard
end