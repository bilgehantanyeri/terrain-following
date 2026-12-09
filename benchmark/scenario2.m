% =========================================================================
% SCENARIO 2: PURE NLP BASELINE (UNIFORM X NODES, COUPLED Y + VELOCITY)
% =========================================================================
% The x coordinates of the control points are FIXED on a uniform grid; the NLP
% solves the node altitudes and the velocity/control profile SIMULTANEOUSLY.
% This measures the value of the node PLACEMENT decisions made by the
% proposed method.
%
% See the header of scenario1.m for the requirements and for the conventions
% shared by all three scenario scripts. The dynamic (speed dependent) nz
% bounds are enforced here in both directions, positive and negative lift
% limit alike.

clear; clc; close all;
import casadi.*
set(groot, 'defaultTextInterpreter', 'latex');
set(groot, 'defaultAxesTickLabelInterpreter', 'latex');
set(groot, 'defaultLegendInterpreter', 'latex');

global TF_REACH; TF_REACH = 1;

% --- USER CONFIGURATION (plot target, batch toggle, stall curve mode) ---
PLOT_TERRAIN       = 8;          % Representative terrain depicted in Fig. 8(a)-(c)
RUN_ALL_TERRAINS   = true;       % true: all 20 terrains (Table 2); false: PLOT_TERRAIN only
USE_1G_STALL_FLOOR = true;       % true: 1-g stall floor v_stall(y); false: curvature-coupled v_min(x) (NLP path)
OUT_PNG            = 'scenario2_v2_1.png';

% --- ROBUST PATH RESOLUTION ---
script_dir = fileparts(mfilename('fullpath'));
if isempty(script_dir), script_dir = pwd; end
if exist(fullfile(script_dir, 'decoupled_optimizer.m'), 'file')
    addpath(script_dir);
    if exist(fullfile(script_dir, 'utils'), 'dir'), addpath(fullfile(script_dir, 'utils')); end
else
    parent_dir = fileparts(script_dir);
    if exist(parent_dir, 'dir'), addpath(parent_dir); end
    if exist(fullfile(parent_dir, 'utils'), 'dir'), addpath(fullfile(parent_dir, 'utils')); end
end

%% 1. PHYSICAL PARAMETERS AND LIMITS (identical to the repository convention)
params.g0 = 9.81; params.m = 16329.32532; params.s_ref = 46.50;
params.CD_brake = 0.02; params.tau_brake_spool = 0.2;
params.m_to_ft = 1/0.3048; params.ft_to_m = 0.3048;

ft_to_m = 0.3048; lbf_to_N = 4.44822;
M_axis   = [0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4, 1.6, 1.8];
h_m_axis = [0, 5, 10, 15, 20, 25, 30, 40, 50, 70] * 1000 * ft_to_m;
T_lbf_grid_k = [                        % ROWS = Mach, COLUMNS = altitude
  24.2, 0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0,  0.0;
  28.0, 24.6, 21.1, 18.1, 15.2, 12.8, 10.7, 0.0,  0.0,  0.0;
  28.3, 25.2, 21.9, 18.7, 15.9, 13.4, 11.2, 7.3,  4.4,  0.0;
  30.8, 27.2, 23.8, 20.5, 17.3, 14.7, 12.3, 8.1,  4.9,  0.0;
  34.5, 30.3, 26.6, 23.2, 19.8, 16.8, 14.1, 9.4,  5.6,  1.1;
  37.9, 34.3, 30.4, 26.8, 23.3, 19.8, 16.8, 11.2, 6.8,  1.4;
  36.1, 38.0, 34.9, 31.3, 27.3, 23.6, 20.1, 13.4, 8.3,  1.7;
  0.0,  36.6, 38.5, 36.1, 31.6, 28.1, 24.2, 16.2, 10.0, 2.2;
  0.0,  0.0,  0.0,  38.7, 35.7, 32.0, 28.1, 19.3, 11.9, 2.9;
  0.0,  0.0,  0.0,  0.0,  0.0,  34.6, 31.1, 21.7, 13.3, 3.1
];
params.thrust.M_axis   = M_axis;
params.thrust.h_m_axis = h_m_axis;
params.thrust.T_N_grid = T_lbf_grid_k' * 1000 * lbf_to_N;      % [altitude x Mach]
T_hM = T_lbf_grid_k.' * 1000 * lbf_to_N;                       % [h x M]
func_Tmax = casadi.interpolant('Tmax', 'linear', {h_m_axis, M_axis}, T_hM(:));  % column-major [n_h x n_M]

limits.nz_min = -2.5;      limits.nz_max = 4.0;
limits.n_work_min = -2.5;  limits.n_work_max = 4.0;
limits.n_limit_min = -3;   limits.n_limit_max = 7.33;
limits.v_stall = 80;  limits.v_max = 310;  limits.V_ne = 450;
limits.Mach_limit = 0.95;
limits.CL_max_pos = 0.9;  limits.CL_max_neg = -0.55;
limits.gamma_max = deg2rad(35);  limits.gamma_min = deg2rad(-22.5);
limits.h_safe = 50;

% Coupled objective weights (terrain proximity + flight time)
phi = 0.6;  w1 = 1e-7;

%% 2. CASADI: ALPHA ROOTFINDER (ISA troposphere)
N = 401;
sym_alpha = SX.sym('alpha'); sym_h = SX.sym('h'); sym_v = SX.sym('v');
sym_gam = SX.sym('gam'); sym_kap = SX.sym('kap'); sym_eta = SX.sym('eta');

sym_T    = 288.15 - 0.0065 * sym_h;
sym_rho  = 1.225 * (1 - 0.0065 * sym_h / 288.15)^5.2558797 * (288.15 / sym_T);
sym_a    = sqrt(1.4 * 287 * sym_T);
sym_Mach = sym_v / sym_a;
sym_q    = 0.5 * sym_rho * sym_v^2;

sym_Tmax    = func_Tmax([sym_h; sym_Mach]);
sym_Thrust  = sym_eta * sym_Tmax;
sym_CLalpha = 2.2371 + 0.34008*sym_Mach - 0.2615*sym_Mach^2 + 0.01085*sym_Mach^3;
sym_Lift    = sym_q * params.s_ref * sym_CLalpha * sym_alpha;

residual = sym_Lift + sym_Thrust*sin(sym_alpha) ...
         - params.m*params.g0*cos(sym_gam) - params.m*sym_v^2*sym_kap;
p_vec = [sym_h; sym_v; sym_gam; sym_kap; sym_eta];
opts_rf = struct('abstol', 1e-8, 'print_iteration', false);
alpha_solver = rootfinder('alpha_solver', 'newton', ...
    struct('x', sym_alpha, 'p', p_vec, 'g', residual), opts_rf);
alpha_solver_map = alpha_solver.map(N);

%% 3. TERRAIN DATA AND STORAGE
x_span = [0, 10000];
x_grid = linspace(x_span(1), x_span(2), N);

mat_candidates = { ...
    fullfile(script_dir, 'downRangeVsMaxElev_20.mat'), ...
    fullfile(fileparts(script_dir), 'downRangeVsMaxElev_20.mat'), ...
    which('downRangeVsMaxElev_20.mat') ...
};
mat_file = '';
for ii = 1:numel(mat_candidates)
    if ~isempty(mat_candidates{ii}) && exist(mat_candidates{ii}, 'file')
        mat_file = mat_candidates{ii};
        break;
    end
end
if isempty(mat_file)
    error('scenario2:MissingTerrainData', ...
        'downRangeVsMaxElev_20.mat not found in script dir, parent dir, or MATLAB path.');
end
S = load(mat_file, 'rangeCenters', 'maxElev');
num_terrains = size(S.maxElev, 2);

if PLOT_TERRAIN < 1 || PLOT_TERRAIN > num_terrains
    error('scenario2:InvalidPlotTerrain', 'PLOT_TERRAIN=%d out of range [1, %d].', PLOT_TERRAIN, num_terrains);
end
if RUN_ALL_TERRAINS
    terrain_list = 1:num_terrains;
else
    terrain_list = PLOT_TERRAIN;
end

FBGA_time_all = nan(num_terrains, 1);  NLP_time_all = nan(num_terrains, 1);
FBGA_prox_all = nan(num_terrains, 1);  NLP_prox_all = nan(num_terrains, 1);
FBGA_cost_all = nan(num_terrains, 1);  NLP_cost_all = nan(num_terrains, 1);
FBGA_cpu_all  = nan(num_terrains, 1);  NLP_cpu_all  = nan(num_terrains, 1);
NLP_conv_all  = false(num_terrains, 1);
NLP_iter_all  = nan(num_terrains, 1);

P_target = [];
P_last   = [];

%% 4. BATCH RUN OVER THE TERRAINS
for k = terrain_list
    fprintf('\n>>> Scenario 2, terrain %d / %d <<<\n', k, num_terrains);
    y_data = interp1(S.rangeCenters(:, k), S.maxElev(:, k), x_grid, 'linear', 'extrap');

    initial_state.x = 0;
    initial_state.y = y_data(1) + 250;
    initial_state.gamma_rad = deg2rad(5.0);
    initial_state.v0 = 170;
    initial_state.alpha0 = deg2rad(2.86);

    % --- 4.1 FBGA SOLUTION ---
    tic;
    [FinalPath, Prof, CP] = decoupled_optimizer(x_grid, y_data, limits, initial_state, params);
    FBGA_cpu_all(k) = toc;
    if isempty(FinalPath)
        warning('Terrain %d: FBGA infeasible (%s); terrain skipped.', k, lastwarn());
        continue;
    end
    cp_x_fbga = CP(1, :);  cp_y_fbga = CP(2, :);
    n_ctrl = numel(cp_x_fbga);
    [~, gamma_sp, ~] = calc_derivatives(FinalPath.x, FinalPath.y);

    path_y        = interp1(FinalPath.x, FinalPath.y, x_grid, 'linear', 'extrap');
    path_gamma1   = interp1(FinalPath.x, gamma_sp,   x_grid, 'linear', 'extrap');
    v_fbga        = interp1(FinalPath.x, Prof.V_final,          x_grid, 'linear', 'extrap');
    eta_fbga      = interp1(FinalPath.x, Prof.throttle_setting, x_grid, 'linear', 'extrap');
    delta_sb_fbga = interp1(FinalPath.x, Prof.speed_brake,      x_grid, 'linear', 'extrap');
    alpha_fbga    = interp1(FinalPath.x, Prof.angle_of_attack,  x_grid, 'linear', 'extrap');
    nz_fbga       = interp1(FinalPath.x, Prof.Nz,               x_grid, 'linear', 'extrap');

    fbga_term_time = phi ./ (v_fbga .* cos(path_gamma1));
    fbga_term_terr = (1 - phi) * (path_y - y_data).^2 * w1;
    FBGA_time_all(k) = trapz(x_grid, 1 ./ (v_fbga .* cos(path_gamma1)));
    FBGA_prox_all(k) = trapz(x_grid, fbga_term_terr);
    FBGA_cost_all(k) = trapz(x_grid, fbga_term_terr + fbga_term_time);

    % --- 4.2 UNIFORMLY SPACED X NODES: CONSTANT SPLINE MATRICES ---
    % The x nodes never move, so the basis matrices can be built once per
    % terrain and reused as constants inside the NLP.
    k_deg = 4; order = k_deg + 1;
    cp_x_fixed = linspace(x_span(1), x_span(2), n_ctrl)';
    dists = diff(cp_x_fixed);
    t_knot = [0; cumsum(dists)/sum(dists)];
    % Averaged interior knots over a clamped knot vector (de Boor averaging)
    ik = zeros(1, n_ctrl - 1 - k_deg);
    for j = 1:(n_ctrl - 1 - k_deg)
        ik(j) = mean(t_knot(j+1:j+k_deg));
    end
    knots_u = [zeros(1, k_deg+1), ik, ones(1, k_deg+1)];
    uu_eval = linspace(0, 1, N)';
    [M0_c, M1_c, M2_c] = local_bspline_matrices(knots_u, uu_eval, order);

    Sx_const   = M0_c * cp_x_fixed;
    Sxp_const  = M1_c * cp_x_fixed;
    Sxpp_const = M2_c * cp_x_fixed;
    dx_const   = Sx_const(2:end) - Sx_const(1:end-1);

    % --- 4.3 CASADI NLP: Y NODES + VELOCITY/CONTROLS SIMULTANEOUSLY ---
    opti = casadi.Opti();
    C_y_var          = opti.variable(n_ctrl, 1);
    V_vec            = opti.variable(N, 1);
    Eta_vec          = opti.variable(N, 1);
    Eta_cmd_vec      = opti.variable(N, 1);
    Delta_sb_vec     = opti.variable(N, 1);
    Delta_sb_cmd_vec = opti.variable(N, 1);

    Sy_vec   = M0_c * C_y_var;
    Syp_vec  = M1_c * C_y_var;
    Sypp_vec = M2_c * C_y_var;

    path_gamma = atan2(Syp_vec, Sxp_const);
    path_kappa = (Sxp_const .* Sypp_vec - Syp_vec .* Sxpp_const) ...
               ./ ((Sxp_const.^2 + Syp_vec.^2).^1.5 + 1e-9);

    P_matrix = [Sy_vec'; V_vec'; path_gamma'; path_kappa'; Eta_vec'];
    Alpha_calc_vec = alpha_solver_map(alpha_fbga, P_matrix)';   % initial guess from the FBGA

    T_atm   = 288.15 - 0.0065 .* Sy_vec;
    rho_vec = 1.225 .* (1 - 0.0065 .* Sy_vec ./ 288.15).^5.2558797 .* (288.15 ./ T_atm);
    a_vec   = sqrt(1.4 * 287 * T_atm);
    Mach_vec = V_vec ./ a_vec;
    q_vec    = 0.5 .* rho_vec .* V_vec.^2;

    Tmax_vec   = func_Tmax([Sy_vec, Mach_vec]')';
    Thrust_vec = Eta_vec .* Tmax_vec;

    CD0_vec = 0.0065 - 0.0022187*Mach_vec - 0.01649*Mach_vec.^2 ...
            + 0.043848*Mach_vec.^3 - 0.028402*Mach_vec.^4 + 0.005493*Mach_vec.^5;
    CLa_vec = 2.2371 + 0.34008*Mach_vec - 0.2615*Mach_vec.^2 + 0.01085*Mach_vec.^3;

    CL_vec   = CLa_vec .* Alpha_calc_vec;
    CD_vec   = CD0_vec + CLa_vec .* Alpha_calc_vec.^2 + params.CD_brake .* Delta_sb_vec;
    Drag_vec = q_vec .* params.s_ref .* CD_vec;
    Lift_vec = q_vec .* params.s_ref .* CL_vec;
    nz_vec   = (Lift_vec + Thrust_vec .* sin(Alpha_calc_vec)) ./ (params.m * params.g0);

    F_par     = Thrust_vec .* cos(Alpha_calc_vec) - Drag_vec - params.m*params.g0 .* sin(path_gamma);
    Accel_vec = F_par ./ (params.m .* V_vec .* cos(path_gamma));

    Eta_dx      = (1/params.tau_brake_spool) * (Eta_cmd_vec - Eta_vec) ./ (V_vec .* cos(path_gamma));
    Delta_sb_dx = (1/params.tau_brake_spool) * (Delta_sb_cmd_vec - Delta_sb_vec) ./ (V_vec .* cos(path_gamma));

    % Dynamic equations (trapezoidal rule; step CONSISTENT with the spline chord dx_const)
    opti.subject_to((V_vec(2:end) - V_vec(1:end-1)) == 0.5 * dx_const .* (Accel_vec(1:end-1) + Accel_vec(2:end)));
    opti.subject_to((Eta_vec(2:end) - Eta_vec(1:end-1)) == 0.5 * dx_const .* (Eta_dx(1:end-1) + Eta_dx(2:end)));
    opti.subject_to((Delta_sb_vec(2:end) - Delta_sb_vec(1:end-1)) == 0.5 * dx_const .* (Delta_sb_dx(1:end-1) + Delta_sb_dx(2:end)));

    % Terrain clearance and path limits
    func_Terrain = casadi.interpolant('Terrain', 'linear', {x_grid}, y_data);
    opti.subject_to(Sy_vec >= func_Terrain(Sx_const) + limits.h_safe);
    opti.subject_to(limits.gamma_min <= path_gamma <= limits.gamma_max);

    % Operational/aerodynamic limits (the fbga5 set, CL limits included)
    % Speed: no constant stall floor. The floor is the curvature-dependent
    % stall speed, which the nz <= nz_aero_pos constraint below enforces
    % exactly: nz = cos(gamma) + V^2*kappa/g0 (the rootfinder residual), so
    % nz <= nz_aero_pos  <=>  V^2*(0.5*rho*S*CL_max_pos - m*kappa) >= m*g0*cos(gamma),
    % i.e. V >= v_min_local of fbga.m. Same limit, division and sqrt free.
    % Ceiling: the Mach limit alone, exactly as fbga.m caps v_max_local
    % through min(V_ne, Mach_limit*a). No separate constant v_max cap.
    opti.subject_to(Mach_vec <= limits.Mach_limit);
    % Dynamic nz bounds, written as the two smooth inequalities whose
    % intersection is the fbga.m form:
    %   max(n_work_min, nz_aero_neg) <= nz <= min(n_work_max, nz_aero_pos)
    % The min/max are not written literally because they are non-smooth and
    % would hurt IPOPT; the pair of inequalities defines the same set.
    nz_aero_pos = q_vec .* params.s_ref .* limits.CL_max_pos ./ (params.m * params.g0);
    nz_aero_neg = q_vec .* params.s_ref .* limits.CL_max_neg ./ (params.m * params.g0);
    opti.subject_to(limits.n_work_min <= nz_vec <= limits.n_work_max);
    opti.subject_to(nz_vec <= nz_aero_pos);
    opti.subject_to(nz_aero_neg <= nz_vec);
    opti.subject_to(0 <= Eta_vec <= 1);       opti.subject_to(0 <= Delta_sb_vec <= 1);
    opti.subject_to(0 <= Eta_cmd_vec <= 1);   opti.subject_to(0 <= Delta_sb_cmd_vec <= 1);

    % Entry and exit conditions (the same contract the FBGA imposes)
    opti.subject_to(Sy_vec(1) == initial_state.y);
    opti.subject_to(path_gamma(1) == initial_state.gamma_rad);
    opti.subject_to(V_vec(1) == initial_state.v0);
    opti.subject_to(0.9 <= nz_vec(1) <= 1.10);
    opti.subject_to(nz_vec(end-10:end) <= 1.05);
    opti.subject_to(Sy_vec(end-15:end) >= func_Terrain(Sx_const(end-15:end)) + 1.5*limits.h_safe);
    opti.subject_to(deg2rad(-5) <= path_gamma(end-10:end) <= deg2rad(5));

    % Coupled objective
    VMT_vals = func_Terrain(Sx_const);
    term_terrain = (1 - phi) * (Sy_vec - VMT_vals).^2 * w1;
    term_time = phi ./ (V_vec .* cos(path_gamma));
    coupled_term = term_terrain + term_time;
    cost_integral = sum(0.5 * dx_const .* (coupled_term(1:end-1) + coupled_term(2:end)));
    opti.minimize(cost_integral);

    % Warm start: the FBGA solution is transferred onto the uniform grid
    cp_y_warm = interp1(cp_x_fbga, cp_y_fbga, cp_x_fixed, 'linear', 'extrap');
    opti.set_initial(C_y_var, cp_y_warm);
    opti.set_initial(V_vec, v_fbga');
    opti.set_initial(Eta_vec, eta_fbga');
    opti.set_initial(Delta_sb_vec, delta_sb_fbga');

    % IPOPT settings identical to scenario1/3: exact Hessian, default tolerances.
    opts = struct; opts.ipopt.print_level = 0; opts.expand = true;
    opti.solver('ipopt', opts);

    tic;
    try
        sol = opti.solve();
        NLP_conv_all(k) = true;
        try
            st = sol.stats();
            if isfield(st, 'iter_count'), NLP_iter_all(k) = st.iter_count; end
        catch
        end
    catch
        warning('Terrain %d: IPOPT did not converge; using the last iterate values.', k);
        NLP_conv_all(k) = false;
        sol = opti.debug;
        try
            st = opti.stats();
            if isfield(st, 'iter_count'), NLP_iter_all(k) = st.iter_count; end
        catch
        end
    end
    NLP_cpu_all(k) = toc;

    NLP_cost_all(k) = sol.value(cost_integral);
    nlp_terr = sol.value(term_terrain);
    NLP_prox_all(k) = sum(0.5 * full(dx_const) .* (nlp_terr(1:end-1) + nlp_terr(2:end)));
    nlp_time = sol.value(1 ./ (V_vec .* cos(path_gamma)));
    NLP_time_all(k) = sum(0.5 * full(dx_const) .* (nlp_time(1:end-1) + nlp_time(2:end)));

    C_y_opt = sol.value(C_y_var);   sx_opt = full(Sx_const);
    sy_opt = sol.value(Sy_vec);     gamma_opt = sol.value(path_gamma);
    kappa_opt = sol.value(path_kappa);
    v_opt = sol.value(V_vec);       eta_opt = sol.value(Eta_vec);
    delta_sb_opt = sol.value(Delta_sb_vec);
    alpha_opt = sol.value(Alpha_calc_vec);
    nz_opt = sol.value(nz_vec);

    gap_k = ((FBGA_cost_all(k) - NLP_cost_all(k)) / NLP_cost_all(k)) * 100;
    fprintf('  [T%02d] conv=%d it=%3.0f | FBGA J=%.2f (prox=%.2f, tf=%.2fs, cpu=%.3fs) | NLP J=%.2f (prox=%.2f, tf=%.2fs, cpu=%.2fs) | gap=%+.2f%%\n', ...
        k, NLP_conv_all(k), NLP_iter_all(k), ...
        FBGA_cost_all(k), FBGA_prox_all(k), FBGA_time_all(k), FBGA_cpu_all(k), ...
        NLP_cost_all(k), NLP_prox_all(k), NLP_time_all(k), NLP_cpu_all(k), gap_k);

    snap = struct( ...
        'k', k, ...
        'y_data', y_data, 'cp_x_fbga', cp_x_fbga, 'cp_y_fbga', cp_y_fbga, ...
        'cp_x_fixed', cp_x_fixed, 'C_y_opt', C_y_opt, ...
        'sx_opt', sx_opt, 'sy_opt', sy_opt, 'gamma_opt', gamma_opt, 'kappa_opt', kappa_opt, ...
        'path_y', path_y, 'path_gamma1', path_gamma1, ...
        'v_fbga', v_fbga, 'eta_fbga', eta_fbga, 'delta_sb_fbga', delta_sb_fbga, ...
        'alpha_fbga', alpha_fbga, 'nz_fbga', nz_fbga, ...
        'v_opt', v_opt, 'eta_opt', eta_opt, 'delta_sb_opt', delta_sb_opt, ...
        'alpha_opt', alpha_opt, 'nz_opt', nz_opt);
    P_last = snap;
    if k == PLOT_TERRAIN
        P_target = snap;
    end
end

%% 5. AVERAGES AND LATEX TABLE ROW
ok = ~isnan(FBGA_cost_all) & ~isnan(NLP_cost_all);
avg_fbga_time = mean(FBGA_time_all(ok));  avg_nlp_time = mean(NLP_time_all(ok));
avg_fbga_cpu  = mean(FBGA_cpu_all(ok));   avg_nlp_cpu  = mean(NLP_cpu_all(ok));
avg_fbga_prox = mean(FBGA_prox_all(ok));  avg_nlp_prox = mean(NLP_prox_all(ok));
avg_fbga_cost = mean(FBGA_cost_all(ok));  avg_nlp_cost = mean(NLP_cost_all(ok));
gap_cost = ((avg_fbga_cost - avg_nlp_cost) / avg_nlp_cost) * 100;

fprintf('\n=== SCENARIO 2 (n=%d terrains, IPOPT converged=%d/%d) ===\n', ...
    nnz(ok), nnz(NLP_conv_all(ok)), nnz(ok));
fprintf('NLP  mean time: %.4f s | prox: %.4f | cost: %.4f | CPU: %.4f s\n', ...
    avg_nlp_time, avg_nlp_prox, avg_nlp_cost, avg_nlp_cpu);
fprintf('FBGA mean time: %.4f s | prox: %.4f | cost: %.4f | CPU: %.4f s\n', ...
    avg_fbga_time, avg_fbga_prox, avg_fbga_cost, avg_fbga_cpu);
fprintf('Optimality gap (cost): %.2f%%\n', gap_cost);
if nnz(NLP_conv_all(ok)) < nnz(ok)
    ok_c = ok & NLP_conv_all;
    fprintf('--- Converged-only subset (n=%d) ---\n', nnz(ok_c));
    avg_fc = mean(FBGA_cost_all(ok_c)); avg_nc = mean(NLP_cost_all(ok_c));
    fprintf('NLP mean J=%.4f (CPU=%.4f s) | FBGA mean J=%.4f (CPU=%.4f s) | gap=%.2f%%\n', ...
        avg_nc, mean(NLP_cpu_all(ok_c)), avg_fc, mean(FBGA_cpu_all(ok_c)), ((avg_fc - avg_nc)/avg_nc)*100);
end
fprintf('--- LATEX ---\n');
fprintf('2: Pure NLP (S2) & NLP (CasADi) & %.2f & %.2f & %.2f & %.2f & \\multirow{2}{*}{%.2f\\%%} \\\\\n', ...
    avg_nlp_cpu, avg_nlp_time, avg_nlp_prox, avg_nlp_cost, gap_cost);
fprintf(' & Proposed FBGA & %.3f & %.2f & %.2f & %.2f & \\\\ \\hline\n', ...
    avg_fbga_cpu, avg_fbga_time, avg_fbga_prox, avg_fbga_cost);

%% 6. ENVELOPE SANITY AUDIT & FIGURE (PLOT_TERRAIN = 8 by default)
if isempty(P_target)
    if isempty(P_last)
        error('scenario2:NoValidTerrain', 'No feasible terrain was solved; cannot generate figure.');
    end
    warning('scenario2:PlotFallback', 'PLOT_TERRAIN=%d not available; falling back to terrain %d.', PLOT_TERRAIN, P_last.k);
    P = P_last;
else
    P = P_target;
end

% Exact ISA troposphere operational curves along NLP and FBGA paths
T_nlp      = max(216.65, 288.15 - 0.0065 .* P.sy_opt);
rho_nlp    = 1.225 .* (1 - 0.0065 .* P.sy_opt ./ 288.15).^5.2558797 .* (288.15 ./ T_nlp);
a_nlp      = sqrt(1.4 * 287 * T_nlp);
v_mach_nlp = min(limits.V_ne, limits.Mach_limit .* a_nlp);

T_fbga      = max(216.65, 288.15 - 0.0065 .* P.path_y);
a_fbga      = sqrt(1.4 * 287 * T_fbga);
v_mach_fbga = min(limits.V_ne, limits.Mach_limit .* a_fbga);

if USE_1G_STALL_FLOOR
    v_stall_curve = sqrt((2 * params.m * params.g0) ./ (rho_nlp .* params.s_ref .* limits.CL_max_pos));
else
    A_pos = 0.5 .* rho_nlp .* params.s_ref .* limits.CL_max_pos - params.m .* P.kappa_opt;
    v_stall_curve = nan(size(P.sy_opt));
    valid_pos = A_pos > 0;
    v_stall_curve(valid_pos) = sqrt((params.m * params.g0 .* cos(P.gamma_opt(valid_pos))) ./ A_pos(valid_pos));
end
x_stall_curve = P.sx_opt;

fprintf('\n--- Envelope & Plot Audit (Scenario 2, Terrain #%d) ---\n', P.k);
fprintf('  gamma [deg] : FBGA=[%.2f, %.2f] | NLP=[%.2f, %.2f] (limits [-22.50, +35.00], plot ylim [-26, 40])\n', ...
    min(rad2deg(P.path_gamma1)), max(rad2deg(P.path_gamma1)), ...
    min(rad2deg(P.gamma_opt)), max(rad2deg(P.gamma_opt)));
fprintf('  max(V/Vlim) : FBGA=%.4f | NLP=%.4f\n', ...
    max(P.v_fbga(:) ./ v_mach_fbga(:)), max(P.v_opt(:) ./ v_mach_nlp(:)));
fprintf('  nz [g]      : FBGA=[%.2f, %.2f] | NLP=[%.2f, %.2f] (limits [-2.50, +4.00])\n', ...
    min(P.nz_fbga), max(P.nz_fbga), min(P.nz_opt), max(P.nz_opt));
fprintf('  alpha [deg] : FBGA=[%.2f, %.2f] | NLP=[%.2f, %.2f] (plot ylim [-14, 11])\n', ...
    min(rad2deg(P.alpha_fbga)), max(rad2deg(P.alpha_fbga)), ...
    min(rad2deg(P.alpha_opt)), max(rad2deg(P.alpha_opt)));
fprintf('  NLP max d_sb: x>=4000m -> %.4f | x>=6300m -> %.4f\n', ...
    max(P.delta_sb_opt(P.sx_opt >= 4000)), max(P.delta_sb_opt(P.sx_opt >= 6300)));

XN = P.sx_opt;   % NLP evaluation grid
fig = figure('Units','inches','Position',[0.3 0.3 7.4 18],'Color','w','Visible','off');
tiledlayout(7, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
LW = 2.6;  FS_L = 17;  FS_T = 17;  FS_G = 15;
C_NLP = '#0072BD';  C_PRO = '#D95319';

% ---- (1) spatial trajectory ----
ax1 = nexttile; hold on; grid on; box on;
hT  = plot(x_grid, P.y_data, 'Color', [0.6 0.6 0.6], 'LineWidth', 1.8);
hFN = plot(P.sx_opt, P.sy_opt, 'k-', 'LineWidth', 3.0);
hFP = plot(x_grid, P.path_y, 'Color', C_PRO, 'LineStyle', '--', 'LineWidth', 3.0);
hC1 = plot(P.cp_x_fbga, P.cp_y_fbga, 'o', 'Color', C_PRO, 'MarkerSize', 8, 'LineWidth', 1.8);
hC2 = plot(P.cp_x_fixed, P.C_y_opt, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 7);
ylim([min(P.y_data)-60, max([P.sy_opt(:); P.path_y(:); P.y_data(:); P.cp_y_fbga(:); P.C_y_opt(:)])+420]);
legend([hT hFN hFP hC1 hC2], {'Terrain', 'Path (NLP)', 'Path (Proposed)', ...
       'CP (Proposed)', 'CP (NLP)'}, 'Interpreter','latex', ...
       'FontSize', FS_G, 'Location', 'north', 'NumColumns', 3);
ylabel('Altitude [m]', 'FontSize', FS_L);
title('\textbf{Spatial Trajectory Profile}', 'FontSize', FS_T);

% ---- (2) flight path angle ----
ax2 = nexttile; hold on; grid on; box on;
plot(P.sx_opt, rad2deg(P.gamma_opt), 'Color', C_NLP, 'LineWidth', LW);
plot(x_grid, rad2deg(P.path_gamma1), 'Color', C_PRO, 'LineStyle', '--', 'LineWidth', LW);
yline(rad2deg(limits.gamma_min), 'k:', 'LineWidth', 1.6, 'HandleVisibility', 'off');
yline(rad2deg(limits.gamma_max), 'k:', 'LineWidth', 1.6, 'HandleVisibility', 'off');
ylabel('$\gamma$ [deg]', 'FontSize', FS_L);
ylim([-26 40]);
title('\textbf{Flight Path Angle}', 'FontSize', FS_T);

% ---- (3) velocity profile (the shared legend handles are created here) ----
ax3 = nexttile; hold on; grid on; box on;
hN = plot(XN, P.v_opt, 'Color', C_NLP, 'LineWidth', LW);
hP = plot(x_grid, P.v_fbga, 'Color', C_PRO, 'LineStyle', '--', 'LineWidth', LW);
hD = plot(XN, v_mach_nlp, 'k:', 'LineWidth', 1.6);
plot(x_stall_curve, v_stall_curve, 'k:', 'LineWidth', 1.6, 'HandleVisibility', 'off');
ylabel('Velocity [m/s]', 'FontSize', FS_L); ylim([50 350]);
title('\textbf{Velocity Profile}', 'FontSize', FS_T);

% ---- (4) normal acceleration ----
ax4 = nexttile; hold on; grid on; box on;
plot(XN, P.nz_opt, 'Color', C_NLP, 'LineWidth', LW);
plot(x_grid, P.nz_fbga, 'Color', C_PRO, 'LineStyle', '--', 'LineWidth', LW);
yline(limits.nz_max, 'k:', 'LineWidth', 1.6, 'HandleVisibility', 'off');
yline(limits.nz_min, 'k:', 'LineWidth', 1.6, 'HandleVisibility', 'off');
ylabel('$n_z$ [g]', 'FontSize', FS_L); ylim([-3 5]);
title('\textbf{Normal Acceleration}', 'FontSize', FS_T);

% ---- (5) throttle ----
ax5 = nexttile; hold on; grid on; box on;
plot(XN, P.eta_opt, 'Color', C_NLP, 'LineWidth', LW);
plot(x_grid, P.eta_fbga, 'Color', C_PRO, 'LineStyle', '--', 'LineWidth', LW);
ylabel('$\eta$ [-]', 'FontSize', FS_L); ylim([-0.1 1.15]);
title('\textbf{Control Input: Throttle Setting}', 'FontSize', FS_T);

% ---- (6) speed brake ----
ax6 = nexttile; hold on; grid on; box on;
plot(XN, P.delta_sb_opt, 'Color', C_NLP, 'LineWidth', LW);
plot(x_grid, P.delta_sb_fbga, 'Color', C_PRO, 'LineStyle', '--', 'LineWidth', LW);
ylabel('$\delta_{sb}$ [-]', 'FontSize', FS_L); ylim([-0.1 1.15]);
title('\textbf{Control Input: Speed Brake}', 'FontSize', FS_T);

% ---- (7) angle of attack (the x label appears only here) ----
ax7 = nexttile; hold on; grid on; box on;
plot(XN, rad2deg(P.alpha_opt), 'Color', C_NLP, 'LineWidth', LW);
plot(x_grid, rad2deg(P.alpha_fbga), 'Color', C_PRO, 'LineStyle', '--', 'LineWidth', LW);
ylabel('$\alpha$ [deg]', 'FontSize', FS_L);
ylim([-14 11]);
xlabel('Down-range Distance [m]', 'FontSize', FS_L);
title('\textbf{Control Input: Angle of Attack}', 'FontSize', FS_T);

% No per-panel legend: the NLP/Proposed distinction is the same in every
% panel, so one shared legend is placed below the figure (it never covers data).
lg = legend([hN hP hD], {'NLP (CasADi)', 'Proposed (FBGA)', 'Operational limits'}, ...
            'Interpreter', 'latex', 'FontSize', FS_G, ...
            'Orientation', 'horizontal', 'NumColumns', 3);
lg.Layout.Tile = 'south';
set(findall(fig, 'Type', 'axes'), 'XLim', x_span, 'FontSize', FS_G, 'LineWidth', 1.3, ...
    'GridAlpha', 0.30, 'Layer', 'top', 'TickLabelInterpreter', 'latex');
set(fig, 'PaperUnits', 'inches', 'PaperPositionMode', 'manual', ...
    'PaperPosition', [0 0 7.4 18], 'PaperSize', [7.4 18]);
print(fig, OUT_PNG, '-dpng', '-r600');
fprintf('Saved figure: %s\n', OUT_PNG);
close(fig);

%% LOCAL HELPER FUNCTIONS
% Cox-de Boor basis and its first two derivatives, assembled into collocation
% matrices so that the spline is a linear map from control points to stations.
function [M0, M1, M2] = local_bspline_matrices(knots, x_eval, order)
    n_ctrl = length(knots) - order;
    n_eval = length(x_eval); degree = order - 1;
    M0 = zeros(n_eval, n_ctrl); M1 = zeros(n_eval, n_ctrl); M2 = zeros(n_eval, n_ctrl);
    for i = 1:n_eval
        x = x_eval(i);
        if x < knots(1), x = knots(1); end; if x > knots(end), x = knots(end); end
        idx = find(knots <= x, 1, 'last');
        idx = max(order, min(idx, length(knots) - order));
        [Nb, ND1, ND2] = local_basis_derivs(idx, x, degree, knots);
        cols = (idx - degree):idx;
        M0(i, cols) = Nb; M1(i, cols) = ND1; M2(i, cols) = ND2;
    end
end

function [ders0, ders1, ders2] = local_basis_derivs(i, u, p, U)
    nd = 2; ders = zeros(nd+1, p+1);
    ndu = zeros(p+1, p+1);
    left = zeros(p+1, 1); right = zeros(p+1, 1); ndu(1, 1) = 1;
    for j = 1:p
        left(j+1) = u - U(i+1-j);
        right(j+1) = U(i+j) - u; saved = 0;
        for r = 0:(j-1)
            ndu(j+1, r+1) = right(r+2) + left(j-r+1);
            temp = ndu(r+1, j)/ndu(j+1, r+1);
            ndu(r+1, j+1) = saved + right(r+2)*temp; saved = left(j-r+1)*temp;
        end
        ndu(j+1, j+1) = saved;
    end
    ders(1, :) = ndu(:, p+1)';
    a = zeros(2, p+1);
    for r = 0:p
        s1 = 0; s2 = 1; a(1, 1) = 1;
        for kk = 1:nd
            d = 0; rk = r-kk; pk = p-kk;
            if r >= kk, a(s2+1, 1) = a(s1+1, 1)/ndu(pk+2, rk+1); d = a(s2+1, 1)*ndu(rk+1, pk+1); end
            if rk >= -1, j1 = 1; else, j1 = -rk; end
            if (r-1) <= pk, j2 = kk-1; else, j2 = p-r; end
            for j = j1:j2
                a(s2+1, j+1) = (a(s1+1, j+1) - a(s1+1, j))/ndu(pk+2, rk+j+1);
                d = d + a(s2+1, j+1)*ndu(rk+j+1, pk+1);
            end
            if r <= pk, a(s2+1, kk+1) = -a(s1+1, kk)/ndu(pk+2, r+1); d = d + a(s2+1, kk+1)*ndu(r+1, pk+1); end
            ders(kk+1, r+1) = d; j = s1; s1 = s2; s2 = j;
        end
    end
    r = p;
    for kk = 1:nd
        for j = 0:p, ders(kk+1, j+1) = ders(kk+1, j+1)*r; end
        r = r*(p-kk);
    end
    ders0 = ders(1, :); ders1 = ders(2, :); ders2 = ders(3, :);
end
