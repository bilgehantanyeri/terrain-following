%% =======================================================================
%  MONTE CARLO v2 -- COMPREHENSIVE ROBUSTNESS TEST OF THE TERRAIN
%  FOLLOWING PLANNER
%  =======================================================================
%  Purpose:
%   (1) Sweep the whole problem space with 10 terrain families and a wide
%       initial condition (IC) band.
%   (2) Push UNFLYABLE scenarios (ones that no planner could fly) OUT OF THE
%       POOL using the tightest necessary-condition envelopes (circular
%       pull-up + gamma_max line, dive envelope) so that they do not
%       contaminate the success rate.
%   (3) Capture the algorithm's GENUINE failures inside the solvable pool:
%       log clearance / curvature / slope / stall / G / overspeed violations
%       together with their magnitudes.
%   (4) Cross-check the optimizer's INFEASIBLE declarations against
%       INDEPENDENT physics tests: PHYSICALLY-REAL / EXIT-CONDITION /
%       ENERGY / SCHEME / SUSPECT.
%   (5) Plot the results as histograms and scatter figures; study the worst
%       1-2 failing scenarios in a detailed figure and write up the cause.
%
%  Reproducibility: every scenario is generated with rng(cfg.seed0 + i).
%  See the REPRO note at the end of the file to reproduce a single run.
%  =======================================================================
clc; clearvars -except MC_N_OVERRIDE MC_HEADLESS; close all;

addpath(fullfile(fileparts(mfilename('fullpath')), 'utils'));

% Launch tube spacing selected against the reachable-speed band, matching the
% scheme described in the paper and the setting used by benchmark/scenario*.m.
% Set here rather than inherited from the session, so the campaign is
% reproducible from a clean start.
global TF_REACH; TF_REACH = 1;                                     %#ok<GVMIS>

%% 0) CONFIGURATION ---------------------------------------------------------
cfg.N_runs        = 2000;    % total valid scenarios (spread over the 10 terrain types)
cfg.seed0         = 42;      % base rng seed
cfg.max_ic_try    = 400;     % IC/terrain resampling attempts per terrain type
cfg.max_store_fail= 60;      % max failed runs kept with full data
cfg.max_store_inf = 24;      % max infeasible runs kept for verification
cfg.use_energy_prescreen = true;  % E3 energy prescreen: only energy-feasible entries are sampled
cfg.headless      = false;   % true -> figures stay hidden (batch runs)
cfg.save_results  = true;    % write mc_results.mat
cfg.n_case_study  = 2;       % number of sample failures examined in detail

if exist('MC_N_OVERRIDE', 'var'), cfg.N_runs   = MC_N_OVERRIDE; end
if exist('MC_HEADLESS',   'var'), cfg.headless = logical(MC_HEADLESS); end
if cfg.headless, set(0, 'DefaultFigureVisible', 'off'); end

%% 1) AIRCRAFT PARAMETERS AND LIMITS ---------------------------------------
p.m = 16329.32532; p.s_ref = 46.50; p.g0 = 9.81; p.m_to_ft = 3.28084; p.CD_brake = 0.02;
ft_to_m = 0.3048; lbf_to_N = 4.44822;

p.thrust.M_axis = [0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4, 1.6, 1.8];
h_ft_axis_k = [0, 5, 10, 15, 20, 25, 30, 40, 50, 70];
p.thrust.h_m_axis = h_ft_axis_k * 1000 * ft_to_m;

T_lbf_grid_k = [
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
p.thrust.T_N_grid = T_lbf_grid_k' * 1000 * lbf_to_N;
p.tau_brake_spool = 0.2;

limits.v_stall = 80; limits.v_max = 310; limits.V_ne = 450; limits.Mach_limit = 0.95;
limits.n_work_max = 4.00; limits.n_work_min = -2.50;
limits.nz_max = 4.00; limits.nz_min = -2.50;
limits.n_limit_max = 7.33; limits.n_limit_min = -3;
limits.CL_max_pos = 0.9; limits.CL_max_neg = -0.55;
limits.gamma_max = deg2rad(35); limits.gamma_min = deg2rad(-22.5);
limits.h_safe = 50; limits.h_ceiling = 10000;
limits.v_corner = limits.v_stall * sqrt(limits.n_work_max);  % ~160 m/s

g = p.g0;
x_terrain = linspace(0, 10000, 401);

type_names = {'flat-mild','rolling','mountain-sharp','sawtooth','isolated-peaks', ...
              'canyon','wall','ramp','descent','fractal-mixed'};
n_types = numel(type_names);

%% 2) DATA STRUCTURES -------------------------------------------------------
blank = local_blank_result();
results = repmat(blank, 1, cfg.N_runs);
fail_store = {};   % full data for failed runs (cap: cfg.max_store_fail)
inf_store  = {};   % full data for infeasible runs (cap: cfg.max_store_inf)
rej_log    = zeros(0, 5);  % [type_id, reason(1=DIVE 2=CLIMB 3=ENERGY), g0_deg, v0, h0]
rej_stats  = struct('DIVE', 0, 'CLIMB', 0, 'ENERGY', 0, 'NO_IC', 0);

fprintf('=== MONTE CARLO v2 starting: %d scenarios, %d terrain types ===\n', cfg.N_runs, n_types);
total_timer = tic;


%% 3) MAIN LOOP -------------------------------------------------------------
for i = 1:cfg.N_runs
    ttype = mod(i-1, n_types) + 1;
    rng(cfg.seed0 + i, 'twister');   % REPRO: this line + unchanged code = same scenario

    % --- build the scenario: terrain + IC (with necessary-condition prescreen) ---
    got_ic = false;
    for att = 1:cfg.max_ic_try
        [y_terrain, tmeta] = local_make_terrain(ttype, x_terrain);
        [init_state, vd] = local_sample_ic(x_terrain, y_terrain, limits, p, cfg);
        if strcmp(vd, 'OK')
            got_ic = true; break;
        else
            key = vd(5:end);   % 'REJ_DIVE' -> 'DIVE'
            rej_stats.(key) = rej_stats.(key) + 1;
            rid = find(strcmp(key, {'DIVE','CLIMB','ENERGY'}), 1);
            rej_log(end+1, :) = [ttype, rid, rad2deg(init_state.gamma_rad), ...
                                 init_state.v0, init_state.y]; %#ok<SAGROW>
        end
    end

    res = blank;
    res.id = i; res.type_id = ttype; res.type_name = type_names{ttype};

    if ~got_ic
        rej_stats.NO_IC = rej_stats.NO_IC + 1;
        res.status = 'SKIP'; res.category = 'SKIP_NO_IC';
        results(i) = res;
        continue;
    end

    res.gamma0_deg = rad2deg(init_state.gamma_rad);
    res.v0 = init_state.v0; res.h0 = init_state.y;
    idx_ahead = x_terrain < (x_terrain(1) + 2000);
    res.h0_agl = init_state.y - max(y_terrain(idx_ahead));
    res.difficulty = tmeta.difficulty;
    res.terr_max_slope_deg = tmeta.max_gradient_deg;
    res.terr_elev_range = tmeta.elev_range;

    % --- solver call (evalc: silence the console output and keep it) ---
    lastwarn('', '');
    FinalPath = []; Profile = []; CP = []; ME_ = []; solver_log = '';
    tS = tic;
    try
        solver_log = evalc(['[FinalPath, Profile, CP] = decoupled_optimizer(' ...
            'x_terrain, y_terrain, limits, init_state, p);']);
    catch ME_
        solver_log = sprintf('CATCH: %s', ME_.message);
    end
    res.t_solve = toc(tS);
    [wmsg, ~] = lastwarn;

    % --- classification ---
    if ~isempty(ME_)
        res.status = 'FAIL'; res.category = 'FAIL_CRITICAL';
        res.msg = ME_.message;
        % A critical failure is a crash, not a modelling outcome. Print it at
        % once with its location: the campaign otherwise swallows the only
        % evidence and the run is impossible to diagnose afterwards.
        fprintf(2, '\n[FAIL_CRITICAL] run %d | seed %d | terrain %s\n    %s\n', ...
                i, cfg.seed0 + i, type_names{ttype}, ME_.message);
        for kS = 1:min(4, numel(ME_.stack))
            fprintf(2, '      at %s, line %d\n', ME_.stack(kS).name, ME_.stack(kS).line);
        end
        fprintf(2, '      reproduce with: rng(%d, ''twister'')\n', cfg.seed0 + i);
    elseif isempty(FinalPath)
        res.status = 'INFEASIBLE';
        res.category = local_parse_infeasible(wmsg);
        res.msg = wmsg;
        % Independent necessary-condition audit of EVERY declined instance, not
        % just the ones kept in inf_store. The four tests use no randomness and
        % no planner call, so they neither disturb the RNG stream nor the cost.
        try
            [res.verdict, res.d_phys, res.d_exit, res.d_schm, res.en_ok] = ...
                local_infeasible_verdict(x_terrain, y_terrain, init_state, limits, p);
        catch MEv_
            res.verdict = 'AUDIT-ERROR';
            fprintf(2, '[audit] run %d: %s\n', i, MEv_.message);
        end
    else
        M = local_path_metrics(FinalPath, Profile, init_state, x_terrain, y_terrain, limits, p);
        res = local_copy_metrics(res, M);
        if isfield(Profile, 'brake_prepend')
            res.prepend_mode = Profile.brake_prepend.mode;
            res.prepend_s = Profile.brake_prepend.s_star_total;
        end
        if M.ic_energy_gap > 2.0
            % scheme level: the generated path cannot be flown at this v0 (pool-excluded)
            res.status = 'INFEASIBLE'; res.category = 'INF_IC_ENERGY';
            res.msg = sprintf('V_final(1)=%.1f < v0=%.1f', ...
                Profile.V_final(1), init_state.v0);
            % These runs DID produce a path and are reclassified here, so they
            % never reach the audit in the branch above. Audit them too, or the
            % census silently covers only part of the declined set.
            try
                [res.verdict, res.d_phys, res.d_exit, res.d_schm, res.en_ok] = ...
                    local_infeasible_verdict(x_terrain, y_terrain, init_state, limits, p);
            catch MEv2_
                res.verdict = 'AUDIT-ERROR';
                fprintf(2, '[audit] run %d: %s\n', i, MEv2_.message);
            end
        elseif M.viol_terrain
            res.status = 'FAIL'; res.category = 'FAIL_TERRAIN';
            res.msg = sprintf('min_cl=%.1f m (limit %.0f m)', M.min_cl, limits.h_safe);
        elseif M.viol_curv
            res.status = 'FAIL'; res.category = 'FAIL_CURVATURE';
            res.msg = sprintf('kappa/k_allow=%.3f (sign %+d)', M.kappa_ratio, M.kappa_sign);
        elseif M.viol_slope
            res.status = 'FAIL'; res.category = 'FAIL_SLOPE';
            res.msg = sprintf('slope_ratio=%.3f (interior region)', M.slope_ratio);
        elseif M.viol_stall
            res.status = 'FAIL'; res.category = 'FAIL_STALL';
            res.msg = sprintf('V/Vmin=%.3f @ station %d', M.stall_ratio, M.idx_stall);
        elseif M.viol_gs
            res.status = 'FAIL'; res.category = 'FAIL_G_STRUCTURAL';
            res.msg = sprintf('nz=[%.2f, %.2f] (limit [%.2f, %.2f])', ...
                M.nz_min, M.nz_max, limits.n_limit_min, limits.n_limit_max);
        elseif M.viol_go
            res.status = 'FAIL'; res.category = 'FAIL_G_OPERATIONAL';
            res.msg = sprintf('nz=[%.2f, %.2f] (working [%.2f, %.2f]+/-0.2)', ...
                M.nz_min, M.nz_max, limits.n_work_min, limits.n_work_max);
        elseif M.viol_ovs
            res.status = 'FAIL'; res.category = 'FAIL_OVERSPEED';
            res.msg = sprintf('V/Vmax=%.3f @ station %d (V_max=%.0f m/s)', ...
                M.ovs_ratio, M.idx_ovs, M.vmax_at_ovs);
        else
            res.status = 'SUCCESS'; res.category = 'SUCCESS';
        end
    end

    % --- store full data (up to the configured capacity) ---
    if strcmp(res.status, 'FAIL') && numel(fail_store) < cfg.max_store_fail
        fail_store{end+1} = struct('id', i, 'seed', cfg.seed0 + i, ...
            'type_id', ttype, 'type_name', type_names{ttype}, ...
            'category', res.category, 'msg', res.msg, ...
            'y_terrain', y_terrain, 'init', init_state, ...
            'Path', FinalPath, 'Profile', Profile, 'CP', CP, ...
            'solver_log', solver_log); %#ok<SAGROW>
    elseif strcmp(res.status, 'INFEASIBLE') && numel(inf_store) < cfg.max_store_inf
        inf_store{end+1} = struct('id', i, 'seed', cfg.seed0 + i, ...
            'type_id', ttype, 'type_name', type_names{ttype}, ...
            'category', res.category, 'msg', res.msg, ...
            'y_terrain', y_terrain, 'init', init_state, ...
            'Path', FinalPath, 'Profile', Profile, 'CP', CP, ...
            'solver_log', solver_log); %#ok<SAGROW>
    end

    results(i) = res;

    if mod(i, 50) == 0
        el = toc(total_timer);
        fprintf('  %4d / %d | elapsed %.0f s | est. remaining %.0f s\n', ...
            i, cfg.N_runs, el, el/i*(cfg.N_runs - i));
    end
end
fprintf('Total time: %.1f s\n', toc(total_timer));

% The optimizer leaves LaTeX interpreter defaults behind on groot. The labels of
% the figures below are written in TeX, so force the defaults back to tex
% (otherwise strings such as '\gamma_0 [deg]' raise a LaTeX compilation error
% and the labels come out blank).
set(groot, 'defaultTextInterpreter', 'tex');
set(groot, 'defaultAxesTickLabelInterpreter', 'tex');
set(groot, 'defaultLegendInterpreter', 'tex');

%% 4) SUMMARY TABLES --------------------------------------------------------
st  = {results.status};
cat_ = {results.category};
mS = strcmp(st, 'SUCCESS');
mF = strcmp(st, 'FAIL');
mI = strcmp(st, 'INFEASIBLE');
mK = strcmp(st, 'SKIP');

inf_cats  = {'INF_TURN_FIT','INF_ENTRY_SPEED','INF_CLIMB_ENVELOPE','INF_KINEMATIC', ...
             'INF_TRAJECTORY','INF_GEOMETRY','INF_IC_ENERGY','INF_UNKNOWN'};
fail_cats = {'FAIL_TERRAIN','FAIL_CURVATURE','FAIL_SLOPE','FAIL_STALL', ...
             'FAIL_G_STRUCTURAL','FAIL_G_OPERATIONAL','FAIL_OVERSPEED','FAIL_CRITICAL'};

fprintf('\n================= RESULT SUMMARY =================\n');
fprintf('Generated scenarios             : %d (SKIP: %d)\n', cfg.N_runs, nnz(mK));
fprintf('\n--- IC PRESCREEN (pool-excluded, necessary-condition envelopes) ---\n');
fprintf('  REJ_DIVE   (exit not reachable by diving)  : %d\n', rej_stats.DIVE);
fprintf('  REJ_CLIMB  (pull-up cannot clear terrain)  : %d\n', rej_stats.CLIMB);
fprintf('  REJ_ENERGY (energy prescreen, on=%d)       : %d\n', cfg.use_energy_prescreen, rej_stats.ENERGY);
fprintf('\n--- OPTIMIZER INFEASIBLE DECLARATIONS (pool-excluded) ---\n');
for c = 1:numel(inf_cats)
    fprintf('  %-22s : %d\n', inf_cats{c}, nnz(strcmp(cat_, inf_cats{c})));
end
fprintf('\n--- GENUINE FAILURES (in the solvable pool) ---\n');
for c = 1:numel(fail_cats)
    fprintf('  %-22s : %d\n', fail_cats{c}, nnz(strcmp(cat_, fail_cats{c})));
end

n_valid    = nnz(~mK);
n_solvable = nnz(mS) + nnz(mF);
fprintf('\nValid scenarios                     : %d\n', n_valid);
fprintf('  - infeasible (pool-excluded)      : %d\n', nnz(mI));
fprintf('  = SOLVABLE (success denominator)  : %d\n', n_solvable);
fprintf('  - genuine failures                : %d\n', nnz(mF));
fprintf('  = successful                      : %d\n', nnz(mS));
if n_solvable > 0
    fprintf('\n>>> CORRECTED SUCCESS RATE: %.3f%%  (%d / %d)\n', ...
        100*nnz(mS)/n_solvable, nnz(mS), n_solvable);
end
if n_valid > 0
    fprintf('(raw rate, over all valid scenarios: %.3f%%)\n', 100*nnz(mS)/n_valid);
end

% --- co-occurrence: a single run can trip more than one violation flag ---
vt = [results.viol_terrain] == 1; vc = [results.viol_curv] == 1;
vs = [results.viol_slope] == 1;  vst = [results.viol_stall] == 1;
vgs = [results.viol_gs] == 1;    vgo = [results.viol_go] == 1;
vov = [results.viol_ovs] == 1;
fprintf('\n--- VIOLATION FLAGS (concurrent count; SUCCESS+FAIL runs) ---\n');
fprintf('  terrain %d | curvature %d | slope %d | stall %d | G-str %d | G-op %d | overspeed %d\n', ...
    nnz(vt), nnz(vc), nnz(vs), nnz(vst), nnz(vgs), nnz(vgo), nnz(vov));

% --- per terrain type table ---
fprintf('\n--- RESULTS BY TERRAIN TYPE ---\n');
fprintf('%-16s %6s %8s %6s %6s %10s\n', 'type', 'N', 'success', 'fail', 'infs', 'rate(slv.)');
type_succ = zeros(1, n_types); type_fail = zeros(1, n_types); type_inf = zeros(1, n_types);
tid = [results.type_id];
for t = 1:n_types
    mt = (tid == t) & ~mK;
    type_succ(t) = nnz(mt & mS); type_fail(t) = nnz(mt & mF); type_inf(t) = nnz(mt & mI);
    den = type_succ(t) + type_fail(t);
    if den > 0, rate = 100*type_succ(t)/den; else, rate = NaN; end
    fprintf('%-16s %6d %8d %6d %6d %9.2f%%\n', type_names{t}, nnz(mt), ...
        type_succ(t), type_fail(t), type_inf(t), rate);
end

% --- success rate by terrain difficulty quartile ---
dif = [results.difficulty];
solv = mS | mF;
if nnz(solv) > 8
    qe = quantile(dif(solv), [0 .25 .5 .75 1]);
    fprintf('\n--- SUCCESS BY DIFFICULTY QUARTILE (solvable pool) ---\n');
    for q = 1:4
        mq = solv & dif >= qe(q) & dif <= qe(q+1);
        if nnz(mq) > 0
            fprintf('  difficulty [%.2f, %.2f] : %5.1f%%  (%d runs)\n', ...
                qe(q), qe(q+1), 100*nnz(mq & mS)/nnz(mq), nnz(mq));
        end
    end
end

% --- prepended-segment (graceful degradation) usage ---
pm = {results.prepend_mode};
msf = mS | mF;   % runs that produced a path and stayed inside the pool
nBR = nnz(strcmp(pm, 'BRAKE') & msf); nAC = nnz(strcmp(pm, 'ACCEL') & msf);
fprintf('\n--- PREPENDED-SEGMENT USAGE (runs that produced a path) ---\n');
fprintf('  BRAKE prepend: %d | ACCEL prepend: %d | straight entry: %d\n', ...
    nBR, nAC, nnz(mS | mF) - nBR - nAC);

%% 5) INDEPENDENT VERIFICATION OF THE INFEASIBLE DECLARATIONS ---------------
%  Four independent necessary-condition tests per stored infeasible run:
%   (a) PHYSICAL: circular pull-up + gamma_max envelope (at corner speed, the
%       most permissive envelope). Violated -> NO trajectory can clear the
%       terrain.
%   (b) EXIT-CONDITION: does terrain+h_safe pierce the descent envelope built
%       from a gamma_min dive into the exit point? (scheme boundary condition)
%   (c) SCHEME (tube): the two-piece Phase-1 launch-tube envelope
%       (gamma0 line -> P3 -> gamma_max). If only this one is violated, the
%       cause is planner conservatism.
%   (d) ENERGY: idle + speedbrake backward pass over a permissive proxy path.
if ~isempty(inf_store)
    n_inf = numel(inf_store);
    fprintf('\n=== INFEASIBLE VERIFICATION (%d samples stored) ===\n', n_inf);
    verdicts = cell(1, n_inf);
    n_show = min(n_inf, 12);
    fig_inf = figure('Name', 'Infeasibility Verification', 'Color', 'w', ...
                     'Position', [40 40 1250 260*ceil(n_show/3)]);
    exit_slope = tan(abs(limits.gamma_min));
    for kk = 1:n_inf
        c = inf_store{kk};
        terr_s = c.y_terrain + limits.h_safe;
        exit_y = c.y_terrain(end) + limits.h_safe + 100;

        env_c = local_pullup_envelope(x_terrain, c.init, limits, p);       % (a)
        d_phys = max(terr_s - env_c);
        env_e = exit_y + exit_slope * (x_terrain(end) - x_terrain);        % (b)
        d_exit = max(terr_s - env_e);
        dist_launch = max(100, c.init.v0 * 0.8);                           % (c)
        x3e = x_terrain(1) + 3*dist_launch;
        y3e = c.init.y + 3*dist_launch*tan(c.init.gamma_rad);
        env_s = zeros(size(x_terrain));
        mt_ = x_terrain <= x3e;
        env_s(mt_)  = c.init.y + (x_terrain(mt_) - x_terrain(1))*tan(c.init.gamma_rad);
        env_s(~mt_) = y3e + (x_terrain(~mt_) - x3e)*tan(limits.gamma_max);
        env_s = min(env_s, limits.h_ceiling);
        d_schm = max(terr_s - env_s);
        en_ok = local_energy_feasible(x_terrain, c.y_terrain, c.init, limits, p); % (d)

        if d_phys > 1e-6
            verdicts{kk} = 'PHYSICALLY-REAL';
        elseif d_exit > 1e-6
            verdicts{kk} = 'EXIT-CONDITION';
        elseif ~en_ok
            verdicts{kk} = 'ENERGY-REAL';
        elseif d_schm > 1e-6
            verdicts{kk} = 'SCHEME(tube)';
        else
            verdicts{kk} = 'SUSPECT';
        end
        fprintf('  run %4d | %-20s | %-15s | d_phys=%7.1f d_exit=%7.1f d_tube=%7.1f energy=%d\n', ...
            c.id, c.category, verdicts{kk}, d_phys, d_exit, d_schm, en_ok);

        if kk <= n_show
            subplot(ceil(n_show/3), 3, kk); hold on; grid on; box on;
            hh = gobjects(1, 6);
            hh(1) = plot(x_terrain, c.y_terrain, 'k', 'LineWidth', 1.2);
            hh(2) = plot(x_terrain, terr_s, 'm--', 'LineWidth', 0.8);
            hh(3) = plot(x_terrain, env_c, 'b-', 'LineWidth', 1.5);
            hh(4) = plot(x_terrain, env_s, 'c-.', 'LineWidth', 1.0);
            hh(5) = plot(x_terrain, env_e, 'g:', 'LineWidth', 1.2);
            hh(6) = plot(c.init.x, c.init.y, 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 6);
            bad = terr_s > env_c;
            if any(bad)
                plot(x_terrain(bad), terr_s(bad), 'r.', 'MarkerSize', 8);
            end
            hh_last = hh;
            title(sprintf('run %d | %s | %s', c.id, ...
                strrep(c.category, 'INF_', ''), verdicts{kk}), ...
                'FontSize', 8, 'Interpreter', 'none');
            set(gca, 'FontSize', 7, 'TickDir', 'out');
        end
    end
    if n_show > 0
        lg = legend(hh_last, {'terrain', 'terrain+h_{safe}', 'pull-up envelope', 'tube envelope', ...
                     'exit dive envelope', 'P_1'}, 'Orientation', 'horizontal', 'FontSize', 8);
        set(lg, 'Position', [0.20 0.005 0.6 0.025]);
    end
    nReal = nnz(strcmp(verdicts, 'PHYSICALLY-REAL')) + nnz(strcmp(verdicts, 'ENERGY-REAL'));
    nExit = nnz(strcmp(verdicts, 'EXIT-CONDITION'));
    nSchm = nnz(strcmp(verdicts, 'SCHEME(tube)'));
    nSusp = nnz(strcmp(verdicts, 'SUSPECT'));
    fprintf('  SAMPLE SUMMARY (%d shown): REAL=%d | EXIT-CONDITION=%d | SCHEME=%d | SUSPECT(possibly over-conservative)=%d\n', ...
        n_inf, nReal, nExit, nSchm, nSusp);
else
    fprintf('\n[INFO] No stored infeasible runs -> per-case figures skipped.\n');
end

% --- CENSUS over EVERY declined instance (not just the stored sample) ------
%  This is the audit that answers "did the planner decline cases that are
%  genuinely impossible, or cases it was merely too conservative about?".
vAll = {results.verdict};
mInf = strcmp({results.status}, 'INFEASIBLE');
vInf = vAll(mInf);
cReal = nnz(strcmp(vInf, 'PHYSICALLY-REAL')) + nnz(strcmp(vInf, 'ENERGY-REAL'));
cExit = nnz(strcmp(vInf, 'EXIT-CONDITION'));
cSchm = nnz(strcmp(vInf, 'SCHEME(tube)'));
cSusp = nnz(strcmp(vInf, 'SUSPECT'));
nInf  = nnz(mInf);
fprintf('\n=== NECESSARY-CONDITION CENSUS OVER ALL %d DECLINED RUNS ===\n', nInf);
fprintf('  PHYSICALLY-REAL + ENERGY-REAL : %5d (%5.2f%%)  proven infeasible for any planner\n', ...
    cReal, 100*cReal/max(nInf,1));
fprintf('  EXIT-CONDITION                : %5d (%5.2f%%)  exit boundary condition\n', ...
    cExit, 100*cExit/max(nInf,1));
fprintf('  SCHEME(tube)                  : %5d (%5.2f%%)  planner conservatism\n', ...
    cSchm, 100*cSchm/max(nInf,1));
fprintf('  SUSPECT                       : %5d (%5.2f%%)  no necessary condition violated\n', ...
    cSusp, 100*cSusp/max(nInf,1));
fprintf('  Note: a violated necessary condition PROVES infeasibility for any planner;\n');
fprintf('        a satisfied one proves nothing, so the last two rows are an upper\n');
fprintf('        bound on this scheme''s conservatism, not a feasibility claim.\n');

%% 6) FIGURES ---------------------------------------------------------------
% --- F1: category distribution ---
all_cats = [{'SUCCESS'}, fail_cats, inf_cats];
cnts = cellfun(@(c) nnz(strcmp(cat_, c)), all_cats);
figure('Name', 'F1 Outcome Category Distribution', 'Color', 'w', 'Position', [60 60 1050 480]);
bar(cnts, 'FaceColor', [0.35 0.45 0.75]); grid on; box on;
set(gca, 'XTick', 1:numel(all_cats), 'XTickLabel', all_cats, ...
    'TickLabelInterpreter', 'none', 'XTickLabelRotation', 40, 'FontSize', 9);
ylabel('Number of runs');
title(sprintf('Outcome categories (N=%d valid scenarios)', n_valid), 'Interpreter', 'none');
for c = 1:numel(all_cats)
    if cnts(c) > 0
        text(c, cnts(c), sprintf('%d', cnts(c)), 'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'bottom', 'FontSize', 8);
    end
end

% --- F2: terrain type x outcome + failure-category heat map ---
figure('Name', 'F2 Terrain Type Analysis', 'Color', 'w', 'Position', [80 80 1150 520]);
subplot(1, 2, 1);
bar([type_succ; type_fail; type_inf]', 'stacked'); grid on; box on;
set(gca, 'XTick', 1:n_types, 'XTickLabel', type_names, ...
    'TickLabelInterpreter', 'none', 'XTickLabelRotation', 40, 'FontSize', 9);
legend({'success', 'fail', 'infeasible'}, 'Location', 'best');
ylabel('Number of runs'); title('Outcome by terrain type', 'Interpreter', 'none');
subplot(1, 2, 2);
hm = zeros(numel(fail_cats), n_types);
for c = 1:numel(fail_cats)
    for t = 1:n_types
        hm(c, t) = nnz(strcmp(cat_, fail_cats{c}) & tid == t);
    end
end
imagesc(hm); colorbar;
set(gca, 'XTick', 1:n_types, 'XTickLabel', type_names, 'XTickLabelRotation', 40, ...
    'YTick', 1:numel(fail_cats), 'YTickLabel', fail_cats, ...
    'TickLabelInterpreter', 'none', 'FontSize', 8);
title('Failure category x terrain type', 'Interpreter', 'none');

% --- F3: limit metric histograms (success blue / fail red) ---
figure('Name', 'F3 Limit Metrics', 'Color', 'w', 'Position', [100 60 1250 640]);
local_dual_hist(1, [results.min_cl], mS, mF, limits.h_safe, ...
    'min clearance [m]', 'h_{safe}');
local_dual_hist(2, [results.kappa_ratio], mS, mF, 1.0, ...
    'max \kappa / \kappa_{allow}', 'limit');
local_dual_hist(3, [results.slope_ratio], mS, mF, 1.0, ...
    'max |dy/dx| / tan\gamma_{max}', 'limit');
local_dual_hist(4, [results.nz_max], mS, mF, limits.n_work_max, ...
    'max N_z [g]', 'n_{work}');
local_dual_hist(5, [results.nz_min], mS, mF, limits.n_work_min, ...
    'min N_z [g]', 'n_{work}');
local_dual_hist(6, [results.stall_ratio], mS, mF, 1.0, ...
    'min V/V_{min} (stall margin)', 'limit');
local_dual_hist(7, [results.ovs_ratio], mS, mF, 1.02, ...
    'max V/V_{max} (overspeed)', '1.02');
sgtitle('Limit metrics: success (blue) vs fail (red)', 'Interpreter', 'none');

% --- F4: operational statistics ---
figure('Name', 'F4 Operational Statistics', 'Color', 'w', 'Position', [120 80 1150 520]);
subplot(2, 2, 1);
ts = [results.t_solve]; ts = ts(mS | mF | mI) * 1000;
if ~isempty(ts)
    histogram(ts, 50, 'FaceColor', [0.3 0.5 0.7]); grid on; box on;
    xline(mean(ts), 'r--', 'LineWidth', 1.5);
    xline(prctile(ts, 99), 'k:', 'LineWidth', 1.5);
    title(sprintf('Solve time (mean %.0f ms, p99 %.0f ms)', mean(ts), prctile(ts, 99)), ...
        'Interpreter', 'none');
    xlabel('ms'); ylabel('frequency');
end
subplot(2, 2, 2);
bar([nnz(mS | mF) - nBR - nAC, nBR, nAC], 'FaceColor', [0.5 0.6 0.4]); grid on; box on;
set(gca, 'XTickLabel', {'level entry', 'BRAKE', 'ACCEL'}, 'TickLabelInterpreter', 'none');
title('Prepended-segment usage', 'Interpreter', 'none'); ylabel('runs');
subplot(2, 2, 3);
edges_g = -15:5:20; rates_g = nan(1, numel(edges_g)-1); labels_g = cell(1, numel(edges_g)-1);
g0v = [results.gamma0_deg];
for b = 1:numel(edges_g)-1
    mb = solv & g0v >= edges_g(b) & g0v < edges_g(b+1);
    if nnz(mb) > 3, rates_g(b) = 100*nnz(mb & mS)/nnz(mb); end
    labels_g{b} = sprintf('%d..%d', edges_g(b), edges_g(b+1));
end
bar(rates_g, 'FaceColor', [0.7 0.5 0.4]); grid on; box on; ylim([0 105]);
set(gca, 'XTickLabel', labels_g, 'TickLabelInterpreter', 'none');
xlabel('\gamma_0 [deg]'); ylabel('success %');
title('Success by launch angle', 'Interpreter', 'none');
subplot(2, 2, 4);
v0v = [results.v0];
edges_v = [84 120 160 200 240 280 305];
rates_v = nan(1, numel(edges_v)-1); labels_v = cell(1, numel(edges_v)-1);
for b = 1:numel(edges_v)-1
    mb = solv & v0v >= edges_v(b) & v0v < edges_v(b+1);
    if nnz(mb) > 3, rates_v(b) = 100*nnz(mb & mS)/nnz(mb); end
    labels_v{b} = sprintf('%d..%d', edges_v(b), edges_v(b+1));
end
bar(rates_v, 'FaceColor', [0.4 0.6 0.7]); grid on; box on; ylim([0 105]);
set(gca, 'XTickLabel', labels_v, 'TickLabelInterpreter', 'none');
xlabel('v_0 [m/s]'); ylabel('success %');
title('Success by entry speed (corner ~160 m/s)', 'Interpreter', 'none');

% --- F5: IC coverage scatter ---
figure('Name', 'F5 IC Coverage', 'Color', 'w', 'Position', [140 100 1150 500]);
subplot(1, 2, 1); hold on; grid on; box on;
hh = gobjects(0); lbl = {};
if ~isempty(rej_log)
    hh(end+1) = plot(rej_log(:, 3), rej_log(:, 4), 'x', 'Color', [0.75 0.75 0.75], 'MarkerSize', 4);
    lbl{end+1} = 'pre-screened';
end
if any(mI), hh(end+1) = plot(g0v(mI), v0v(mI), 'o', 'Color', [0.55 0.55 0.55], 'MarkerSize', 4); lbl{end+1} = 'infeasible'; end
if any(mS), hh(end+1) = plot(g0v(mS), v0v(mS), 'g.', 'MarkerSize', 7); lbl{end+1} = 'success'; end
if any(mF), hh(end+1) = plot(g0v(mF), v0v(mF), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 5); lbl{end+1} = 'FAIL'; end
xlabel('\gamma_0 [deg]'); ylabel('v_0 [m/s]');
if ~isempty(hh), legend(hh, lbl, 'Location', 'best'); end
title('Initial-condition space: outcome distribution', 'Interpreter', 'none');
subplot(1, 2, 2); hold on; grid on; box on;
h0agl = [results.h0_agl];
hh = gobjects(0); lbl = {};
if any(mI), hh(end+1) = plot(g0v(mI), h0agl(mI), 'o', 'Color', [0.55 0.55 0.55], 'MarkerSize', 4); lbl{end+1} = 'infeasible'; end
if any(mS), hh(end+1) = plot(g0v(mS), h0agl(mS), 'g.', 'MarkerSize', 7); lbl{end+1} = 'success'; end
if any(mF), hh(end+1) = plot(g0v(mF), h0agl(mF), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 5); lbl{end+1} = 'FAIL'; end
xlabel('\gamma_0 [deg]'); ylabel('h_0 - max terrain (first 2 km) [m]');
if ~isempty(hh), legend(hh, lbl, 'Location', 'best'); end
title('Entry altitude band', 'Interpreter', 'none');

%% 7) SAMPLE FAILURE ANALYSES (CASE STUDY) ---------------------------------
if ~isempty(fail_store)
    % severity score: violation magnitude, normalised per category
    sev = zeros(1, numel(fail_store)); cats_fs = cell(1, numel(fail_store));
    for kk = 1:numel(fail_store)
        c = fail_store{kk}; cats_fs{kk} = c.category;
        if isempty(c.Path), sev(kk) = -1; continue; end % nothing to plot
        M = local_path_metrics(c.Path, c.Profile, c.init, x_terrain, c.y_terrain, limits, p);
        switch c.category
            case 'FAIL_TERRAIN',       sev(kk) = (limits.h_safe - M.min_cl)/limits.h_safe;
            case 'FAIL_CURVATURE',     sev(kk) = M.kappa_ratio - 1;
            case 'FAIL_SLOPE',         sev(kk) = M.slope_ratio - 1;
            case 'FAIL_STALL',         sev(kk) = 1.0 - M.stall_ratio;
            case {'FAIL_G_STRUCTURAL','FAIL_G_OPERATIONAL'}
                sev(kk) = max(M.nz_max - limits.n_work_max, limits.n_work_min - M.nz_min) ...
                          / limits.n_work_max;
            case 'FAIL_OVERSPEED',     sev(kk) = M.ovs_ratio - 1.0;
            otherwise,                 sev(kk) = 0;
        end
    end
    [~, order] = sort(sev, 'descend');
    picks = order(1);
    for kk = order(2:end)
        if numel(picks) >= cfg.n_case_study, break; end
        if ~strcmp(cats_fs{kk}, cats_fs{picks(1)}) && sev(kk) > 0
            picks(end+1) = kk; %#ok<SAGROW>
        end
    end
    if numel(picks) < cfg.n_case_study && numel(order) >= 2 && sev(order(2)) > 0
        picks = unique([picks, order(2)], 'stable');
    end

    fprintf('\n=============== SAMPLE FAILURE ANALYSES ===============\n');
    for pp = 1:numel(picks)
        c = fail_store{picks(pp)};
        if isempty(c.Path), continue; end
        [M, V] = local_path_metrics(c.Path, c.Profile, c.init, x_terrain, c.y_terrain, limits, p);
        px = c.Path.x(:).'; py = c.Path.y(:).';
        % station index of the violation (depends on the category)
        switch c.category
            case 'FAIL_TERRAIN',   iv = M.idx_cl;
            case 'FAIL_CURVATURE', iv = M.idx_kap;
            case 'FAIL_SLOPE',     iv = M.idx_slope;
            case 'FAIL_STALL',     iv = M.idx_stall;
            case 'FAIL_G_STRUCTURAL', if M.nz_max > limits.n_limit_max, iv = M.idx_nzmax; else, iv = M.idx_nzmin; end
            case 'FAIL_G_OPERATIONAL', if M.nz_max > limits.n_work_max + 0.2, iv = M.idx_nzmax; else, iv = M.idx_nzmin; end
            case 'FAIL_OVERSPEED', iv = M.idx_ovs;
            otherwise,             iv = 1;
        end
        x_frac = 100*(px(iv) - px(1))/(px(end) - px(1));

        figure('Name', sprintf('CASE %d: run %d', pp, c.id), 'Color', 'w', ...
               'Position', [160+30*pp 40 950 820]);
        subplot(3, 1, 1); hold on; grid on; box on;
        plot(x_terrain, c.y_terrain, 'k', 'LineWidth', 1.4);
        plot(x_terrain, c.y_terrain + limits.h_safe, 'm--', 'LineWidth', 0.9);
        plot(px, py, 'b-', 'LineWidth', 1.8);
        if ~isempty(c.CP)
            plot(c.CP(1, :), c.CP(2, :), 'ro--', 'LineWidth', 0.8, 'MarkerSize', 4);
        end
        plot(px(iv), py(iv), 'rp', 'MarkerFaceColor', 'r', 'MarkerSize', 14);
        legend({'terrain', 'terrain+h_{safe}', 'path', 'CP', 'violation'}, 'Location', 'best');
        ylabel('altitude [m]');
        title(sprintf('run %d | %s | %s | type: %s | g0=%+.1f deg, v0=%.0f m/s', ...
            c.id, c.category, c.msg, c.type_name, ...
            rad2deg(c.init.gamma_rad), c.init.v0), 'Interpreter', 'none', 'FontSize', 10);

        subplot(3, 1, 2); hold on; grid on; box on;
        plot(px, c.Profile.V_final, 'b-', 'LineWidth', 1.6);
        plot(px, c.Profile.V_limit, 'r--', 'LineWidth', 1.0);
        vM_plot = V.vmax_real; vM_plot(~isfinite(vM_plot)) = NaN;
        plot(px, vM_plot, 'Color', [0.75 0.1 0.55], 'LineWidth', 1.0);
        vm_plot = V.vmin_real; vm_plot(~isfinite(vm_plot)) = NaN;
        plot(px, vm_plot, 'Color', [0.85 0.55 0.1], 'LineWidth', 1.0);
        plot(px(iv), c.Profile.V_final(iv), 'rp', 'MarkerFaceColor', 'r', 'MarkerSize', 12);
        legend({'V_{final}', 'V_{limit} (fbga)', 'V_{max} (actual)', 'V_{min} (actual)', 'violation'}, ...
            'Location', 'best');
        ylabel('speed [m/s]'); ylim([0, limits.v_max + 40]);

        subplot(3, 1, 3); hold on; grid on; box on;
        hnz = plot(px, c.Profile.Nz, 'b-', 'LineWidth', 1.4);
        hw = yline(limits.n_work_max, 'k--'); yline(limits.n_work_min, 'k--');
        hl = yline(limits.n_limit_max, 'r:'); yline(limits.n_limit_min, 'r:');
        plot(px(iv), c.Profile.Nz(iv), 'rp', 'MarkerFaceColor', 'r', 'MarkerSize', 12);
        ylabel('N_z [g]'); xlabel('range [m]');
        legend([hnz, hw, hl], {'N_z', 'n_{work}', 'n_{limit}'}, 'Location', 'best');

        % --- written diagnosis ---
        i1 = max(1, iv-5); i2 = min(numel(px), iv+5);
        terr_loc = interp1(x_terrain, c.y_terrain, px(i1:i2), 'linear', 'extrap');
        tslope = rad2deg(atan(max(abs(diff(terr_loc) ./ max(diff(px(i1:i2)), 1e-6)))));
        fprintf('\n--- CASE %d: run %d (%s, terrain: %s) ---\n', pp, c.id, c.category, c.type_name);
        fprintf('  Message          : %s\n', c.msg);
        fprintf('  IC               : g0=%+.1f deg | v0=%.0f m/s | h0=%.0f m\n', ...
            rad2deg(c.init.gamma_rad), c.init.v0, c.init.y);
        fprintf('  Violation at     : x=%.0f m (%% of path: %.0f)\n', px(iv), x_frac);
        fprintf('  At that point    : V=%.0f m/s | Nz=%.2f g | gamma=%+.1f deg | clearance=%.1f m\n', ...
            c.Profile.V_final(iv), c.Profile.Nz(iv), rad2deg(V.gam(iv)), V.clr(iv));
        fprintf('  Terrain slope    : %.1f deg (+-5 stations)\n', tslope);
        switch c.category
            case 'FAIL_SLOPE'
                if iv <= 5 || iv >= numel(px) - 5
                    fprintf('  DIAGNOSIS: violation at the path end -> likely a gradient end-point artifact;\n');
                    fprintf('        if core-trim still caught it, the end segment really is steep.\n');
                elseif x_frac > 85
                    fprintf('  DIAGNOSIS: slope exceeded in the exit dive segment. The pn/pn_m1 setup\n');
                    fprintf('        may force the descent steeper than gamma_min (exit tube too narrow).\n');
                else
                    fprintf('  DIAGNOSIS: slope exceeded in the interior -> elastic-band convergence poor\n');
                    fprintf('        or the dy_max clamp limited the correction.\n');
                end
            case 'FAIL_CURVATURE'
                if M.kappa_sign > 0
                    fprintf('  DIAGNOSIS: pull-up violation (valley floor / before a peak). The CP that\n');
                    fprintf('        the hammer raised may have sharpened curvature in the next valley.\n');
                else
                    fprintf('  DIAGNOSIS: push-over violation (over a peak). Negative G ceiling exceeded;\n');
                    fprintf('        the peak CP may have been raised too far.\n');
                end
            case 'FAIL_STALL'
                fprintf('  DIAGNOSIS: required CL > CL_max over a sharp peak. V=%.0f < V_min=%.0f m/s.\n', ...
                    c.Profile.V_final(iv), M.vmin_at_stall);
                if c.init.v0 < limits.v_corner
                    fprintf('        Entry speed below corner (%.0f < %.0f) -> the ACCEL prepend segment\n', ...
                        c.init.v0, limits.v_corner);
                    fprintf('        may have been insufficient.\n');
                end
            case 'FAIL_TERRAIN'
                fprintf('  DIAGNOSIS: clearance deficit %.1f m. Hammer tolerance / early exit, or\n', ...
                    limits.h_safe - M.min_cl);
                fprintf('        leakage between the spline and terrain sampling.\n');
            case {'FAIL_G_STRUCTURAL', 'FAIL_G_OPERATIONAL'}
                fprintf('  DIAGNOSIS: G exceeded. The FBGA command smoothing (PT1) lag can produce a\n');
                fprintf('        transient overshoot; or the curvature ceiling clashes with the speed profile.\n');
            case 'FAIL_OVERSPEED'
                fprintf('  DIAGNOSIS: instantaneous speed ceiling exceeded, %% over = %.1f (V=%.0f, V_max=%.0f m/s).\n', ...
                    100*(M.ovs_ratio - 1), c.Profile.V_final(iv), M.vmax_at_ovs);
                if M.overspeed > 1.0
                    fprintf('        Ceiling is KINEMATIC (V_ne/Mach): structural/aerodynamic exceedance.\n');
                else
                    fprintf('        Ceiling comes from CURVATURE: at that station the load factor / negative-CL\n');
                    fprintf('        limit could not be met, the aircraft was not slowed enough (weak braking).\n');
                end
        end
    end
    fprintf('==============================================================\n');
else
    fprintf('\n[INFO] No failed runs -> case study skipped.\n');
end

%% 8) SAVE -----------------------------------------------------------------
if cfg.save_results
    % -v7, not -v7.3: the HDF5 backend stores every field of every element of a
    % 10,000-entry struct array as its own dataset, which inflated the file to
    % ~156 MB. -v7 is compressed, an order of magnitude smaller here, and is
    % readable by scipy.io.loadmat without HDF5 tooling.
    save('mc_results.mat', 'results', 'fail_store', 'inf_store', ...
         'rej_log', 'rej_stats', 'cfg', 'limits', 'p', '-v7');
    fprintf('\nResults saved to mc_results.mat.\n');
end

% REPRO NOTE: to reproduce run number i:
%   rng(cfg.seed0 + i, 'twister');
%   [y_terrain, ~] = local_make_terrain(mod(i-1,10)+1, x_terrain);  % (first attempt)
%   [init_state, ~] = local_sample_ic(...);  % identical when called in the same order
%   (if the IC was rejected, the retry sequence repeats identically too, so the
%    reproduced run matches the original exactly)

%% 9) PUBLICATION FIGURES ---------------------------------------------------
%  Figure generation lives in a separate file, mc_figures.m, so that
%  reworking a figure does not require re-running 10000 scenarios. It can also
%  be run standalone from the saved mc_results.mat:
%      mc_figures                      % reads mc_results.mat
%      mc_figures('mc_results.mat', 'figs_pub')
if exist('mc_figures', 'file') == 2
    try
        mc_figures(struct('results', results, 'limits', limits, 'rej_log', rej_log));
    catch ME_fig
        fprintf('[WARNING] Publication figures could not be generated: %s\n', ME_fig.message);
    end
else
    fprintf('[INFO] mc_figures.m not found -> publication figures skipped.\n');
end

%% ========================================================================
%  LOCAL FUNCTIONS
%% ========================================================================

function res = local_blank_result()
    res = struct('id', NaN, 'type_id', NaN, 'type_name', '', ...
        'status', '', 'category', '', 'msg', '', 't_solve', NaN, ...
        'gamma0_deg', NaN, 'v0', NaN, 'h0', NaN, 'h0_agl', NaN, ...
        'difficulty', NaN, 'terr_max_slope_deg', NaN, 'terr_elev_range', NaN, ...
        'min_cl', NaN, 'kappa_ratio', NaN, 'kappa_sign', NaN, ...
        'slope_ratio', NaN, 'slope_ratio_full', NaN, 'stall_ratio', NaN, ...
        'nz_max', NaN, 'nz_min', NaN, 'v_max', NaN, 'v_min', NaN, ...
        'overspeed', NaN, 'ovs_ratio', NaN, 'ic_energy_gap', NaN, ...
        'viol_terrain', NaN, 'viol_curv', NaN, 'viol_slope', NaN, ...
        'viol_stall', NaN, 'viol_gs', NaN, 'viol_go', NaN, 'viol_ovs', NaN, ...
        'prepend_mode', 'NONE', 'prepend_s', 0, ...
        'verdict', '', 'd_phys', NaN, 'd_exit', NaN, 'd_schm', NaN, 'en_ok', NaN);
end

function [verdict, d_phys, d_exit, d_schm, en_ok] = ...
         local_infeasible_verdict(x_terrain, y_terrain, init, limits, p)
% Four independent NECESSARY-CONDITION tests on a declined instance.
%  A violated necessary condition proves that NO planner can fly the case;
%  a satisfied one proves nothing, so SCHEME/SUSPECT are "not proven either
%  way", not "feasible".
%   (a) PHYSICAL      : circular pull-up + gamma_max envelope at corner speed,
%                       the most permissive envelope there is.
%   (b) EXIT-CONDITION: terrain pierces the gamma_min descent envelope into
%                       the exit point.
%   (c) SCHEME (tube) : only the two-piece Phase-1 launch tube envelope is
%                       pierced, i.e. the cause is planner conservatism.
%   (d) ENERGY        : idle + speed brake backward pass over a permissive
%                       proxy path.
    terr_s = y_terrain + limits.h_safe;
    exit_y = y_terrain(end) + limits.h_safe + 100;

    env_c  = local_pullup_envelope(x_terrain, init, limits, p);              % (a)
    d_phys = max(terr_s - env_c);

    env_e  = exit_y + tan(abs(limits.gamma_min)) * (x_terrain(end) - x_terrain);   % (b)
    d_exit = max(terr_s - env_e);

    dist_launch = max(100, init.v0 * 0.8);                                   % (c)
    x3e = x_terrain(1) + 3*dist_launch;
    y3e = init.y + 3*dist_launch*tan(init.gamma_rad);
    env_s = zeros(size(x_terrain));
    mt_ = x_terrain <= x3e;
    env_s(mt_)  = init.y + (x_terrain(mt_) - x_terrain(1))*tan(init.gamma_rad);
    env_s(~mt_) = y3e + (x_terrain(~mt_) - x3e)*tan(limits.gamma_max);
    env_s = min(env_s, limits.h_ceiling);
    d_schm = max(terr_s - env_s);

    en_ok = local_energy_feasible(x_terrain, y_terrain, init, limits, p);    % (d)

    if d_phys > 1e-6
        verdict = 'PHYSICALLY-REAL';
    elseif d_exit > 1e-6
        verdict = 'EXIT-CONDITION';
    elseif ~en_ok
        verdict = 'ENERGY-REAL';
    elseif d_schm > 1e-6
        verdict = 'SCHEME(tube)';
    else
        verdict = 'SUSPECT';
    end
end

function res = local_copy_metrics(res, M)
    res.min_cl = M.min_cl; res.kappa_ratio = M.kappa_ratio; res.kappa_sign = M.kappa_sign;
    res.slope_ratio = M.slope_ratio; res.slope_ratio_full = M.slope_ratio_full;
    res.stall_ratio = M.stall_ratio; res.nz_max = M.nz_max; res.nz_min = M.nz_min;
    res.v_max = M.v_max; res.v_min = M.v_min; res.overspeed = M.overspeed;
    res.ovs_ratio = M.ovs_ratio; res.ic_energy_gap = M.ic_energy_gap;
    res.viol_terrain = double(M.viol_terrain); res.viol_curv = double(M.viol_curv);
    res.viol_slope = double(M.viol_slope); res.viol_stall = double(M.viol_stall);
    res.viol_gs = double(M.viol_gs); res.viol_go = double(M.viol_go);
    res.viol_ovs = double(M.viol_ovs);
end

function cat_out = local_parse_infeasible(wmsg)
    if contains(wmsg, 'INFEASIBLE_TURN_FIT'),           cat_out = 'INF_TURN_FIT';
    elseif contains(wmsg, 'INFEASIBLE_ENTRY_SPEED'),    cat_out = 'INF_ENTRY_SPEED';
    elseif contains(wmsg, 'INFEASIBLE_CLIMB_ENVELOPE'), cat_out = 'INF_CLIMB_ENVELOPE';
    elseif contains(wmsg, 'INFEASIBLE_KINEMATIC'),      cat_out = 'INF_KINEMATIC';
    elseif contains(wmsg, 'INFEASIBLE_TRAJECTORY'),     cat_out = 'INF_TRAJECTORY';
    elseif contains(wmsg, 'INFEASIBLE_GEOMETRY'),       cat_out = 'INF_GEOMETRY';
    else,                                               cat_out = 'INF_UNKNOWN';
    end
end

% ------------------------------------------------------------------------
function [y, meta] = local_make_terrain(type_id, x)
% 10 terrain families. trend: the component the edge taper is NOT applied to
% (wall/ramp/descent must stay flat at the far end); fluct: the fluctuation the
% edge taper IS applied to.
    N = numel(x); dx = x(2) - x(1); L = x(end) - x(1);
    tri = @(t) 2*abs(2*(t - floor(t + 0.5))) - 1;   % unit-period triangle wave in [-1,1]
    difficulty = rand();
    base = 400 + 700*rand();
    trend = base * ones(1, N);
    fluct = zeros(1, N);
    switch type_id
        case 1  % FLAT-MILD: long wavelength, low amplitude
            for ii = 1:2
                wl = 4000 + 4000*rand(); amp = 40 + 120*rand()*difficulty;
                fluct = fluct + amp*sin(2*pi*x/wl + 2*pi*rand());
            end
        case 2  % ROLLING HILLS: medium-scale smooth hills
            for ii = 1:3
                wl = 2000 + 3000*rand(); amp = (150 + 250*rand())*(0.5 + 0.5*difficulty);
                fluct = fluct + amp*sin(2*pi*x/wl + 2*pi*rand());
            end
            for ii = 1:3
                wl = 700 + 900*rand(); amp = (50 + 120*rand())*(0.5 + 0.5*difficulty);
                fluct = fluct + amp*sin(2*pi*x/wl + 2*pi*rand());
            end
        case 3  % SHARP MOUNTAINS: large + medium scale + fractal detail
            for ii = 1:(2 + randi(2))
                wl = 3000 + 5000*rand(); amp = (300 + 500*rand())*difficulty;
                fluct = fluct + amp*sin(2*pi*x/wl + 2*pi*rand());
            end
            for ii = 1:(4 + randi(3))
                wl = 800 + 1500*rand(); amp = (100 + 300*rand())*difficulty;
                fluct = fluct + amp*sin(2*pi*x/wl + 2*pi*rand());
            end
            fluct = fluct + local_fractal(x, dx, 30 + 50*rand()*difficulty);
        case 4  % SAWTOOTH: triangle-wave ridges
            for ii = 1:2
                wl = 900 + 1100*rand(); amp = (200 + 400*rand())*max(difficulty, 0.3);
                fluct = fluct + amp*tri(x/wl + rand());
            end
            fluct = fluct + (30 + 60*rand())*sin(2*pi*x/(500 + 500*rand()));
        case 5  % ISOLATED PEAKS: Gaussian summits
            for ii = 1:(1 + randi(3))
                xc = L*(0.15 + 0.70*rand()); sg = 250 + 550*rand();
                amp = (300 + 600*rand())*max(difficulty, 0.35);
                fluct = fluct + amp*exp(-0.5*((x - xc)/sg).^2);
            end
            fluct = fluct + (40 + 60*rand())*sin(2*pi*x/(3000 + 3000*rand()));
        case 6  % CANYON: high plateau + deep valley(s)
            trend = (900 + 600*rand())*ones(1, N);
            for ii = 1:(1 + randi(1))
                xc = L*(0.30 + 0.40*rand()); sg = 500 + 600*rand();
                dep = (400 + 500*rand())*max(difficulty, 0.4);
                fluct = fluct - dep*exp(-0.5*((x - xc)/sg).^2);
            end
            fluct = fluct + (50 + 80*rand())*sin(2*pi*x/(1500 + 1500*rand()));
        case 7  % WALL: abrupt steep step (put in trend so the far end stays flat)
            H = (500 + 700*rand())*max(difficulty, 0.4);
            w = 120 + 180*rand(); xc = L*(0.30 + 0.40*rand());
            trend = trend + H*0.5*(1 + tanh((x - xc)/w));
            for ii = 1:2
                wl = 2500 + 2500*rand(); amp = 60 + 120*rand();
                fluct = fluct + amp*sin(2*pi*x/wl + 2*pi*rand());
            end
        case 8  % RAMP: steadily rising trend (stresses the climb)
            H = (1200 + 1500*rand())*max(difficulty, 0.35);
            trend = trend + H*(x/L).^(1 + 0.8*rand());
            for ii = 1:3
                wl = 1200 + 2000*rand(); amp = (80 + 180*rand())*max(difficulty, 0.3);
                fluct = fluct + amp*sin(2*pi*x/wl + 2*pi*rand());
            end
        case 9  % DESCENT: falling trend (stresses the dive / push-over)
            H = (1000 + 1200*rand())*max(difficulty, 0.35);
            trend = trend + H*(1 - (x/L).^(1 + 0.6*rand()));
            for ii = 1:3
                wl = 1200 + 2000*rand(); amp = (80 + 180*rand())*max(difficulty, 0.3);
                fluct = fluct + amp*sin(2*pi*x/wl + 2*pi*rand());
            end
        otherwise  % 10: FRACTAL MIX (same style as generate_realistic_terrain_v2)
            for ii = 1:(2 + randi(2))
                wl = 3000 + 5000*rand(); amp = (200 + 600*rand())*difficulty;
                fluct = fluct + amp*sin(2*pi*x/wl + 2*pi*rand());
            end
            for ii = 1:(3 + randi(4))
                wl = 800 + 1500*rand(); amp = (100 + 300*rand())*difficulty;
                fluct = fluct + amp*sin(2*pi*x/wl + 2*pi*rand());
            end
            for ii = 1:randi([0, 5])
                xc = L*(0.15 + 0.70*rand()); sg = 300 + 700*rand();
                amp = (200 + 500*rand())*difficulty;
                fluct = fluct + amp*exp(-0.5*((x - xc)/sg).^2);
            end
            fluct = fluct + local_fractal(x, dx, (30 + 50*rand())*difficulty);
    end
    % common post-processing: edge taper on fluct ONLY, 10 m floor, light smoothing
    edge_taper = 500;
    tin  = 0.5*(1 - cos(pi*min(x, edge_taper)/edge_taper));
    tout = 0.5*(1 - cos(pi*min(L - x, edge_taper)/edge_taper));
    y = trend + fluct.*tin.*tout;
    y = max(y, 10);
    y = smoothdata(y, 'gaussian', 5);
    gr = diff(y)/dx;
    [pk, ~] = findpeaks(y, 'MinPeakProminence', 50);
    meta.difficulty = difficulty;
    meta.n_peaks = numel(pk);
    meta.elev_range = max(y) - min(y);
    meta.max_gradient_deg = rad2deg(atan(max(abs(gr))));
end

function f = local_fractal(x, dx, sigma_target)
% 1/f^beta shaped noise (spectral synthesis), rescaled to sigma_target.
    N = numel(x);
    white = randn(1, N); F = fft(white);
    freqs = (0:N-1)/(N*dx); freqs(1) = freqs(2);
    beta = 1.5 + 0.5*rand();
    shp = 1./(freqs + 1e-6).^(beta/2); shp(1) = 0;
    f = real(ifft(F.*shp));
    f = f/std(f)*sigma_target;
end

% ------------------------------------------------------------------------
function [init_state, verdict] = local_sample_ic(x_terrain, y_terrain, limits, p, cfg)
% Operational-envelope IC sampler with a NECESSARY-CONDITION prescreen.
% verdict: 'OK' | 'REJ_DIVE' | 'REJ_CLIMB' | 'REJ_ENERGY'
    init_state.x = x_terrain(1);
    init_state.alpha0 = deg2rad(2.86);
    total_range = x_terrain(end) - x_terrain(1);
    exit_y = y_terrain(end) + limits.h_safe + 100;

    idx_ahead = x_terrain < (x_terrain(1) + 2000);
    ahead_max = max(y_terrain(idx_ahead));
    init_state.y = ahead_max + (500 + 700*rand());     % U(500, 1200) m above the 2 km look-ahead max

    init_state.gamma_rad = deg2rad(-3 + 11*rand());    % U(-3, +8) deg, operational TF entry band
    a_sound = sqrt(1.4*287*(288.15 - 0.0065*init_state.y));
    v0 = (0.48 + 0.40*rand()) * a_sound;
    init_state.v0 = min(max(v0, 1.3*limits.v_stall), 0.95*limits.v_max);

    verdict = 'OK';
    % E1: exit condition. (i) the aircraft must be able to descend to the exit
    %     within the available range; (ii) the terrain must not pierce the
    %     gamma_min descent cone leading into the exit point.
    if init_state.y > exit_y + total_range*tan(abs(limits.gamma_min))
        verdict = 'REJ_DIVE'; return;
    end
    env_e = exit_y + tan(abs(limits.gamma_min)) * (x_terrain(end) - x_terrain);
    if any(y_terrain + limits.h_safe > env_e + 1e-6)
        verdict = 'REJ_DIVE'; return;
    end
    % E2: circular pull-up + gamma_max envelope (at corner speed; a true
    %     necessary condition)
    env = local_pullup_envelope(x_terrain, init_state, limits, p);
    if any(y_terrain + limits.h_safe > env + 1e-6)
        verdict = 'REJ_CLIMB'; return;
    end
    % E3 (optional): energy prescreen
    if cfg.use_energy_prescreen
        if ~local_energy_feasible(x_terrain, y_terrain, init_state, limits, p)
            verdict = 'REJ_ENERGY'; return;
        end
    end
end

% ------------------------------------------------------------------------
function env = local_pullup_envelope(x, init, limits, p)
% MAXIMUM-EFFORT pull-up envelope: from (x1,h0,gamma0), the arc that rotates to
% gamma_max at corner speed with maximum curvature, followed by the gamma_max
% straight line; clamped at h_ceiling. ANY flight path must satisfy
% y(x) <= env(x) (necessary condition). rho is held fixed at h0 (thinning air
% with altitude can only lower the envelope, so a fixed rho keeps the envelope
% permissive and the rejection safe).
    g = 9.81; T0 = 288.15;
    h0 = init.y; gam = init.gamma_rad;
    Th = T0 - 0.0065*h0;
    rho_h = 1.225*(1 - 0.0065*h0/T0)^5.2558797*(T0/Th);
    vc2 = 2*p.m*g*limits.n_work_max/(rho_h*p.s_ref*limits.CL_max_pos);

    N = numel(x);
    env = inf(1, N);
    i0 = find(x >= init.x, 1, 'first');
    if isempty(i0), return; end
    yy = h0; env(i0) = min(yy, limits.h_ceiling);
    nsub = 5;
    for i = i0:N-1
        ddx = (x(i+1) - x(i))/nsub;
        for ss = 1:nsub
            yy = yy + tan(gam)*ddx;
            kst = g*(limits.n_work_max - cos(gam))/vc2;
            gam = min(gam + kst/max(cos(gam), 0.2)*ddx, limits.gamma_max);
        end
        yy = min(yy, limits.h_ceiling);
        env(i+1) = yy;
    end
end

% ------------------------------------------------------------------------
function ok = local_energy_feasible(x, y_terr, init, limits, p)
% Conservative-permissive 1-D backward-pass speed feasibility check.
% Proxy path: smoothed (terrain + h_safe). If idle thrust plus full speedbrake
% cannot bring the aircraft down to the curvature-limited speed ceiling, the
% initial state is energetically infeasible.
    g = p.g0;
    y_path = smoothdata(y_terr + limits.h_safe, 'gaussian', 25);
    N = numel(x);
    dydx = gradient(y_path, x);
    gam = min(max(atan(dydx), limits.gamma_min), limits.gamma_max);
    kap = gradient(dydx, x) ./ (1 + dydx.^2).^1.5;
    vcap = limits.v_max*ones(1, N);
    pos = kap > 1e-9; neg = kap < -1e-9;
    vcap(pos) = sqrt(g*(limits.n_work_max - cos(gam(pos))) ./ kap(pos));
    vcap(neg) = sqrt(g*(limits.n_work_min - cos(gam(neg))) ./ kap(neg));
    vcap = min(vcap, limits.v_max);
    vcap = max(vcap, limits.v_corner);
    v = vcap;
    for i = N-1:-1:1
        dxx = x(i+1) - x(i);
        hh = y_path(i+1); vv = v(i+1);
        rho = 1.225*(1 - 0.0065*hh/288.15)^5.2558797;
        asd = sqrt(1.4*287*(288.15 - 0.0065*hh));
        M_ = vv/asd;
        CD0 = 0.0065 - 0.0022187*M_ - 0.01649*M_^2 + 0.043848*M_^3 - 0.028402*M_^4 + 0.005493*M_^5;
        D = 0.5*rho*vv^2*p.s_ref*(CD0 + p.CD_brake);
        a = -D/p.m - g*sin(gam(i+1));
        v(i) = min(vcap(i), sqrt(max(v(i+1)^2 - 2*a*dxx, limits.v_corner^2)));
    end
    ok = init.v0 <= v(1) + 2.0;
end

% ------------------------------------------------------------------------
function [M, V] = local_path_metrics(Path, Profile, init, x_terrain, y_terrain, limits, p)
% ALL limit metrics and violation flags for the generated path + profile.
% Second output V: per-station vectors used by the case-study plots.
    g = p.g0;
    px = Path.x(:).'; py = Path.y(:).';
    vf = Profile.V_final(:).';
    nz = Profile.Nz(:).';
    Np = numel(px);

    terr = interp1(x_terrain, y_terrain, px, 'linear', 'extrap');
    clr = py - terr;
    [M.min_cl, M.idx_cl] = min(clr);

    [~, gam, kap] = calc_derivatives(px, py);

    % MEASUREMENT ARTIFACT MASK: gradient-based kappa can produce spurious
    % spikes at the end stations (one-sided differences) and at the
    % prepended-segment / spline junction (jump in the x step). Those stations
    % are excluded from the kappa/stall scan; genuine geometric violations span
    % tens of stations, so they are never masked away.
    mask_ok = true(1, Np);
    mask_ok([1 2 max(1, Np-1):Np]) = false;
    dxs_ = diff(px);
    jmp = find(abs(dxs_(2:end) - dxs_(1:end-1)) > 0.5*max(abs(dxs_(1:end-1)), 1e-9)) + 1;
    for jq = jmp(:).'
        mask_ok(max(1, jq-2):min(Np, jq+2)) = false;
    end

    % altitude-dependent curvature ceiling (same core definition as the optimizer)
    T0 = 288.15;
    Ts = T0 - 0.0065*py;
    rhos = 1.225*(1 - 0.0065*py/T0).^5.2558797.*(T0./Ts);
    vc2 = 2*p.m*g*limits.n_work_max ./ (rhos*p.s_ref*limits.CL_max_pos);
    kpull = g*(limits.nz_max - cos(gam))./vc2;
    kpush = g*(limits.nz_min - cos(gam))./vc2;    % negative by construction
    r = zeros(size(kap));
    ip = kap > 0; r(ip) = kap(ip)./kpull(ip);
    im = kap < 0; r(im) = kap(im)./kpush(im);     % two negatives -> positive ratio
    r(~mask_ok) = 0;
    [M.kappa_ratio, M.idx_kap] = max(r);
    M.kappa_sign = sign(kap(M.idx_kap));
    if M.kappa_sign == 0, M.kappa_sign = 1; end

    % slope ratio (end-point gradient artifacts excluded: interior stations only)
    sr = abs(tan(gam))/tan(limits.gamma_max);
    if Np >= 7, core = 3:Np-2; else, core = 1:Np; end
    [M.slope_ratio, iis] = max(sr(core));
    M.idx_slope = core(1) - 1 + iis;
    M.slope_ratio_full = max(sr);

    % stall: V_final against the true (altitude + curvature dependent) V_min
    Apos = 0.5*rhos*p.s_ref*limits.CL_max_pos - p.m*kap;
    vmin = inf(size(Apos)); vp = Apos > 0;
    vmin(vp) = sqrt(p.m*g*cos(gam(vp))./Apos(vp));
    sratio = vf./vmin;
    sratio(~isfinite(vmin)) = Inf;   % the turn is impossible anyway: a curvature issue, not stall
    sratio(~mask_ok) = Inf;          % skip the end / junction artifact stations
    w0 = min(51, Np);                % start the scan past the launch tube (first 50 stations)
    [M.stall_ratio, jj] = min(sratio(w0:end));
    M.idx_stall = w0 - 1 + jj;
    M.vmin_at_stall = vmin(M.idx_stall);

    % G and speed
    [M.nz_max, M.idx_nzmax] = max(nz);
    [M.nz_min, M.idx_nzmin] = min(nz);
    M.v_max = max(vf); M.v_min = min(vf);
    askn = sqrt(1.4*287*(288.15 - 0.0065*py));
    vkin = min(limits.V_ne, limits.Mach_limit*askn);
    M.overspeed = max(vf - vkin);   % overshoot above the kinematic (V_ne/Mach) ceiling [m/s]

    % OVERSPEED RATIO: the mirror image of the stall ratio. V_min was the lower
    % bound; V_max is the upper one: min(kinematic, negative-CL, load-factor
    % ceiling) -- the same core as the V_lim of fbga5, but recomputed
    % INDEPENDENTLY from the path's ACTUAL geometry (fbga smooths its own V_lim
    % and clamps the profile to it; an independent measurement reveals whether
    % that clamp really held).
    Aneg = 0.5*rhos*p.s_ref*limits.CL_max_neg - p.m*kap;   % equilibrium at negative CL
    vmax = vkin;
    vn = Aneg > 0;
    vmax(vn) = min(vmax(vn), sqrt(p.m*g*cos(gam(vn))./Aneg(vn)));
    kp = kap > 0;   % pull-up: v^2*kappa/g + cos(gam) <= n_work_max
    vmax(kp) = min(vmax(kp), sqrt(max(0, limits.n_work_max - cos(gam(kp)))*g ./ kap(kp)));
    kn = kap < 0;   % push-over: ... >= n_work_min
    vmax(kn) = min(vmax(kn), sqrt(min(0, limits.n_work_min - cos(gam(kn)))*g ./ kap(kn)));
    oratio = vf./vmax;
    oratio(~isfinite(vmax) | vmax <= 0) = 0;   % ceiling undefined: not an overspeed
    oratio(~mask_ok) = 0;                      % skip the end / junction artifact stations
    [M.ovs_ratio, M.idx_ovs] = max(oratio);
    M.vmax_at_ovs = vmax(M.idx_ovs);

    % consistency of the initial speed with the profile
    M.ic_energy_gap = init.v0 - vf(1);

    % violation flags
    M.viol_terrain = M.min_cl < limits.h_safe - 0.5;
    M.viol_curv    = M.kappa_ratio > 1 + 1e-3;
    M.viol_slope   = M.slope_ratio > 1.005;
    % STALL THRESHOLD = 0.98: the tolerance is applied in the VIOLATION
    % direction only (FAIL once V/Vmin drops more than 2% below 1). The 2% band
    % mirrors the overspeed threshold (1.02) and rests on the same reasoning:
    % kappa is measured with finite differences, and noise in the denominator
    % can push the ratio marginally below 1.
    M.viol_stall   = M.stall_ratio < 0.98;
    M.viol_gs      = M.nz_max > limits.n_limit_max || M.nz_min < limits.n_limit_min;
    M.viol_go      = M.nz_max > limits.n_work_max + 0.05 || M.nz_min < limits.n_work_min - 0.05;
    % OVERSPEED THRESHOLD = 1.02 (instantaneous upper bound exceeded by more
    % than 2%). Mirror of the stall test, but the threshold is NOT 1.0: V_max
    % comes from the curvature ceiling and kappa is read from a finite
    % difference derivative, so a 1% noise band is not a genuine "braking was
    % not enough" event. Going past 2% does mean the aircraft could not be
    % slowed enough at that station (load factor / negative CL / Mach ceiling).
    M.viol_ovs     = M.ovs_ratio > 1.02;

    V.gam = gam; V.kap = kap; V.clr = clr; V.vmin_real = vmin; V.vkin = vkin;
    V.vmax_real = vmax;
end

% ------------------------------------------------------------------------
function local_dual_hist(sp, vals, mS, mF, lim, xlab, limlab)
% F3 helper: overlaid success (blue) / fail (red) histograms plus a limit line
    subplot(2, 4, sp); hold on; grid on; box on;
    vS = vals(mS); vS = vS(isfinite(vS));
    vF = vals(mF); vF = vF(isfinite(vF));
    if ~isempty(vS)
        histogram(vS, 40, 'FaceColor', [0.2 0.4 0.8], 'FaceAlpha', 0.65, 'EdgeColor', 'none');
    end
    if ~isempty(vF)
        histogram(vF, 40, 'FaceColor', [0.85 0.2 0.2], 'FaceAlpha', 0.65, 'EdgeColor', 'none');
    end
    if ~isempty(lim), xline(lim, 'k--', 'LineWidth', 1.6); end
    xlabel(xlab); ylabel('frequency');
    title(sprintf('%s (limit: %s)', xlab, limlab), 'FontSize', 9);
    set(gca, 'FontSize', 8);
end
