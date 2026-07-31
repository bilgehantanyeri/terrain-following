function mc_figures(src, out_dir, only)
% MC_FIGURES  Render the Monte Carlo v2 publication figures (no re-run needed).
%
%  Usage:
%    mc_figures                                  % reads mc_results.mat
%    mc_figures('mc_results.mat')             % reads the given .mat file
%    mc_figures(S)                               % S.results, S.limits, S.rej_log
%    mc_figures('mc_results.mat', 'figs_pub') % output folder
%    mc_figures([], [], 'time')                  % only the computation-time figure
%                                                   % ('limits' / 'coverage' / 'all')
%
%  Files produced (in out_dir, named as in the paper's \includegraphics calls):
%    monte_carlo_computational_time_histog_v5.png     -> paper figure 1
%    monte_carlo_kinodynamic_limits_histog_v7.png     -> paper figure 2 (2x2)
%    monte_carlo_ic_coverage_v1.png                   -> supplementary, not in the paper
%
%  NOTE: once the Monte Carlo has been run once and mc_results.mat saved,
%  running this file alone is enough to retouch the figures; the 10000
%  scenarios are not recomputed.

    if nargin < 1 || isempty(src), src = 'mc_results.mat'; end
    if nargin < 2 || isempty(out_dir), out_dir = 'figs_pub'; end
    if nargin < 3 || isempty(only), only = 'all'; end
    want = @(k) strcmpi(only, 'all') || strcmpi(only, k);

    % ---- load the data ----
    if ischar(src) || isstring(src)
        if ~exist(char(src), 'file')
            error('mc_figures:missing', '%s not found. Run the Monte Carlo first.', char(src));
        end
        S = load(char(src), 'results', 'limits', 'rej_log');
    else
        S = src;
    end
    results = S.results;  limits = S.limits;
    if isfield(S, 'rej_log'), rej_log = S.rej_log; else, rej_log = []; end

    if ~exist(out_dir, 'dir'), mkdir(out_dir); end

    % ---- outcome masks ----
    st = {results.status};
    mS = strcmp(st, 'SUCCESS');
    mF = strcmp(st, 'FAIL');
    mI = strcmp(st, 'INFEASIBLE');

    % WHICH SET IS PLOTTED?
    %  false -> successful runs only (mS).
    %  true  -> every run that produced a path (mS|mF), so failures are visible
    %           too. More honest, but then the caption has to say "over the
    %           solvable pool" and the few runs outside the limits show up.
    USE_SOLVABLE_POOL = false;
    if USE_SOLVABLE_POOL, sel = mS | mF; else, sel = mS; end

    fprintf('MC figures: %d successful, %d failed, %d infeasible (plotted: %d)\n', ...
            nnz(mS), nnz(mF), nnz(mI), nnz(sel));

    set(groot, 'defaultTextInterpreter', 'latex', ...
               'defaultAxesTickLabelInterpreter', 'latex', ...
               'defaultLegendInterpreter', 'latex');

    % ================= PAPER FIGURE 1: computation time =================
    F1 = struct('tick', 20, 'lab', 24, 'ann', 21, 'leg', 17, 'title', 22);
    ts_ms = [results.t_solve];  ts_ms = ts_ms(mS | mF | mI) * 1000;
    if ~isempty(ts_ms)
        % Echo the numbers the figure annotates, so the paper can be written
        % from the console rather than by reading them off the plot. The
        % distribution is right skewed, so the median is the headline figure
        % and the mean is reported only for completeness.
        fprintf(['\nComputation time over %d runs [ms]\n' ...
                 '  median : %8.1f\n  mean   : %8.1f\n' ...
                 '  p90    : %8.1f\n  p99    : %8.1f\n' ...
                 '  min    : %8.1f\n  max    : %8.1f\n'], ...
                numel(ts_ms), median(ts_ms), mean(ts_ms), ...
                prctile(ts_ms, 90), prctile(ts_ms, 99), min(ts_ms), max(ts_ms));
    end
    if ~isempty(ts_ms) && want('time')
        f = local_pub_fig(10, 9.5); hold on;
        % The distribution is strongly right skewed (median ~73 ms, 99th pct ~3.9 s),
        % so linear bins collapse 90% of the runs into the first two or three bars.
        % Log-spaced bins on a log axis show the bulk and the retry-ladder tail at once.
        ed = logspace(log10(max(1, min(ts_ms))), log10(max(ts_ms) * 1.05), 45);
        histogram(ts_ms, 'BinEdges', ed, 'FaceColor', [0.42 0.56 0.74], 'EdgeColor', 'w');
        set(gca, 'XScale', 'log');
        xline(median(ts_ms), '-', 'Color', [0.10 0.45 0.20], 'LineWidth', 4);
        xline(prctile(ts_ms, 90), '--', 'Color', [0.95 0.25 0.25], 'LineWidth', 4);
        xline(prctile(ts_ms, 99), ':', 'Color', [0.25 0.25 0.25], 'LineWidth', 4);
        text(0.97, 0.96, sprintf('Median: %.1f ms', median(ts_ms)), 'Units', 'normalized', ...
            'HorizontalAlignment', 'right', 'FontSize', F1.ann, 'Color', [0 0.35 0.12], ...
            'Interpreter', 'latex');
        text(0.97, 0.90, sprintf('90th Pct: %.1f ms', prctile(ts_ms, 90)), 'Units', 'normalized', ...
            'HorizontalAlignment', 'right', 'FontSize', F1.ann, 'Color', [0.85 0 0], ...
            'Interpreter', 'latex');
        text(0.97, 0.84, sprintf('99th Pct: %.1f ms', prctile(ts_ms, 99)), 'Units', 'normalized', ...
            'HorizontalAlignment', 'right', 'FontSize', F1.ann, 'Interpreter', 'latex');
        xlabel('Computational Execution Time (ms)', 'FontSize', F1.lab, 'Interpreter', 'latex');
        ylabel('Frequency (Number of Runs)', 'FontSize', F1.lab, 'Interpreter', 'latex');
        local_pub_ax(gca, F1.tick);
        local_pub_save(f, fullfile(out_dir, 'monte_carlo_computational_time_histog_v5.png'), 10, 9.5);
    end

    % ========== PAPER FIGURE 2: 2x2 constraint usage (for figure*) ==========
    %  Four constraint families in a single figure: load factor, airspeed,
    %  clearance, curvature. The 14x10 inch canvas shrinks about 2x to fit
    %  \textwidth (~7.2 inch), so the font sizes are picked accordingly
    %  (tick 17 prints at roughly 8.7 pt).
    F2 = struct('tick', 17, 'lab', 20, 'leg', 15, 'title', 19);
    if nnz(sel) > 0 && want('limits')
        f = local_pub_fig(14, 10);
        tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

        % --- (a) load factor extremes ---
        nexttile; hold on;
        nzx = [results.nz_max];  nzn = [results.nz_min];
        e = -4:0.15:9;
        hx = histcounts(nzx(sel), e);  hn = histcounts(nzn(sel), e);
        c = e(1:end-1) + 0.075;
        ic = c > limits.n_work_min + 0.4 & c < limits.n_work_max - 0.4;
        h1 = histogram(nzx(sel), 'BinEdges', e, 'FaceColor', [0.35 0.42 0.90], ...
            'FaceAlpha', 0.75, 'EdgeColor', 'none');
        h2 = histogram(nzn(sel), 'BinEdges', e, 'FaceColor', [0.88 0.36 0.36], ...
            'FaceAlpha', 0.75, 'EdgeColor', 'none');
        hl1 = xline(limits.n_work_max, '--', 'Color', [0.2 0.2 0.2], 'LineWidth', 3.5);
        xline(limits.n_work_min, '--', 'Color', [0.2 0.2 0.2], 'LineWidth', 3.5);
        xlim([-4 9]);  ylim([0 1.30 * max([hx(ic), hn(ic), 1])]);   % crop the saturation spikes
        lg1 = legend([h1 h2 hl1], {'Max $n_z$', 'Min $n_z$', 'Operational limits'}, ...
            'Interpreter', 'latex', 'FontSize', F2.leg, 'Location', 'northeast');
        lg1.ItemTokenSize = [16 10];   % narrower box: keep it clear of the 4 g saturation bin
        drawnow;                       % finalize the box size before manual placement
        ax = gca;  axp = ax.Position;
        gap = 0.001;                   % distance to the axes frame; 0 = flush against it
        lg1.Position(1) = axp(1) + axp(3) - lg1.Position(3) - gap;
        lg1.Position(2) = axp(2) + axp(4) - lg1.Position(4) - gap;
        xlabel('Load Factor, $n_z$ [g]', 'FontSize', F2.lab, 'Interpreter', 'latex');
        ylabel('Frequency', 'FontSize', F2.lab, 'Interpreter', 'latex');
        title('\textbf{(a) Normal Load Factor}', 'FontSize', F2.title, 'Interpreter', 'latex');
        local_pub_ax(gca, F2.tick);

        % --- (b) speed-envelope utilisation (fixed wall at 1) ---
        nexttile; hold on;
        flr = 1 ./ [results.stall_ratio];   % v_aero/v at the most stall-critical station
        cei = [results.ovs_ratio];          % v/v_lim  at the most overspeed-critical station
        flr = flr(sel);  cei = cei(sel);
        eR = 0.20:0.01:1.05;
        hv1 = histcounts(flr, eR);  hv2 = histcounts(cei, eR);
        cR = eR(1:end-1) + 0.005;
        icv = cR < 0.96;
        h3 = histogram(flr, 'BinEdges', eR, 'FaceColor', [0.45 0.72 0.51], ...
            'FaceAlpha', 0.80, 'EdgeColor', 'none');
        h4 = histogram(cei, 'BinEdges', eR, 'FaceColor', [0.85 0.65 0.35], ...
            'FaceAlpha', 0.80, 'EdgeColor', 'none');
        hl3 = xline(1.0, '--', 'Color', [0.2 0.2 0.2], 'LineWidth', 3.5);
        xlim([0.20 1.05]);  ylim([0 1.45 * max([hv1(icv), hv2(icv), 1])]);
        legend([h3 h4 hl3], {'Stall floor, $v_{aero}/v$', 'Speed ceiling, $v/v_{lim}$', ...
            'Envelope limit'}, 'Interpreter', 'latex', ...
            'FontSize', F2.leg, 'Location', 'northwest');
        xlabel('Speed-Envelope Utilisation [-]', 'FontSize', F2.lab, 'Interpreter', 'latex');
        ylabel('Frequency', 'FontSize', F2.lab, 'Interpreter', 'latex');
        title('\textbf{(b) Airspeed Envelope}', 'FontSize', F2.title, 'Interpreter', 'latex');
        local_pub_ax(gca, F2.tick);

        % --- (c) terrain clearance (statistical counterpart of Lemma 1) ---
        nexttile; hold on;
        cl = [results.min_cl];  cl = cl(sel);  cl = cl(isfinite(cl));
        x_hi = max(limits.h_safe + 20, max(cl) + 5);   % extend to the last datum, as in v6
        histogram(cl, 'BinWidth', 5, 'FaceColor', [0.42 0.56 0.74], 'EdgeColor', 'w');
        hlc = xline(limits.h_safe, '--', 'Color', [0.85 0.10 0.10], 'LineWidth', 3.5);
        xlim([0 x_hi]);
        n_out = nnz(cl > x_hi);
        legend(hlc, {sprintf('$y_{safe} = %.0f$ m', limits.h_safe)}, ...
            'Interpreter', 'latex', 'FontSize', F2.leg, 'Location', 'northeast');
        xlabel('Minimum Terrain Clearance [m]', 'FontSize', F2.lab, 'Interpreter', 'latex');
        ylabel('Frequency', 'FontSize', F2.lab, 'Interpreter', 'latex');
        title('\textbf{(c) Terrain Clearance}', 'FontSize', F2.title, 'Interpreter', 'latex');
        local_pub_ax(gca, F2.tick);
        if n_out > 0
            fprintf('  runs falling outside the axis in panel (c): %d (clr > %.0f m)\n', n_out, x_hi);
        end

        % --- (d) curvature utilization (statistical counterpart of Lemma 2) ---
        nexttile; hold on;
        kr = [results.kappa_ratio];  kr = kr(sel);  kr = kr(isfinite(kr));
        histogram(kr, 'BinWidth', 0.02, 'FaceColor', [0.45 0.72 0.51], 'EdgeColor', 'w');
        hlk = xline(1.0, '--', 'Color', [0.85 0.10 0.10], 'LineWidth', 3.5);
        xlim([0 1.08]);
        legend(hlk, {'Curvature ceiling'}, 'Interpreter', 'latex', ...
            'FontSize', F2.leg, 'Location', 'northwest');
        xlabel('Curvature Utilization, $\max_x \kappa/\kappa_{allow}$', ...
            'FontSize', F2.lab, 'Interpreter', 'latex');
        ylabel('Frequency', 'FontSize', F2.lab, 'Interpreter', 'latex');
        title('\textbf{(d) Curvature Constraint}', 'FontSize', F2.title, 'Interpreter', 'latex');
        local_pub_ax(gca, F2.tick);

        local_pub_save(f, fullfile(out_dir, 'monte_carlo_kinodynamic_limits_histog_v7.png'), 14, 10);
    end

    % ====== SUPPLEMENTARY: initial-condition coverage map (not in the paper) ======
    F3 = struct('tick', 20, 'lab', 24, 'leg', 17);
    if want('coverage')
    g0v = [results.gamma0_deg];  v0v = [results.v0];
    f = local_pub_fig(10, 8); hold on;
    hh = gobjects(0);  lbl = {};
    if ~isempty(rej_log)
        hh(end+1) = plot(rej_log(:, 3), rej_log(:, 4), 'x', 'Color', [0.72 0.72 0.72], ...
            'MarkerSize', 7, 'LineWidth', 1.2);
        lbl{end+1} = 'Pre-screened (necessary conditions)';
    end
    if any(mI)
        hh(end+1) = plot(g0v(mI), v0v(mI), 'o', 'Color', [0.45 0.45 0.45], ...
            'MarkerSize', 6, 'LineWidth', 1.4);
        lbl{end+1} = 'Scheme-level infeasible';
    end
    if any(mS)
        hh(end+1) = plot(g0v(mS), v0v(mS), '.', 'Color', [0.10 0.55 0.25], 'MarkerSize', 11);
        lbl{end+1} = 'Solved';
    end
    if any(mF)
        hh(end+1) = plot(g0v(mF), v0v(mF), 'o', 'Color', [0.85 0.10 0.10], ...
            'MarkerFaceColor', [0.85 0.10 0.10], 'MarkerSize', 7);
        lbl{end+1} = 'Failed';
    end
    if ~isempty(hh)
        legend(hh, lbl, 'Interpreter', 'latex', 'FontSize', F3.leg, ...
            'Location', 'southoutside', 'NumColumns', 2);
    end
    xlabel('Initial Flight Path Angle, $\gamma_0$ [deg]', 'FontSize', F3.lab, 'Interpreter', 'latex');
    ylabel('Initial Airspeed, $v_0$ [m/s]', 'FontSize', F3.lab, 'Interpreter', 'latex');
    local_pub_ax(gca, F3.tick);
    local_pub_save(f, fullfile(out_dir, 'monte_carlo_ic_coverage_v1.png'), 10, 8);
    end

    fprintf('Done. Figures: %s\n', out_dir);
end

% ------------------------------------------------------------------------
function f = local_pub_fig(w, h)
    % Off-screen canvas; the final size is fixed by PaperPosition on save
    f = figure('Units', 'inches', 'Position', [0.3 0.3 w h], 'Color', 'w', 'Visible', 'off');
end

function local_pub_ax(ax, fs)
    set(ax, 'FontSize', fs, 'LineWidth', 1.8, 'GridAlpha', 0.30, 'Layer', 'top', ...
        'TickLabelInterpreter', 'latex');
    grid(ax, 'on');  box(ax, 'on');
end

function local_pub_save(f, fname, w, h, dpi)
    % print + PaperPosition: the saved size is independent of window cropping
    if nargin < 5 || isempty(dpi), dpi = 600; end
    set(f, 'PaperUnits', 'inches', 'PaperPositionMode', 'manual', ...
        'PaperPosition', [0 0 w h], 'PaperSize', [w h]);
    print(f, '-dpng', sprintf('-r%d', dpi), fname);
    close(f);
    info = dir(fname);
    fprintf('  written: %s  (%.0f x %.0f px, %.1f MB)\n', fname, w*dpi, h*dpi, info.bytes/1e6);
end
