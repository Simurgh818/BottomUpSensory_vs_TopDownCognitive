function plot_dynamic_subspace_cov(fig_data, dyn_results)
% PLOT_DYNAMIC_SUBSPACE_COV Visualizes time-resolved (100 ms win / 50 ms step)
% dynamic covariance results:
%   1) Figure_DynCov_Stability_<Band>: Cross-subject |cos|, temporal |cos|, and dynamic Gain G(t)
%   2) Figure_DynCov_Topos_<Band>: Evolving spatial mode topographies across key time windows
%   3) Figure_DynCov_Trajectories_<Band>: Dynamic-basis projected variance (Delivered vs Omitted/Delayed)

if nargin < 1 || isempty(fig_data)
    fig_data = local_load_fig_data();
end
output_path = fig_data.output_path;
cfg         = fig_data.cfg;
chanlocs    = fig_data.chanlocs;

if nargin < 2 || isempty(dyn_results)
    if isfield(fig_data, 'dyn_results') && ~isempty(fig_data.dyn_results)
        dyn_results = fig_data.dyn_results;
    else
        mat_f = fullfile(output_path, 'Dynamic_Cov_100ms_50ms_Results.mat');
        if exist(mat_f, 'file')
            S = load(mat_f, 'dyn_results');
            dyn_results = S.dyn_results;
        else
            error('plot_dynamic_subspace_cov:MissingResults', ...
                'Run run_dynamic_subspace_cov(fig_data) first.');
        end
    end
end

dyn_fig_dir = fullfile(output_path, 'Dynamic_Cov_Figures');
if ~exist(dyn_fig_dir, 'dir'), mkdir(dyn_fig_dir); end

[cond_colors, clean_name] = local_palette_and_names();
t_c         = dyn_results.t_centers;
bands_plot  = fig_data.bands_to_process;
dir_colors  = {[0.00 0.45 0.74], [0.85 0.33 0.10], [0.13 0.60 0.27], [0.49 0.18 0.56], [0.88 0.65 0.00]};

orig_warn = warning('off', 'all');

for b_i = 1:length(bands_plot)
    b_name = bands_plot{b_i};
    if ~isfield(dyn_results, b_name), continue; end
    B         = dyn_results.(b_name);
    cons_dirs = B.cons_dirs;
    m_show    = min(3, length(cons_dirs));
    dirs_show = cons_dirs(1:m_show);
    b_disp    = strrep(strrep(b_name, 'BetaAlphaRatio', 'Beta/Alpha Ratio'), 'Raw', 'Broadband Raw');

    % =====================================================================
    % FIGURE 1: SUBSPACE STABILITY & DYNAMIC GAIN OVER TIME (1 x 3)
    % =====================================================================
    fig1 = figure('Units', 'pixels', 'Position', [40, 80, 2100, 620], ...
        'Name', sprintf('Dynamic Cov Stability — %s', b_disp), ...
        'Color', 'w', 'Visible', 'off', ...
        'PaperUnits', 'inches', 'PaperSize', [21, 6.2], ...
        'PaperPosition', [0, 0, 21, 6.2], 'PaperPositionMode', 'manual');
    t1 = tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'normal');

    % Panel A: Cross-Subject Spatial Similarity |cos| over Time
    ax1 = nexttile(t1); hold(ax1, 'on');
    set(ax1, 'FontSize', 16, 'FontWeight', 'bold', 'LineWidth', 1.4, 'TickDir', 'out', 'Color', 'w');
    xline(ax1, 0, 'k--', 'LineWidth', 1.4, 'HandleVisibility', 'off');
    yline(ax1, 0.40, 'k:', 'LineWidth', 1.4, 'DisplayName', 'Floor (0.40)');
    for k_i = 1:m_show
        k = dirs_show(k_i);
        plot(ax1, t_c, B.cross_subj_sim_dyn(k, :), '-o', 'Color', dir_colors{k_i}, ...
            'LineWidth', 2.4, 'MarkerSize', 5, 'MarkerFaceColor', dir_colors{k_i}, ...
            'DisplayName', sprintf('\\xi_%d', k));
    end
    xlim(ax1, [min(t_c), max(t_c)]); ylim(ax1, [0, 1]);
    xlabel(ax1, 'Window Center Time (s)', 'FontSize', 18, 'FontWeight', 'bold');
    ylabel(ax1, 'Mean Cross-Subj |cos|', 'FontSize', 18, 'FontWeight', 'bold');
    title(ax1, 'A. Cross-Subject Mode Consistency', 'FontSize', 19, 'FontWeight', 'bold');
    legend(ax1, 'Location', 'southeast', 'Box', 'off', 'FontSize', 14);
    grid(ax1, 'on'); box(ax1, 'off');

    % Panel B: Temporal Continuity (Step-to-Step vs. Static Anchor)
    ax2 = nexttile(t1); hold(ax2, 'on');
    set(ax2, 'FontSize', 16, 'FontWeight', 'bold', 'LineWidth', 1.4, 'TickDir', 'out', 'Color', 'w');
    xline(ax2, 0, 'k--', 'LineWidth', 1.4, 'HandleVisibility', 'off');
    for k_i = 1:m_show
        k = dirs_show(k_i);
        plot(ax2, t_c, B.tmpl_cos_prev(k, :), '-', 'Color', dir_colors{k_i}, ...
            'LineWidth', 2.5, 'DisplayName', sprintf('\\xi_%d (w vs w-1)', k));
        plot(ax2, t_c, B.tmpl_cos_static(k, :), '--', 'Color', dir_colors{k_i}, ...
            'LineWidth', 1.8, 'DisplayName', sprintf('\\xi_%d (vs static)', k));
    end
    xlim(ax2, [min(t_c), max(t_c)]); ylim(ax2, [0, 1.05]);
    xlabel(ax2, 'Window Center Time (s)', 'FontSize', 18, 'FontWeight', 'bold');
    ylabel(ax2, 'Template |Cosine Similarity|', 'FontSize', 18, 'FontWeight', 'bold');
    title(ax2, 'B. Temporal Continuity (Hungarian Matched)', 'FontSize', 19, 'FontWeight', 'bold');
    legend(ax2, 'Location', 'southwest', 'Box', 'off', 'FontSize', 12, 'NumColumns', 2);
    grid(ax2, 'on'); box(ax2, 'off');

    % Panel C: Dynamic Global Gain log(G(t)) vs Cued (0)
    ax3 = nexttile(t1); hold(ax3, 'on');
    set(ax3, 'FontSize', 16, 'FontWeight', 'bold', 'LineWidth', 1.4, 'TickDir', 'out', 'Color', 'w');
    xline(ax3, 0, 'k--', 'LineWidth', 1.4, 'HandleVisibility', 'off');
    yline(ax3, 0, 'k--', 'LineWidth', 1.5, 'DisplayName', 'Cued (0)');
    n_s = size(B.logG_dyn, 3);
    for c = 2:length(cfg.all_conds)
        c_key = cfg.all_conds{c};
        col_c = cond_colors(c_key);
        m_lg  = squeeze(mean(B.logG_dyn(c, :, :), 3, 'omitnan'));
        se_lg = squeeze(std(B.logG_dyn(c, :, :), 0, 3, 'omitnan')) / sqrt(n_s);
        m_lg  = reshape(m_lg, 1, []); se_lg = reshape(se_lg, 1, []);
        fill(ax3, [t_c, fliplr(t_c)], [m_lg + se_lg, fliplr(m_lg - se_lg)], ...
            col_c, 'FaceAlpha', 0.14, 'EdgeColor', 'none', 'HandleVisibility', 'off');
        plot(ax3, t_c, m_lg, '-o', 'Color', col_c, 'LineWidth', 2.4, ...
            'MarkerSize', 4, 'MarkerFaceColor', col_c, 'DisplayName', clean_name(c_key));
    end
    xlim(ax3, [min(t_c), max(t_c)]);
    xlabel(ax3, 'Window Center Time (s)', 'FontSize', 18, 'FontWeight', 'bold');
    ylabel(ax3, 'log(G_{dyn}) \pm SEM', 'FontSize', 18, 'FontWeight', 'bold');
    title(ax3, 'C. Time-Resolved Subspace Gain', 'FontSize', 19, 'FontWeight', 'bold');
    legend(ax3, 'Location', 'best', 'Box', 'off', 'FontSize', 13);
    grid(ax3, 'on'); box(ax3, 'off');

    title(t1, sprintf('Dynamic Covariance Subspace (%s | %.0f ms Win, %.0f ms Step)', ...
        b_disp, dyn_results.cfg.dyn_win * 1000, dyn_results.cfg.dyn_step * 1000), ...
        'FontSize', 21, 'FontWeight', 'bold');

    set(fig1, 'Color', 'w', 'InvertHardcopy', 'off');
    f1_base = fullfile(dyn_fig_dir, sprintf('Figure_DynCov_Stability_%s', b_name));
    exportgraphics(fig1, [f1_base, '_600ppi.png'], 'Resolution', 600, 'BackgroundColor', 'white');
    exportgraphics(fig1, [f1_base, '.svg'], 'ContentType', 'vector');
    close(fig1);

    % =====================================================================
    % FIGURE 2: EVOLVING SCALP TOPOGRAPHIES ACROSS KEY TIME WINDOWS
    % =====================================================================
    target_times = [0.05, 0.15, 0.20, 0.25, 0.35, 0.50, 0.70, 0.90];
    w_pick = zeros(1, length(target_times));
    for ti = 1:length(target_times)
        [~, w_pick(ti)] = min(abs(t_c - target_times(ti)));
    end
    w_pick = unique(w_pick, 'stable');
    n_cols = length(w_pick);

    fig2_w = 220 * n_cols + 180;
    fig2_h = 220 * m_show + 120;
    fig2 = figure('Units', 'pixels', 'Position', [60, 60, fig2_w, fig2_h], ...
        'Name', sprintf('Dynamic Topoplots — %s', b_disp), ...
        'Color', 'w', 'Visible', 'off', ...
        'PaperUnits', 'inches', 'PaperSize', [fig2_w/100, fig2_h/100], ...
        'PaperPosition', [0, 0, fig2_w/100, fig2_h/100], 'PaperPositionMode', 'manual');

    clim_t = [-0.4, 0.4];
    for r_i = 1:m_show
        k = dirs_show(r_i);
        for c_i = 1:n_cols
            w_idx = w_pick(c_i);
            ax_t  = subplot(m_show, n_cols, (r_i - 1) * n_cols + c_i);
            pos_t = get(ax_t, 'Position');
            pos_t(1) = pos_t(1) * 0.92;
            pos_t(3) = pos_t(3) * 0.92;
            set(ax_t, 'Position', pos_t, 'Color', 'w');

            topoplot(B.Xi_tmpl_dyn(:, k, w_idx), chanlocs, 'maplimits', clim_t, ...
                'electrodes', 'on', 'style', 'map', 'shading', 'interp', 'colormap', parula(256));
            colormap(ax_t, parula(256)); clim(ax_t, clim_t);

            if r_i == 1
                title(ax_t, sprintf('%.0f ms', t_c(w_idx) * 1000), 'FontSize', 16, 'FontWeight', 'bold');
            end
            if c_i == 1
                text(ax_t, -0.78, 0, sprintf('\\xi_%d', k), 'Rotation', 0, ...
                    'HorizontalAlignment', 'center', 'FontSize', 20, 'FontWeight', 'bold', 'Clipping', 'off');
            end
        end
    end

    cb2 = colorbar('Position', [0.915, 0.14, 0.016, 0.72]);
    cb2.Limits = clim_t; cb2.Ticks = -0.4:0.2:0.4;
    cb2.FontSize = 14; cb2.Label.String = 'Spatial Weight (a.u.)';
    cb2.Label.FontSize = 16; cb2.Label.FontWeight = 'bold';

    all_ax2 = findall(fig2, 'type', 'axes');
    for a = 1:length(all_ax2), colormap(all_ax2(a), parula(256)); end
    set(fig2, 'Color', 'w', 'InvertHardcopy', 'off');
    f2_base = fullfile(dyn_fig_dir, sprintf('Figure_DynCov_Topos_%s', b_name));
    exportgraphics(fig2, [f2_base, '_600ppi.png'], 'Resolution', 600, 'BackgroundColor', 'white');
    exportgraphics(fig2, [f2_base, '.svg'], 'ContentType', 'vector');
    close(fig2);

    % =====================================================================
    % FIGURE 3: DYNAMIC-BASIS PROJECTED VARIANCE TRAJECTORIES (m_show x 2)
    % =====================================================================
    fig3_h = max(460, 340 * m_show);
    fig3 = figure('Units', 'pixels', 'Position', [60, 40, 1650, fig3_h], ...
        'Name', sprintf('Dynamic Projected Variance — %s', b_disp), ...
        'Color', 'w', 'Visible', 'off', ...
        'PaperUnits', 'inches', 'PaperSize', [16.5, fig3_h/100], ...
        'PaperPosition', [0, 0, 16.5, fig3_h/100], 'PaperPositionMode', 'manual');
    t3 = tiledlayout(m_show, 2, 'TileSpacing', 'compact', 'Padding', 'normal');

    n_s = size(B.v_dyn, 4);
    for r_i = 1:m_show
        k = dirs_show(r_i);
        row_m   = squeeze(mean(B.v_dyn(:, k, :, :), 4, 'omitnan'));
        row_se  = squeeze(std(B.v_dyn(:, k, :, :), 0, 4, 'omitnan')) / sqrt(n_s);
        row_max = max(row_m(:) + row_se(:), [], 'omitnan') * 1.15;
        if ~isfinite(row_max) || row_max <= 0, row_max = 10; end

        for col_i = 1:2
            if col_i == 1
                c_list = [{'P1'}, cfg.group_A];
                c_ttl  = 'Delivered';
            else
                c_list = [{'P1'}, cfg.group_B];
                c_ttl  = 'Omitted / Delayed';
            end
            ax = nexttile(t3); hold(ax, 'on');
            set(ax, 'FontSize', 16, 'FontWeight', 'bold', 'LineWidth', 1.4, 'TickDir', 'out', 'Color', 'w');
            xline(ax, 0, 'k--', 'LineWidth', 1.3, 'HandleVisibility', 'off');

            for ci = 1:length(c_list)
                c_key = c_list{ci};
                c_idx = find(strcmp(cfg.all_conds, c_key), 1);
                col_c = cond_colors(c_key);
                yv    = reshape(row_m(c_idx, :), 1, []);
                yse   = reshape(row_se(c_idx, :), 1, []);
                fill(ax, [t_c, fliplr(t_c)], max(0, [yv + yse, fliplr(yv - yse)]), ...
                    col_c, 'FaceAlpha', 0.16, 'EdgeColor', 'none', 'HandleVisibility', 'off');
                plot(ax, t_c, yv, '-o', 'Color', col_c, 'LineWidth', 2.4, ...
                    'MarkerSize', 4, 'MarkerFaceColor', col_c, 'DisplayName', clean_name(c_key));
            end
            xlim(ax, [min(t_c), max(t_c)]); ylim(ax, [0, row_max]);
            if r_i == 1
                title(ax, sprintf('%s — %s', b_disp, c_ttl), 'FontSize', 18, 'FontWeight', 'bold');
                legend(ax, 'Location', 'northeast', 'Box', 'off', 'FontSize', 13);
            end
            if col_i == 1, ylabel(ax, sprintf('\\xi_%d Dyn. Proj. Var', k), 'FontSize', 17, 'FontWeight', 'bold'); end
            if r_i == m_show, xlabel(ax, 'Window Center Time (s)', 'FontSize', 17, 'FontWeight', 'bold'); end
            grid(ax, 'on'); box(ax, 'off');
        end
    end

    set(fig3, 'Color', 'w', 'InvertHardcopy', 'off');
    f3_base = fullfile(dyn_fig_dir, sprintf('Figure_DynCov_Trajectories_%s', b_name));
    exportgraphics(fig3, [f3_base, '_600ppi.png'], 'Resolution', 600, 'BackgroundColor', 'white');
    exportgraphics(fig3, [f3_base, '.svg'], 'ContentType', 'vector');
    close(fig3);
    fprintf('  -> Saved Dynamic Covariance figures for %s in: %s\n', b_name, dyn_fig_dir);
end

warning(orig_warn);
end

function [cond_colors, clean_name] = local_palette_and_names()
clean_name = @(c) strrep(strrep(strrep(strrep(strrep(strrep(strrep(c, ...
    'BLT',        'Tactile (BLT)'), ...
    'BLA',        'Auditory (BLA)'), ...
    'P1',         'Cued'), ...
    'P2_500',     'Unpred. 500'), ...
    'P2_2000',    'Unpred. 2000'), ...
    'P3_500',     'Rand. 500'), ...
    'P3_missing', 'Rand. Null');

cond_colors = containers.Map( ...
    {'P1', 'P2_500', 'P3_500', 'P2_2000', 'P3_missing', 'BLA', 'BLT'}, ...
    {[0.00 0.00 0.00], ...
    [0.85 0.33 0.10], ...
    [0.13 0.60 0.27], ...
    [0.88 0.65 0.00], ...
    [0.00 0.45 0.74], ...
    [0.35 0.35 0.35], ...
    [0.55 0.35 0.65]});
end

function fig_data = local_load_fig_data()
if exist('I:\', 'dir') || exist('H:\', 'dir')
    base_out = 'C:\Users\sinad\OneDrive - Georgia Institute of Technology\Dr. Sederberg MaTRIX Lab\Research Paper\';
elseif exist('G:\', 'dir')
    base_out = 'C:\Users\sdabiri\OneDrive - Georgia Institute of Technology\Dr. Sederberg MaTRIX Lab\Research Paper\';
else
    error('plot_dynamic_subspace_cov:NoData', 'Pass fig_data or run condition_subspace_cov_v3_3 first.');
end
cand_paths = { ...
    fullfile(base_out, 'ch-ch_cov', 'Run4_dynamic_cov_100ms_50ms', 'manuscript_figure_data.mat'), ...
    fullfile(base_out, 'ch-ch_cov', 'Run3_trial_effect_2ms', 'manuscript_figure_data.mat'), ...
    fullfile(base_out, 'ch-ch_cov', 'manuscript_figure_data.mat')};
for p = 1:length(cand_paths)
    if exist(cand_paths{p}, 'file')
        S = load(cand_paths{p}, 'fig_data');
        fig_data = S.fig_data;
        return;
    end
end
error('plot_dynamic_subspace_cov:MissingWorkspace', 'Could not find manuscript_figure_data.mat.');
end
