function plot_figure_3(fig_data)
% PLOT_FIGURE_3 Generates Manuscript Figures 3A (Per-Band Main Trajectories),
%   3B (Raw & Beta Xi_1 Trajectories), and 3C (Per-Direction Delta Latency Violins).
%   Can be called from condition_subspace_cov.m with fig_data, or run standalone:
%     plot_figure_3()

if nargin < 1, fig_data = []; end
fig_data = local_resolve_fig_data(fig_data);

style       = get_plot_style();
clean_name  = style.clean_name;
cond_colors = style.cond_colors;
cond_styles = style.cond_styles;
cond_widths = style.cond_widths;

cfg                    = fig_data.cfg;
output_path            = fig_data.output_path;
time_s                 = fig_data.time_s;
t_centers              = fig_data.t_centers;
EEG                    = struct('chanlocs', fig_data.chanlocs);
valid_retained_subjs   = fig_data.valid_retained_subjs;
subj_group_names       = fig_data.subj_group_names;
bands_to_process       = fig_data.bands_to_process;
conserved_dirs_by_band = fig_data.conserved_dirs_by_band;
raw_num_sig            = fig_data.raw_num_sig;
aggregate_lat          = fig_data.aggregate_lat;
data_all_conds         = fig_data.data_all_conds;
is_evoked_ratio        = false;

%% =========================================================================
%% FIGURE 3A: PER-BAND COMBINED MAIN TRAJECTORIES & TOPOPLOTS
%% =========================================================================
curr_subjs = valid_retained_subjs;
curr_n     = length(curr_subjs);
g_name     = subj_group_names{1};

for band_idx = 1:length(bands_to_process)
    band_name    = bands_to_process{band_idx};
    current_data = data_all_conds.(band_name);
    group_dir    = fullfile(output_path, 'group', band_name, 'Universal_5D');
    res_file     = fullfile(group_dir, 'results.mat');
    sim_file     = fullfile(group_dir, 'subj_subj_similarity.mat');
    if ~exist(res_file, 'file') || ~exist(sim_file, 'file')
        warning('Missing results/similarity MAT files for %s — skipping Figure 3A.', band_name);
        continue;
    end
    R = load(res_file, 'traj_splits', 'conserved_dirs', 'm_cons');
    S = load(sim_file, 'Xi_aligned');

    Xi_aligned     = S.Xi_aligned;
    sig_components = R.conserved_dirs;
    num_sig        = R.m_cons;

    subj_mean_traj = squeeze(mean(R.traj_splits, 4, 'omitnan'));
    grp_mean_traj  = squeeze(mean(subj_mean_traj(:, :, :, curr_subjs), 4, 'omitnan'));
    grp_sem_traj   = squeeze(std(subj_mean_traj(:, :, :, curr_subjs), 0, 4, 'omitnan')) ./ sqrt(curr_n);

        % -----------------------------------------------------------------
        % 3. FIGURE 3A: EXPLICIT GEOMETRY, PARULA, WHITE BG (+10 PT FONTS)
        % -----------------------------------------------------------------
        orig_warn_state = warning('off', 'all');
        Xi_bar = mean(Xi_aligned(:, :, curr_subjs), 3, 'omitnan');
        Xi_bar = Xi_bar ./ vecnorm(Xi_bar);
        topo_win_s = [0.2, 0.8];
        topo_idx   = find(time_s >= topo_win_s(1) & time_s <= topo_win_s(2));

        % Canvas height scaled proportionally (380 px per row -> 1140 px for 3 rows)
        fig_h_34      = max(520, 380 * num_sig);
        fig34         = figure('Position', [40, 40, 1850, fig_h_34], 'Color', 'w', 'Visible', 'off');
        top_margin    = 45 / fig_h_34;
        bottom_margin = 125 / fig_h_34; % Guarantees 125 px bottom margin even for 1-row Beta/Alpha
        v_gap         = 70 / fig_h_34;
        h_row         = (1.0 - top_margin - bottom_margin - (num_sig - 1) * v_gap) / num_sig;

        % Horizontal geometry coordinates
        x_topo    = 0.065;     % Shifted right to prevent 32 pt \xi label clipping
        w_topo    = 0.080;
        x_cb      = 0.150;
        w_cb      = 0.010;

        x_del     = 0.255;     % Extra gap for 22 pt colorbar ticks & 28 pt ylabel
        w_plot    = 0.310;
        gap_plots = 0.075;
        x_om      = x_del + w_plot + gap_plots; % Ends at 0.950

        for k_i = 1:num_sig
            k     = sig_components(k_i);
            xi    = Xi_bar(:, k);
            y_row = bottom_margin + (num_sig - k_i) * (h_row + v_gap);

            % Canonical topoplot for direction Xi_k
            if is_evoked_ratio
                erp_cued_a = mean(cat(3, data_all_conds.Alpha.P1{curr_subjs}), 3, 'omitnan');
                erp_cued_b = mean(cat(3, data_all_conds.Beta.P1{curr_subjs}),  3, 'omitnan');
                erp_cued   = compute_evoked_ratio(erp_cued_a, erp_cued_b, smoothing_kernel);
            else
                erp_cued   = mean(cat(3, current_data.P1{curr_subjs}), 3, 'omitnan');
            end
            topo_vec  = xi * mean(xi' * erp_cued(:, topo_idx), 2, 'omitnan');
            max_abs_c = max(abs(topo_vec)) + eps;
            c_lim_k   = [-max_abs_c, max_abs_c];

            % COL 1: Topoplot for Direction Xi_k (+10 pt -> 32 pt)
            ax_topo = axes('Position', [x_topo, y_row, w_topo, h_row], 'Color', 'w');
            topoplot(topo_vec, EEG.chanlocs, 'maplimits', c_lim_k, ...
                'electrodes', 'on', 'style', 'map', 'shading', 'interp', 'colormap', parula(256));
            colormap(ax_topo, parula(256)); clim(ax_topo, c_lim_k);
            text(ax_topo, -0.78, 0, sprintf('\\xi_%d', k), 'FontSize', 32, ...
                'FontWeight', 'bold', 'HorizontalAlignment', 'center', 'Clipping', 'off');

            % Colorbar (+10 pt -> 22 pt)
            cb_k = colorbar(ax_topo, 'Position', [x_cb, y_row + 0.015, w_cb, h_row - 0.030]);
            cb_k.FontSize = 22;
            cb_k.FontWeight = 'bold';

            % Synchronized y-limits for row k
            time_mask_zoom = (t_centers >= -0.1 & t_centers <= 1.0);
            zoom_up = grp_mean_traj(:, k, time_mask_zoom) + grp_sem_traj(:, k, time_mask_zoom);
            max_y   = max(zoom_up(:), [], 'omitnan') * 1.18;
            if isempty(max_y) || ~isfinite(max_y) || max_y <= 0, max_y = 10; end

            % COL 2: Stimulus Delivered Trajectory (+10 pt -> 28 pt axes/labels, 24 pt legend)
            ax_del = axes('Position', [x_del, y_row, w_plot, h_row], 'Color', 'w');
            hold(ax_del, 'on');
            set(ax_del, 'FontSize', 28, 'FontWeight', 'bold', 'LineWidth', 1.4, 'TickDir', 'out', 'Color', 'w');
            xline(ax_del, 0, 'k--', 'LineWidth', 1.4, 'HandleVisibility', 'off');

            for c_cell = {'P1', 'P2_500', 'P3_500'}
                c_str = c_cell{1};
                c_idx = find(strcmp(cfg.all_conds, c_str));
                y_val = reshape(grp_mean_traj(c_idx, k, :), 1, []);
                y_sem = reshape(grp_sem_traj(c_idx, k, :), 1, []);
                fill(ax_del, [t_centers, fliplr(t_centers)], max(0, [y_val + y_sem, fliplr(y_val - y_sem)]), ...
                    cond_colors(c_str), 'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');
                plot(ax_del, t_centers, y_val, 'Color', cond_colors(c_str), ...
                    'LineStyle', cond_styles(c_str), 'LineWidth', cond_widths(c_str), 'DisplayName', clean_name(c_str));
            end
            xlim(ax_del, [-0.1, 1.0]); ylim(ax_del, [0, max_y]);
            xticks(ax_del, 0:0.2:1.0);
            ylabel(ax_del, 'Projected Variance', 'FontSize', 28, 'FontWeight', 'bold');
            if k_i == 1, legend(ax_del, 'Location', 'northeast', 'Box', 'off', 'FontSize', 24); end

            if k_i < num_sig
                xticklabels(ax_del, {});
            else
                xlabel(ax_del, 'Time (s)', 'FontSize', 28, 'FontWeight', 'bold');
            end
            grid(ax_del, 'on');

            % COL 3: Stimulus Omitted / Delayed Trajectory (+10 pt -> 28 pt axes/labels, 24 pt legend)
            ax_om = axes('Position', [x_om, y_row, w_plot, h_row], 'Color', 'w');
            hold(ax_om, 'on');
            set(ax_om, 'FontSize', 28, 'FontWeight', 'bold', 'LineWidth', 1.4, 'TickDir', 'out', 'Color', 'w');
            xline(ax_om, 0, 'k--', 'LineWidth', 1.4, 'HandleVisibility', 'off');

            for c_cell = {'P1', 'P2_2000', 'P3_missing'}
                c_str = c_cell{1};
                c_idx = find(strcmp(cfg.all_conds, c_str));
                y_val = reshape(grp_mean_traj(c_idx, k, :), 1, []);
                y_sem = reshape(grp_sem_traj(c_idx, k, :), 1, []);
                fill(ax_om, [t_centers, fliplr(t_centers)], max(0, [y_val + y_sem, fliplr(y_val - y_sem)]), ...
                    cond_colors(c_str), 'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');
                plot(ax_om, t_centers, y_val, 'Color', cond_colors(c_str), ...
                    'LineStyle', cond_styles(c_str), 'LineWidth', cond_widths(c_str), 'DisplayName', clean_name(c_str));
            end
            xlim(ax_om, [-0.1, 1.0]); ylim(ax_om, [0, max_y]);
            xticks(ax_om, 0:0.2:1.0);
            if k_i == 1, legend(ax_om, 'Location', 'northeast', 'Box', 'off', 'FontSize', 24); end

            if k_i < num_sig
                xticklabels(ax_om, {});
            else
                xlabel(ax_om, 'Time (s)', 'FontSize', 28, 'FontWeight', 'bold');
            end
            grid(ax_om, 'on');
        end

        colormap(fig34, parula(256));
        all_axes_34 = findall(fig34, 'type', 'axes');
        for a = 1:length(all_axes_34), colormap(all_axes_34(a), parula(256)); end
        set(fig34, 'Color', 'w', 'InvertHardcopy', 'off');

        fig34_out_png = fullfile(group_dir, sprintf('Figure_3_Combined_Main_%s_%s_600ppi.png', band_name, g_name));
        fig34_out_svg = fullfile(group_dir, sprintf('Figure_3_Combined_Main_%s_%s.svg', band_name, g_name));

        try
            exportgraphics(fig34, fig34_out_png, 'Resolution', 600, 'BackgroundColor', 'white');
            saveas(fig34, fig34_out_svg);
            fprintf('  -> Saved Figure 3 PNG (White Background): %s\n', fig34_out_png);
            fprintf('  -> Saved Figure 3 SVG: %s\n', fig34_out_svg);
        catch
            saveas(fig34, fig34_out_png);
        end
        close(fig34);
        warning(orig_warn_state);

end

%% =========================================================================
%% NEW FIGURE 3B: BROADBAND RAW (\xi_1) & BETA (\xi_1) TRAJECTORIES (+10 PT FONTS)
% (1 ROW x 2 COLUMNS: RAW \xi_1 LEFT | BETA \xi_1 RIGHT, INDEPENDENT COLORBARS)
%% =========================================================================
fprintf('\nGenerating New Figure 3B: Raw (\\xi_1) and Beta (\\xi_1) Trajectories...\n');
orig_warn_3b = warning('off', 'all');

raw_group_dir  = fullfile(output_path, 'group', 'Raw', 'Universal_5D');
beta_group_dir = fullfile(output_path, 'group', 'Beta', 'Universal_5D');
res_raw_file   = fullfile(raw_group_dir, 'results.mat');
sim_raw_file   = fullfile(raw_group_dir, 'subj_subj_similarity.mat');
res_beta_file  = fullfile(beta_group_dir, 'results.mat');
sim_beta_file  = fullfile(beta_group_dir, 'subj_subj_similarity.mat');

if exist(res_raw_file, 'file') && exist(sim_raw_file, 'file') && ...
        exist(res_beta_file, 'file') && exist(sim_beta_file, 'file')

    % Load Raw data
    res_r   = load(res_raw_file, 'traj_splits', 'valid_retained_subjs');
    sim_r   = load(sim_raw_file, 'Xi_aligned');
    subjs_r = res_r.valid_retained_subjs;

    subj_traj_r = squeeze(mean(res_r.traj_splits, 4, 'omitnan'));
    grp_mean_r  = squeeze(mean(subj_traj_r(:, :, :, subjs_r), 4, 'omitnan'));
    grp_sem_r   = squeeze(std(subj_traj_r(:, :, :, subjs_r), 0, 4, 'omitnan')) ./ sqrt(length(subjs_r));

    Xi_bar_r = mean(sim_r.Xi_aligned(:, :, subjs_r), 3, 'omitnan');
    Xi_bar_r = Xi_bar_r ./ vecnorm(Xi_bar_r);

    % Load Beta data
    res_b   = load(res_beta_file, 'traj_splits', 'valid_retained_subjs');
    sim_b   = load(sim_beta_file, 'Xi_aligned');
    subjs_b = res_b.valid_retained_subjs;

    subj_traj_b = squeeze(mean(res_b.traj_splits, 4, 'omitnan'));
    grp_mean_b  = squeeze(mean(subj_traj_b(:, :, :, subjs_b), 4, 'omitnan'));
    grp_sem_b   = squeeze(std(subj_traj_b(:, :, :, subjs_b), 0, 4, 'omitnan')) ./ sqrt(length(subjs_b));

    Xi_bar_b = mean(sim_b.Xi_aligned(:, :, subjs_b), 3, 'omitnan');
    Xi_bar_b = Xi_bar_b ./ vecnorm(Xi_bar_b);

    % Direction 1 (\xi_1) for both Raw (left) and Beta (right)
    col_dirs = [min(1, size(Xi_bar_r, 2)), min(1, size(Xi_bar_b, 2))];

    topo_idx_3b    = find(time_s >= 0.2 & time_s <= 0.8);
    time_mask_zoom = (t_centers >= -0.1 & t_centers <= 1.0);

    % --- RENDER 1x2 FIGURE 3B (Locked 28:7 Aspect Ratio for both PNG & Vector SVG) ---
    fig3B_new = figure('Units', 'pixels', 'Position', [40, 80, 2800, 700], ...
        'Name', 'Figure 3B: Raw and Beta Direction 1 Trajectories', ...
        'Color', 'w', 'Visible', 'off', ...
        'PaperUnits', 'inches', 'PaperSize', [28, 7], ...
        'PaperPosition', [0, 0, 28, 7], 'PaperPositionMode', 'manual');

    y_row        = 0.22; % Extra bottom headroom for 38 pt 'Time (s)' and 36 pt ticks
    h_row        = 0.62;
    col_x_starts = [0.020, 0.515];

    for c_col = 1:2
        k_dir  = col_dirs(c_col);
        x_base = col_x_starts(c_col);

        if c_col == 1
            grp_m = grp_mean_r; grp_se = grp_sem_r;
            Xi_bar  = Xi_bar_r;
            erp_ref = mean(cat(3, data_all_conds.Raw.P1{subjs_r}), 3, 'omitnan');
            panel_title = sprintf('Broadband Raw — \\xi_%d', k_dir);
        else
            grp_m = grp_mean_b; grp_se = grp_sem_b;
            Xi_bar  = Xi_bar_b;
            erp_ref = mean(cat(3, data_all_conds.Beta.P1{subjs_b}), 3, 'omitnan');
            panel_title = sprintf('Beta (15–30 Hz) — \\xi_%d', k_dir);
        end

        % Compute panel-specific topoplot vector & independent symmetric color range
        xi_curr   = Xi_bar(:, k_dir);
        topo_vec  = xi_curr * mean(xi_curr' * erp_ref(:, topo_idx_3b), 2, 'omitnan');
        max_c     = max(abs(topo_vec), [], 'omitnan');
        if isempty(max_c) || isnan(max_c) || max_c <= 0, max_c = 1e-3; end
        local_clim = [-max_c, max_c];

        % Representative Topoplot with Independent Color Range
        ax_t3b = axes('Position', [x_base, y_row, 0.085, h_row], 'Color', 'w');
        topoplot(topo_vec, EEG.chanlocs, 'maplimits', local_clim, ...
            'electrodes', 'on', 'style', 'map', 'shading', 'interp', 'colormap', parula(256));
        colormap(ax_t3b, parula(256)); clim(ax_t3b, local_clim);

        % Direction label on TOP of the topoplot (+10 pt -> 34 pt)
        text(ax_t3b, 0, 0.72, sprintf('\\xi_%d', k_dir), 'FontSize', 34, ...
            'FontWeight', 'bold', 'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'bottom', 'Clipping', 'off');

        % Colorbar (+10 pt -> 34 pt)
        cb_3b = colorbar(ax_t3b, 'Position', [x_base + 0.090, y_row + 0.06, 0.010, h_row - 0.12]);
        cb_3b.Limits = local_clim;
        cb_3b.FontSize = 34;
        cb_3b.FontWeight = 'bold';

        % Trajectory Subplot (+10 pt -> 36 pt ticks, 37 pt ylabel, 38 pt xlabel, 32 pt title, 26 pt legend)
        ax_tr3b = axes('Position', [x_base + 0.195, y_row, 0.255, h_row], 'Color', 'w');
        hold(ax_tr3b, 'on');
        set(ax_tr3b, 'FontSize', 36, 'FontWeight', 'bold', 'LineWidth', 1.4, 'TickDir', 'out', 'Color', 'w');
        xline(ax_tr3b, 0, 'k--', 'LineWidth', 1.4, 'HandleVisibility', 'off');

        zoom_up = grp_m([1,2,3], k_dir, time_mask_zoom) + grp_se([1,2,3], k_dir, time_mask_zoom);
        max_y   = max(zoom_up(:), [], 'omitnan') * 1.18;
        if isempty(max_y) || ~isfinite(max_y) || max_y <= 0, max_y = 5; end

        for c_cell = {'P1', 'P2_500', 'P3_500'}
            c_str = c_cell{1};
            c_idx = find(strcmp(cfg.all_conds, c_str));
            y_val = reshape(grp_m(c_idx, k_dir, :), 1, []);
            y_sem = reshape(grp_se(c_idx, k_dir, :), 1, []);
            fill(ax_tr3b, [t_centers, fliplr(t_centers)], max(0, [y_val + y_sem, fliplr(y_val - y_sem)]), ...
                cond_colors(c_str), 'FaceAlpha', 0.18, 'EdgeColor', 'none', 'HandleVisibility', 'off');
            plot(ax_tr3b, t_centers, y_val, 'Color', cond_colors(c_str), ...
                'LineStyle', '-', 'LineWidth', 2.5, 'DisplayName', clean_name(c_str));
        end

        xlim(ax_tr3b, [-0.1, 1.0]); ylim(ax_tr3b, [0, max_y]);
        xticks(ax_tr3b, 0:0.2:1.0);
        ylabel(ax_tr3b, 'Projected Variance', 'FontSize', 37, 'FontWeight', 'bold');
        xlabel(ax_tr3b, 'Time (s)', 'FontSize', 38, 'FontWeight', 'bold');
        title(ax_tr3b, panel_title, 'FontSize', 32, 'FontWeight', 'bold');

        if c_col == 1
            legend(ax_tr3b, 'Location', 'northeast', 'Box', 'off', 'FontSize', 26);
        end
        grid(ax_tr3b, 'on');
    end

    all_ax_3b = findall(fig3B_new, 'type', 'axes');
    for a = 1:length(all_ax_3b), colormap(all_ax_3b(a), parula(256)); end
    set(fig3B_new, 'Color', 'w', 'InvertHardcopy', 'off');

    % Re-enforce paper dimensions right before export in case topoplot modified figure properties
    set(fig3B_new, 'PaperUnits', 'inches', 'PaperSize', [28, 7], ...
        'PaperPosition', [0, 0, 28, 7], 'PaperPositionMode', 'manual');

    save_3b_new = fullfile(output_path, 'Figure_3B_Raw_Beta_Xi1_Trajectories');
    exportgraphics(fig3B_new, [save_3b_new, '.png'], 'Resolution', 600, 'BackgroundColor', 'white');

    % Export SVG using print with locked PaperPosition so width is never squished
    exportgraphics(fig3B_new, [save_3b_new, '.svg'], 'ContentType', 'vector');
    close(fig3B_new);
end
warning(orig_warn_3b);


%% =========================================================================
%% FIGURE 3C: PER-DIRECTION DELTA LATENCY VIOLIN PLOTS (+15 PT FONTS)
%% =========================================================================
fprintf('\nGenerating Figure 3C: Per-Direction Delta Latency Violin Plots (+15 pt Fonts)...\n');

plot_bands  = {'Raw', 'Alpha', 'Beta', 'BetaAlphaRatio'};
band_titles = {'Broadband Raw', 'Alpha (8–12 Hz)', 'Beta (15–30 Hz)', 'Beta/Alpha Ratio'};
if ~exist('raw_num_sig', 'var') || isempty(raw_num_sig)
    raw_num_sig = cfg.m;
end

% Locked 26:7.5 Aspect Ratio (2600 x 750 px) for both PNG & Vector SVG
fig3C = figure('Units', 'pixels', 'Position', [30, 60, 2200, 900], ...
    'Name', 'Figure 3C: Per-Direction Delta Latency Violins', ...
    'Color', 'w', 'Visible', 'off', ...
    'PaperUnits', 'inches', 'PaperSize', [22, 9], ...
    'PaperPosition', [0, 0, 22, 9], 'PaperPositionMode', 'manual');
tiledlayout(1, 4, 'TileSpacing', 'compact', 'Padding', 'normal');

% Compare the two delivered uncertain conditions against Cued baseline (0 ms)
% Compare the two delivered uncertain conditions against Cued baseline (0 ms)
active_conds = {'P2_500', 'P3_500'};
dx_offset    = [-0.18, +0.18]; % Horizontal offset for Unpred. 500 (left) and Rand. 500 (right)
violin_hw    = 0.14;           % Half-width of each individual violin

% --- Pre-compute dynamic y-limits across all bands & conserved directions ---
all_lat_vals = [];
for b = 1:length(plot_bands)
    b_name = plot_bands{b};
    if isfield(aggregate_lat, b_name) && isfield(aggregate_lat.(b_name).cohort(1), 'subj_dir_data')
        lat_3d_tmp = aggregate_lat.(b_name).cohort(1).subj_dir_data;
    else
        lat_3d_tmp = permute(repmat(aggregate_lat.(b_name).cohort(1).subj_data, [1, 1, cfg.m]), [1, 3, 2]);
    end
    if isfield(conserved_dirs_by_band, b_name)
        b_dirs_tmp = conserved_dirs_by_band.(b_name);
    else
        b_dirs_tmp = 1:raw_num_sig;
    end
    for k = b_dirs_tmp
        for i = 1:2
            c_idx_tmp = find(strcmp(cfg.all_conds, active_conds{i}));
            vals_tmp  = squeeze(lat_3d_tmp(c_idx_tmp, k, :));
            all_lat_vals = [all_lat_vals; vals_tmp(isfinite(vals_tmp))]; %#ok<AGROW>
        end
    end
end
if isempty(all_lat_vals), all_lat_vals = [-150, 150]; end
y_lo_3c = min(-150, floor((min(all_lat_vals) - 25) / 50) * 50);
y_hi_3c = max( 150, ceil((max(all_lat_vals)  + 25) / 50) * 50);
y_span  = y_hi_3c - y_lo_3c;
ylim_3c = [y_lo_3c - 0.04 * y_span, y_hi_3c + 0.16 * y_span]; % Top headroom for brackets/stars

for b = 1:length(plot_bands)
    b_name = plot_bands{b};

    % Retrieve [5 conds x 5 dirs x 12 subjs] array
    if isfield(aggregate_lat, b_name) && isfield(aggregate_lat.(b_name).cohort(1), 'subj_dir_data')
        lat_3d = aggregate_lat.(b_name).cohort(1).subj_dir_data;
    else
        lat_3d = repmat(aggregate_lat.(b_name).cohort(1).subj_data, [1, 1, cfg.m]);
        lat_3d = permute(lat_3d, [1, 3, 2]);
    end

    ax = nexttile; hold(ax, 'on');
    set(ax, 'FontSize', 33, 'FontWeight', 'bold', 'LineWidth', 1.5, 'TickDir', 'out', 'Color', 'w');

    % Cued reference line (0 ms)
    h_base = yline(ax, 0, 'k--', 'LineWidth', 1.8, 'DisplayName', 'Cued Baseline (0 ms)');

    % Subtle vertical dividers between the 3 spatial directions
    for k_div = 1:(raw_num_sig - 1)
        xline(ax, k_div + 0.5, ':', 'Color', [0.82 0.82 0.82], 'LineWidth', 1.2, 'HandleVisibility', 'off');
    end

    h_cond_lgd = gobjects(1, 2);

    if isfield(conserved_dirs_by_band, b_name)
        b_dirs = conserved_dirs_by_band.(b_name);
    else
        b_dirs = 1:raw_num_sig;
    end

    % Loop strictly across this band's conserved direction(s)
    for k = b_dirs
        for i = 1:2
            c_key = active_conds{i};
            c_idx = find(strcmp(cfg.all_conds, c_key));
            col_c = cond_colors(c_key);
            x_pos = k + dx_offset(i);

            pts_12 = squeeze(lat_3d(c_idx, k, :));
            pts_12 = pts_12(isfinite(pts_12));
            if isempty(pts_12), continue; end

            y_top_v = max(pts_12);

            % 1. Unclipped smooth symmetric violin envelope (natural tails)
            if length(pts_12) > 2 && std(pts_12) > 0
                [f_dens, y_eval_v] = ksdensity(pts_12);
                if max(f_dens) > 0
                    f_norm = (f_dens / max(f_dens)) * violin_hw;
                    h_patch = fill(ax, [x_pos - f_norm, fliplr(x_pos + f_norm)], ...
                        [y_eval_v, fliplr(y_eval_v)], col_c, ...
                        'FaceAlpha', 0.28, 'EdgeColor', col_c, 'LineWidth', 1.4, ...
                        'DisplayName', clean_name(c_key));
                    vis_env = y_eval_v(f_norm > 0.05 * violin_hw);
                    if ~isempty(vis_env)
                        y_top_v = max(y_top_v, max(vis_env));
                    end
                    if k == 1, h_cond_lgd(i) = h_patch; else, h_patch.HandleVisibility = 'off'; end
                end
            end

            % 2. Overlay unclipped subject points
            rng(100 * b + 10 * k + i);
            x_jit = x_pos + (rand(size(pts_12)) - 0.5) * (violin_hw * 0.85);
            h_sc  = scatter(ax, x_jit, pts_12, 38, col_c, 'filled', ...
                'MarkerFaceAlpha', 0.78, 'MarkerEdgeColor', 'k', 'LineWidth', 0.5, ...
                'DisplayName', clean_name(c_key));
            if k == 1 && ~isgraphics(h_cond_lgd(i))
                h_cond_lgd(i) = h_sc;
            else
                h_sc.HandleVisibility = 'off';
            end

            % 3. Mean & SEM Bars
            m_val  = mean(pts_12, 'omitnan');
            se_val = std(pts_12, 0, 'omitnan') / sqrt(length(pts_12));
            plot(ax, [x_pos - violin_hw*0.75, x_pos + violin_hw*0.75], [m_val, m_val], ...
                'k-', 'LineWidth', 2.8, 'HandleVisibility', 'off');
            errorbar(ax, x_pos, m_val, se_val, 'k', 'LineStyle', 'none', ...
                'LineWidth', 1.8, 'CapSize', 4, 'HandleVisibility', 'off');

            % 4. Two-tailed Wilcoxon Signed-Rank Test vs. 0 ms (dynamic bracket placement)
            p_val = signrank(pts_12, 0, 'tail', 'both');
            if p_val < 0.05
                star = '*'; if p_val < 0.01, star = '**'; end; if p_val < 0.001, star = '***'; end
                by_base  = min(y_top_v + 0.04 * y_span, ylim_3c(2) - 0.09 * y_span);
                by_tick  = by_base - 0.02 * y_span;
                bx_left  = x_pos - violin_hw * 0.95;
                bx_right = x_pos + violin_hw * 0.95;

                plot(ax, [bx_left, bx_left, bx_right, bx_right], ...
                    [by_tick, by_base, by_base, by_tick], ...
                    'k-', 'LineWidth', 2.5, 'HandleVisibility', 'off');
                text(ax, x_pos, by_base + 0.005 * y_span, star, 'FontSize', 36, 'FontWeight', 'bold', ...
                    'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Color', 'k');
            end
        end
    end

    xlim(ax, [0.4, raw_num_sig + 0.6]);
    ylim(ax, ylim_3c);
    xticks(ax, 1:raw_num_sig);
    xticklabels(ax, arrayfun(@(d) sprintf('\\xi_%d', d), 1:raw_num_sig, 'UniformOutput', false));
    xtickangle(ax, 0);
    xlabel(ax, 'Spatial Direction', 'FontSize', 30, 'FontWeight', 'bold');

    title(ax, band_titles{b}, 'FontSize', 33, 'FontWeight', 'bold');
    if b == 1
        ylabel(ax, '\Delta Latency vs. Cued (ms)', 'FontSize', 37, 'FontWeight', 'bold');
    else
        yticklabels(ax, {});
    end
    grid(ax, 'on');
    box(ax, 'off');

    if b == 4
        lgd = legend(ax, [h_cond_lgd(1), h_cond_lgd(2), h_base], ...
            {'Unpred. 500', 'Rand. 500', 'Cued (0 ms)'}, ...
            'Box', 'on', 'FontSize', 28);
        lgd.Layout.Tile = 'east';
    end
end

set(fig3C, 'Color', 'w', 'InvertHardcopy', 'off');
set(fig3C, 'PaperUnits', 'inches', 'PaperSize', [22, 9], ...
    'PaperPosition', [0, 0, 22, 9], 'PaperPositionMode', 'manual');

fig3C_lat_png = fullfile(output_path, 'Figure_3C_PerDirection_Latency_Violin_600ppi.png');
fig3C_lat_svg = fullfile(output_path, 'Figure_3C_PerDirection_Latency_Violin.svg');
exportgraphics(fig3C, fig3C_lat_png, 'Resolution', 600, 'BackgroundColor', 'white');
exportgraphics(fig3C, fig3C_lat_svg, 'ContentType', 'vector');
close(fig3C);


end

function fig_data = local_resolve_fig_data(fig_data_in)
    if nargin >= 1 && isstruct(fig_data_in)
        fig_data = fig_data_in;
        return;
    end
    if nargin >= 1 && (ischar(fig_data_in) || isstring(fig_data_in))
        mat_path = char(fig_data_in);
    else
        if exist('I:\', 'dir') || exist('H:\', 'dir')
            base_out = 'C:\Users\sinad\OneDrive - Georgia Institute of Technology\Dr. Sederberg MaTRIX Lab\Research Paper\';
        elseif exist('G:\', 'dir')
            base_out = 'C:\Users\sdabiri\OneDrive - Georgia Institute of Technology\Dr. Sederberg MaTRIX Lab\Research Paper\';
        else
            error('Pass fig_data struct or path to manuscript_figure_data.mat.');
        end
        mat_path = fullfile(base_out, 'ch-ch_cov', 'manuscript_figure_data.mat');
    end
    if ~exist(mat_path, 'file')
        error('Could not find %s. Run condition_subspace_cov.m first.', mat_path);
    end
    fprintf('Loading saved figure workspace from: %s\n', mat_path);
    S = load(mat_path, 'fig_data');
    fig_data = S.fig_data;
end
