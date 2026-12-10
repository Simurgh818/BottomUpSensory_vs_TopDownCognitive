function plot_supp_figure_2(fig_data)
% PLOT_SUPP_FIGURE_2 Generates Supplemental Figure 2A (Full-Epoch Trajectories [-0.6, 2.5 s])
%   and Supplemental Figure 2B (Multi-Band % Sustained Baseline Shift Violins).
%   Can be called from condition_subspace_cov.m with fig_data, or run standalone:
%     plot_supp_figure_2()

if nargin < 1, fig_data = []; end
fig_data = local_resolve_fig_data(fig_data);

style       = get_plot_style();
clean_name  = style.clean_name;
cond_colors = style.cond_colors;
cond_styles = style.cond_styles;
cond_widths = style.cond_widths;

cfg                  = fig_data.cfg;
output_path          = fig_data.output_path;
t_centers            = fig_data.t_centers;
valid_retained_subjs = fig_data.valid_retained_subjs;
subj_group_names     = fig_data.subj_group_names;
fig_tags             = fig_data.fig_tags;
bands_to_process     = fig_data.bands_to_process;
aggregate_sust       = fig_data.aggregate_sust;

%% =========================================================================
%% SUPPLEMENTAL FIGURE 2A: PER-BAND FULL TRAJECTORIES [-0.6 to 2.5 s]
%% =========================================================================
curr_subjs = valid_retained_subjs;
curr_n     = length(curr_subjs);
g_name     = subj_group_names{1};

for band_idx = 1:length(bands_to_process)
    band_name = bands_to_process{band_idx};
    group_dir = fullfile(output_path, 'group', band_name, 'Universal_5D');
    res_file  = fullfile(group_dir, 'results.mat');
    if ~exist(res_file, 'file')
        warning('Missing results.mat for %s — skipping Supplemental Figure 2A.', band_name);
        continue;
    end
    R = load(res_file, 'traj_splits', 'conserved_dirs', 'm_cons');
    sig_components = R.conserved_dirs;
    num_sig        = R.m_cons;
    subj_mean_traj = squeeze(mean(R.traj_splits, 4, 'omitnan'));

        % -----------------------------------------------------------------
        % 2. SUPPLEMENTAL FIGURE 2: FULL TRAJECTORIES [-0.6 to 2.5 s]
        % -----------------------------------------------------------------
        grp_mean_traj = squeeze(mean(subj_mean_traj(:, :, :, curr_subjs), 4, 'omitnan'));
        grp_sem_traj  = squeeze(std(subj_mean_traj(:, :, :, curr_subjs), 0, 4, 'omitnan')) ./ sqrt(curr_n);

        supp2a_w = 2050;
        supp2a_h = max(550, num_sig * 420);
        figsupp2 = figure('Units', 'pixels', 'Position', [100, 100, supp2a_w, supp2a_h], ...
            'Color', 'w', 'Visible', 'off', ...
            'PaperUnits', 'inches', 'PaperSize', [supp2a_w/100, supp2a_h/100], ...
            'PaperPosition', [0, 0, supp2a_w/100, supp2a_h/100], 'PaperPositionMode', 'manual');
        tiledlayout(num_sig, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

        for k_idx = 1:num_sig
            k = sig_components(k_idx);
            row_upper  = grp_mean_traj(:, k, :) + grp_sem_traj(:, k, :);
            cp3a_max_y = max(row_upper(:), [], 'omitnan') * 1.18;
            if isempty(cp3a_max_y) || isnan(cp3a_max_y) || cp3a_max_y <= 0, cp3a_max_y = 10; end

            % Left Column: Stimulus Delivered ([-0.6, 3.0 s])
            nexttile; hold on; set(gca, 'FontSize', 18, 'Color', 'w', 'TickDir', 'out');
            xline(0, 'k--', 'LineWidth', 1.2, 'HandleVisibility', 'off');

            for c_cell = [{'P1'}, cfg.group_A]
                c_str = c_cell{1};
                c_idx = find(strcmp(cfg.all_conds, c_str));
                y_val = reshape(grp_mean_traj(c_idx, k, :), 1, []);
                y_sem = reshape(grp_sem_traj(c_idx, k, :), 1, []);
                fill([t_centers, fliplr(t_centers)], max(0, [y_val + y_sem, fliplr(y_val - y_sem)]), ...
                    cond_colors(c_str), 'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');
                plot(t_centers, y_val, 'Color', cond_colors(c_str), 'LineStyle', cond_styles(c_str), ...
                    'LineWidth', cond_widths(c_str), 'DisplayName', clean_name(c_str));
            end
            grid on; xlim([-0.6, 2.5]); xticks(-0.5:0.5:2.5); ylim([0, cp3a_max_y]);
            ylabel(sprintf('\\xi_%d Proj. Var', k), 'FontSize', 18, 'FontWeight', 'bold');
            if k_idx == 1, legend('Location', 'northeast', 'Box', 'off', 'FontSize', 15); end
            if k_idx == num_sig, xlabel('Time (s)', 'FontSize', 18, 'FontWeight', 'bold'); end

            % Right Column: Stimulus Omitted / Delayed ([-0.6, 3.0 s])
            nexttile; hold on; set(gca, 'FontSize', 18, 'Color', 'w', 'TickDir', 'out');
            xline(0, 'k--', 'LineWidth', 1.2, 'HandleVisibility', 'off');

            for c_cell = [{'P1'}, cfg.group_B]
                c_str = c_cell{1};
                c_idx = find(strcmp(cfg.all_conds, c_str));
                y_val = reshape(grp_mean_traj(c_idx, k, :), 1, []);
                y_sem = reshape(grp_sem_traj(c_idx, k, :), 1, []);
                fill([t_centers, fliplr(t_centers)], max(0, [y_val + y_sem, fliplr(y_val - y_sem)]), ...
                    cond_colors(c_str), 'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');
                plot(t_centers, y_val, 'Color', cond_colors(c_str), 'LineStyle', cond_styles(c_str), ...
                    'LineWidth', cond_widths(c_str), 'DisplayName', clean_name(c_str));
            end
            grid on; xlim([-0.6, 2.5]); xticks(-0.5:0.5:2.5); ylim([0, cp3a_max_y]);
            if k_idx == 1, legend('Location', 'northeast', 'Box', 'off', 'FontSize', 15); end
            if k_idx == num_sig, xlabel('Time (s)', 'FontSize', 18, 'FontWeight', 'bold'); end
        end
        set(figsupp2, 'Color', 'w', 'InvertHardcopy', 'off');
        set(figsupp2, 'PaperUnits', 'inches', 'PaperSize', [supp2a_w/100, supp2a_h/100], ...
            'PaperPosition', [0, 0, supp2a_w/100, supp2a_h/100], 'PaperPositionMode', 'manual');
        save_supp_3a = fullfile(group_dir, sprintf('Supp_Fig3A_FullTrajectories_%s_%s', band_name, g_name));
        try
            exportgraphics(figsupp2, [save_supp_3a, '.png'], 'Resolution', 600, 'BackgroundColor', 'white');
            print(figsupp2, [save_supp_3a, '.svg'], '-dsvg', '-vector');
        catch
            saveas(figsupp2, [save_supp_3a, '.png']);
        end
        close(figsupp2);


end

%% =========================================================================
%% Supplemental FIGURE 2B (FORMERLY 4C): MULTI-BAND % SUSTAINED VIOLIN PLOTS
%% (TWO-TAILED WILCOXON SIGNED-RANK TESTS)
%% =========================================================================
disp('Generating Figure 2B: Multi-Band Sustained % Violin Plots (Two-Tailed Wilcoxon Signed-Rank)...');

plot_bands  = {'Raw', 'Alpha', 'Beta', 'BetaAlphaRatio'};
band_labels_2b = {'Broadband', 'Alpha (8–12 Hz)', 'Beta (15–30 Hz)', 'Beta/Alpha Ratio'};

idx_P1      = find(strcmp(cfg.all_conds, 'P1'));
idx_P2_500  = find(strcmp(cfg.all_conds, 'P2_500'));
idx_P3_500  = find(strcmp(cfg.all_conds, 'P3_500'));
idx_P2_2000 = find(strcmp(cfg.all_conds, 'P2_2000'));
idx_P3_mis  = find(strcmp(cfg.all_conds, 'P3_missing'));

n_conds_2b  = length(cfg.all_conds); % 5 conditions
groupwidth  = 0.76;
get_x_pos   = @(b, c) b - groupwidth/2 + (2*c - 1) * groupwidth / (2*n_conds_2b);
violin_hw   = (groupwidth / (2 * n_conds_2b)) * 0.84; % Half-width of each violin

for g = 1:length(subj_group_names)
    cohort_str = strrep(subj_group_names{g}, '_', ' ');
    supplFig2B = figure('Position', [80, 80, 1800, 880], ...
        'Name', sprintf('Figure 4C: Sustained Violin Plot (%s)', cohort_str), ...
        'Color', 'w', 'Visible', 'off');
    ax_2b = axes('Parent', supplFig2B, 'Color', 'w');
    hold(ax_2b, 'on');
    set(ax_2b, 'FontSize', 22, 'FontWeight', 'bold', 'LineWidth', 1.5, 'TickDir', 'out', 'Color', 'w');

    % Subtle vertical dividers between signal tiers
    for b_div = 1:(length(plot_bands) - 1)
        xline(ax_2b, b_div + 0.5, ':', 'Color', [0.80 0.80 0.80], 'LineWidth', 1.4, 'HandleVisibility', 'off');
    end

    Y_mean = zeros(length(plot_bands), n_conds_2b);
    Y_se   = zeros(length(plot_bands), n_conds_2b);
    Y_max  = zeros(length(plot_bands), n_conds_2b);
    h_lgd  = gobjects(1, n_conds_2b);

    for b = 1:length(plot_bands)
        b_name = plot_bands{b};
        if ~isfield(aggregate_sust, b_name) || length(aggregate_sust.(b_name).cohort) < g
            continue;
        end

        % Subject-level sustained % matrix: [5 conds x 12 subjects]
        sust_mat = aggregate_sust.(b_name).cohort(g).subj_data;

        for c = 1:n_conds_2b
            cond_k = cfg.all_conds{c};
            col_c  = cond_colors(cond_k);
            x_pos  = get_x_pos(b, c);

            pts = sust_mat(c, :);
            pts = pts(~isnan(pts));
            if isempty(pts), continue; end

            Y_mean(b, c) = mean(pts, 'omitnan');
            Y_se(b, c)   = std(pts, 0, 'omitnan') / sqrt(length(pts));
            Y_max(b, c)  = max(pts);

            % 1. Draw Smooth Symmetric Violin Envelope
            if length(pts) > 2 && std(pts) > 1e-4
                y_min_v = max(0, min(pts) - 1.5 * std(pts));
                y_max_v = min(68, max(pts) + 1.5 * std(pts));
                y_grid  = linspace(y_min_v, y_max_v, 100);
                [f_dens, y_eval_v] = ksdensity(pts, y_grid);
                if max(f_dens) > 0
                    f_norm = (f_dens / max(f_dens)) * violin_hw;
                    h_patch = fill(ax_2b, [x_pos - f_norm, fliplr(x_pos + f_norm)], ...
                        [y_eval_v, fliplr(y_eval_v)], col_c, ...
                        'FaceAlpha', 0.28, 'EdgeColor', col_c, 'LineWidth', 1.4, ...
                        'DisplayName', clean_name(cond_k));
                    if b == 1
                        h_lgd(c) = h_patch;
                    else
                        h_patch.HandleVisibility = 'off';
                    end
                end
            end

            % 2. Overlay 12 Individual Participant Dots Inside the Violin
            rng(500 * b + 20 * c);
            x_jit = x_pos + (rand(size(pts)) - 0.5) * (violin_hw * 0.80);
            h_sc = scatter(ax_2b, x_jit, pts, 42, col_c, 'filled', ...
                'MarkerFaceAlpha', 0.80, 'MarkerEdgeColor', 'k', 'LineWidth', 0.5, ...
                'DisplayName', clean_name(cond_k));
            if b == 1 && ~isgraphics(h_lgd(c))
                h_lgd(c) = h_sc;
            else
                h_sc.HandleVisibility = 'off';
            end

            % 3. Horizontal Mean Bar + Vertical SEM Error Bar
            plot(ax_2b, [x_pos - violin_hw*0.75, x_pos + violin_hw*0.75], ...
                [Y_mean(b, c), Y_mean(b, c)], 'k-', 'LineWidth', 2.8, 'HandleVisibility', 'off');
            errorbar(ax_2b, x_pos, Y_mean(b, c), Y_se(b, c), 'k', ...
                'LineStyle', 'none', 'LineWidth', 1.8, 'CapSize', 4, 'HandleVisibility', 'off');
        end
    end

    xlim(ax_2b, [0.4, length(plot_bands) + 0.6]);
    xticks(ax_2b, 1:length(plot_bands));
    xticklabels(ax_2b, band_labels_2b);
    ylabel(ax_2b, 'Sustained Baseline Shift (%)', 'FontSize', 26, 'FontWeight', 'bold');

    valid_lgd = h_lgd(isgraphics(h_lgd));
    if ~isempty(valid_lgd)
        lgd = legend(ax_2b, valid_lgd, 'Location', 'north', 'Box', 'off', 'Orientation', 'horizontal');
        lgd.FontSize = 18;
    end
    grid(ax_2b, 'on');
    box(ax_2b, 'off');

    % Dynamically size y-axis ceiling to accommodate violin tops and brackets
    y_ceil = max(62, ceil(max(Y_max(:)) * 1.18));
    ylim(ax_2b, [0, y_ceil]);

    % Bracket & Annotation for Narrowband AC Signals (Alpha & Beta)
    plot(ax_2b, [1.6, 3.4], [4.5, 4.5], 'k-', 'LineWidth', 2, 'HandleVisibility', 'off');
    plot(ax_2b, [1.6, 1.6], [3.2, 4.5], 'k-', 'LineWidth', 2, 'HandleVisibility', 'off');
    plot(ax_2b, [3.4, 3.4], [3.2, 4.5], 'k-', 'LineWidth', 2, 'HandleVisibility', 'off');
    text(ax_2b, 2.5, 6.8, 'Transient Waves Only (< 3% Baseline Shift)', ...
        'FontSize', 20, 'Color', 'k', 'FontWeight', 'bold', ...
        'HorizontalAlignment', 'center', 'BackgroundColor', 'w', 'Margin', 2);

    % =====================================================================
    % TWO-TAILED WILCOXON SIGNED-RANK TESTS (`signrank(x, y)`)
    % =====================================================================
    % 1. Raw Band (b=1): Cued vs Rand 500 & Cued vs Rand Missing
    if isfield(aggregate_sust, 'Raw') && length(aggregate_sust.Raw.cohort) >= g && ~isempty(idx_P1)
        raw_data = aggregate_sust.Raw.cohort(g).subj_data;
        if size(raw_data, 2) > 1
            y_shift = 3.0;

            if ~isempty(idx_P3_500)
                p1 = signrank(raw_data(idx_P1, :), raw_data(idx_P3_500, :), 'tail', 'both');
                if ~isnan(p1) && p1 < 0.05
                    x1 = get_x_pos(1, idx_P1); x2 = get_x_pos(1, idx_P3_500);
                    y  = max(Y_max(1, [idx_P1, idx_P3_500])) + y_shift;
                    plot(ax_2b, [x1, x1, x2, x2], [y, y+1.5, y+1.5, y], 'k-', 'LineWidth', 1.8, 'HandleVisibility', 'off');
                    star = '*'; if p1 < 0.01, star = '**'; end; if p1 < 0.001, star = '***'; end
                    text(ax_2b, mean([x1, x2]), y+2.0, star, 'FontSize', 22, 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
                    y_shift = y_shift + 6.0;
                end
            end

            if ~isempty(idx_P3_mis)
                p2 = signrank(raw_data(idx_P1, :), raw_data(idx_P3_mis, :), 'tail', 'both');
                if ~isnan(p2) && p2 < 0.05
                    x1 = get_x_pos(1, idx_P1); x2 = get_x_pos(1, idx_P3_mis);
                    y  = max(Y_max(1, [idx_P1, idx_P3_mis])) + y_shift;
                    plot(ax_2b, [x1, x1, x2, x2], [y, y+1.5, y+1.5, y], 'k-', 'LineWidth', 1.8, 'HandleVisibility', 'off');
                    star = '*'; if p2 < 0.01, star = '**'; end; if p2 < 0.001, star = '***'; end
                    text(ax_2b, mean([x1, x2]), y+2.0, star, 'FontSize', 22, 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
                end
            end
        end
    end

    % 2. Alpha (b=2) and Beta (b=3) Bands
    for b_idx = 2:3
        b_name = plot_bands{b_idx};
        if isfield(aggregate_sust, b_name) && length(aggregate_sust.(b_name).cohort) >= g && ~isempty(idx_P1)
            sust_data = aggregate_sust.(b_name).cohort(g).subj_data;
            if size(sust_data, 2) > 1 && ~isempty(idx_P3_500)
                p_ab1 = signrank(sust_data(idx_P1, :), sust_data(idx_P3_500, :), 'tail', 'both');
                if ~isnan(p_ab1) && p_ab1 < 0.05
                    x1 = get_x_pos(b_idx, idx_P1); x2 = get_x_pos(b_idx, idx_P3_500);
                    y  = max(Y_max(b_idx, [idx_P1, idx_P3_500])) + 9.5;
                    plot(ax_2b, [x1, x1, x2, x2], [y, y+1.0, y+1.0, y], 'k-', 'LineWidth', 1.8, 'HandleVisibility', 'off');
                    star = '*'; if p_ab1 < 0.01, star = '**'; end; if p_ab1 < 0.001, star = '***'; end
                    text(ax_2b, mean([x1, x2]), y+1.5, star, 'FontSize', 22, 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
                end
            end
        end
    end

    % 3. Beta/Alpha Ratio (b=4): Unpred 2000 vs Cued & Unpred 2000 vs Unpred 500
    if isfield(aggregate_sust, 'BetaAlphaRatio') && length(aggregate_sust.BetaAlphaRatio.cohort) >= g && ~isempty(idx_P2_2000)
        ratio_data = aggregate_sust.BetaAlphaRatio.cohort(g).subj_data;
        if size(ratio_data, 2) > 1
            y_shift = 2.5;

            if ~isempty(idx_P1)
                p3 = signrank(ratio_data(idx_P2_2000, :), ratio_data(idx_P1, :), 'tail', 'both');
                if ~isnan(p3) && p3 < 0.05
                    x1 = get_x_pos(4, idx_P1); x2 = get_x_pos(4, idx_P2_2000);
                    y  = max(Y_max(4, [idx_P1, idx_P2_2000])) + y_shift;
                    plot(ax_2b, [x1, x1, x2, x2], [y, y+1.5, y+1.5, y], 'k-', 'LineWidth', 1.8, 'HandleVisibility', 'off');
                    star = '*'; if p3 < 0.01, star = '**'; end; if p3 < 0.001, star = '***'; end
                    text(ax_2b, mean([x1, x2]), y+2.0, star, 'FontSize', 22, 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
                    y_shift = y_shift + 5.5;
                end
            end

            if ~isempty(idx_P2_500)
                p4 = signrank(ratio_data(idx_P2_2000, :), ratio_data(idx_P2_500, :), 'tail', 'both');
                if ~isnan(p4) && p4 < 0.05
                    x1 = get_x_pos(4, idx_P2_500); x2 = get_x_pos(4, idx_P2_2000);
                    y  = max(Y_max(4, [idx_P2_500, idx_P2_2000])) + y_shift;
                    plot(ax_2b, [x1, x1, x2, x2], [y, y+1.5, y+1.5, y], 'k-', 'LineWidth', 1.8, 'HandleVisibility', 'off');
                    star = '*'; if p4 < 0.01, star = '**'; end; if p4 < 0.001, star = '***'; end
                    text(ax_2b, mean([x1, x2]), y+2.0, star, 'FontSize', 22, 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
                end
            end
        end
    end

    set(supplFig2B, 'Color', 'w', 'InvertHardcopy', 'off');
    save_file_2b = fullfile(output_path, sprintf('Supplemental_Figure_2B_MultiBand_Sustained_%s', fig_tags{g}));
    try
        exportgraphics(supplFig2B, [save_file_2b, '.png'], 'Resolution', 600, 'BackgroundColor', 'white');
        saveas(supplFig2B, [save_file_2b, '.svg']);
    catch
    end
    close(supplFig2B);
end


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
