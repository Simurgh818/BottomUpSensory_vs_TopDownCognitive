function plot_figure_2(fig_data)
% PLOT_FIGURE_2 Generates Manuscript Figures 2A (Scree), 2B (Topos Before/After),
%   2C (Cosine Sim Heatmaps & Permutation Nulls), and 2D/2E (Cross-Component Sim).
%   Can be called from condition_subspace_cov.m with fig_data, or run standalone:
%     plot_figure_2()

if nargin < 1, fig_data = []; end
fig_data = local_resolve_fig_data(fig_data);

get_plot_style();

cfg                  = fig_data.cfg;
output_path          = fig_data.output_path;
EEG                  = struct('chanlocs', fig_data.chanlocs);
valid_retained_subjs = fig_data.valid_retained_subjs;
bands_to_process     = fig_data.bands_to_process;
aggregate_spectra    = fig_data.aggregate_spectra;
alpha_cons           = fig_data.alpha_cons;
min_sim_cons         = fig_data.min_sim_cons;
n_ret                = length(valid_retained_subjs);

%% =========================================================================
%% FIGURE 2A (FORMERLY 3B): MULTI-BAND SCREE PLOT (NO VERTICAL LINES, LARGER LEGEND)
%% =========================================================================
fig2A = figure('Position', [100, 100, 1100, 750], 'Name', 'Figure 2A: Scree Plot', 'Color', 'w');
hold on;
set(gca, 'FontSize', 20, 'FontWeight', 'bold', 'LineWidth', 1.5, 'TickDir', 'out', 'Color', 'w');

bands       = {'Raw', 'Alpha', 'Beta', 'BetaAlphaRatio'};
band_labels = {'Broadband', 'Alpha (8-12 Hz)', 'Beta (15-30 Hz)', 'Beta/Alpha Ratio'};
colors_2a   = {[0 0 0], [0 0.45 0.70], [0.80 0.40 0.00], [0.80 0.60 0.70]};
styles_2a   = {'-', '--', ':', '-.'};
markers_2a  = {'o', 's', '^', 'd'};

for b = 1:length(bands)
    if isfield(aggregate_spectra, bands{b})
        plot(1:cfg.num_ch, aggregate_spectra.(bands{b}), ...
            'LineStyle', styles_2a{b}, 'Marker', markers_2a{b}, ...
            'Color', colors_2a{b}, 'LineWidth', 2.8, 'MarkerSize', 9, ...
            'MarkerFaceColor', colors_2a{b}, 'DisplayName', band_labels{b});
    end
end

% Removed vertical truncation lines and text per lab feedback; kept clean 85% horizontal reference
yline(85, 'k:', 'LineWidth', 1.8, 'DisplayName', '85% Variance');

xlim([0.5, 15]); xticks(1:15); ylim([0, 100]); yticks(0:20:100);
xlabel('Number of Spatial Directions', 'FontSize', 22, 'FontWeight', 'bold');
ylabel('Cumulative Variance Explained (%)', 'FontSize', 22, 'FontWeight', 'bold');

% Enlarged legend, removed top title
lgd = legend('Location', 'southeast', 'Box', 'off');
lgd.FontSize = 24;
grid on; box on;

exportgraphics(fig2A, fullfile(output_path, 'Figure_2A_ScreePlot_600ppi.png'), 'Resolution', 600);
saveas(fig2A, fullfile(output_path, 'Figure_2A_ScreePlot.svg'));
close(fig2A);



%% =========================================================================
%% FIGURES 2B, 2C, 2D & 2E: PER-BAND TOPOGRAPHIES & ALIGNMENT DIAGNOSTICS
%% =========================================================================
for band_idx = 1:length(bands_to_process)
    band_name = bands_to_process{band_idx};
    group_dir = fullfile(output_path, 'group', band_name, 'Universal_5D');
    sim_file  = fullfile(group_dir, 'subj_subj_similarity.mat');
    spec_file = fullfile(group_dir, 'spectra.mat');
    if ~exist(sim_file, 'file') || ~exist(spec_file, 'file')
        warning('Missing similarity/spectra MAT files for %s — skipping Figure 2B-2E.', band_name);
        continue;
    end
    S_sim  = load(sim_file);
    S_spec = load(spec_file, 'match_order_log');

    Xi_unaligned         = S_sim.Xi_unaligned;
    Xi_aligned           = S_sim.Xi_aligned;
    subj_subj_sim_before = S_sim.subj_subj_sim_before;
    true_mean_sim_before = S_sim.true_mean_sim_before;
    null_mean_sim_before = S_sim.null_mean_sim_before;
    p_vals_before        = S_sim.p_vals_before;
    thresh_95_before     = S_sim.thresh_95_before;
    subj_subj_sim        = S_sim.subj_subj_sim;
    true_mean_sim        = S_sim.true_mean_sim;
    null_mean_sim        = S_sim.null_mean_sim;
    p_vals               = S_sim.p_vals;
    thresh_95            = S_sim.thresh_95;
    match_order_log      = S_spec.match_order_log;

    % ------------------------------------------------------------------
    % FIGURE 2B: SPATIAL TOPOGRAPHIES (BEFORE vs. AFTER HUNGARIAN ALIGNMENT)
    % ------------------------------------------------------------------
    % Tip: If a specific subject swapped components (see match_order_log printout),
    % you can include them in subjs_topo (e.g., subjs_topo = [1, 2, 5, 7];)
    subjs_topo = valid_retained_subjs(1:min(4, length(valid_retained_subjs)));
    n_rows_B   = length(subjs_topo);

    % Sign-align Xi_unaligned to Subject 1 (no reordering) purely for visual polarity consistency
    Xi_unaligned_signed = Xi_unaligned;
    ref_align_subj      = valid_retained_subjs(1);
    for s = valid_retained_subjs(2:end)
        for k = 1:cfg.m
            if dot(Xi_unaligned_signed(:, k, s), Xi_unaligned_signed(:, k, ref_align_subj)) < 0
                Xi_unaligned_signed(:, k, s) = -Xi_unaligned_signed(:, k, s);
            end
        end
    end

    topo_stages_B = { ...
        'Before Hungarian Alignment', 'Figure_2B_Deliverable_B_Topos_BeforeMatchPairs', Xi_unaligned_signed; ...
        'After Hungarian Alignment',  'Figure_2B_Deliverable_B_Topos_AfterMatchPairs',  Xi_aligned};

    fig_w_B = 220 * cfg.m + 120;
    fig_h_B = 210 * n_rows_B;

    for st_b = 1:size(topo_stages_B, 1)
        stage_lbl_B = topo_stages_B{st_b, 1};
        file_name_B = topo_stages_B{st_b, 2};
        Xi_plot_B   = topo_stages_B{st_b, 3};

        figB = figure('Units', 'pixels', 'Position', [100, 100, fig_w_B, fig_h_B], ...
            'Color', 'w', 'Visible', 'off', ...
            'Name', sprintf('Figure 2B (%s): %s', band_name, stage_lbl_B), ...
            'PaperUnits', 'inches', 'PaperSize', [fig_w_B/100, fig_h_B/100], ...
            'PaperPosition', [0, 0, fig_w_B/100, fig_h_B/100], 'PaperPositionMode', 'manual');

        for r_idx = 1:n_rows_B
            s = subjs_topo(r_idx);
            for k = 1:cfg.m
                ax_b = subplot(n_rows_B, cfg.m, (r_idx - 1) * cfg.m + k);
                pos_b = get(ax_b, 'Position');
                pos_b(1) = pos_b(1) * 0.92;
                pos_b(3) = pos_b(3) * 0.92;
                set(ax_b, 'Position', pos_b, 'Color', 'w');

                topoplot(Xi_plot_B(:, k, s), EEG.chanlocs, 'maplimits', [-0.4, 0.4], ...
                    'electrodes', 'on', 'style', 'map', 'shading', 'interp', ...
                    'colormap', parula(256));
                colormap(ax_b, parula(256)); clim(ax_b, [-0.4, 0.4]);

                % Column header (\xi_1 ... \xi_m) on the top row
                if r_idx == 1
                    title(sprintf('\\xi_%d', k), 'FontSize', 24, 'FontWeight', 'bold');
                end

                % Row label (Subj ID) on the first column
                if k == 1
                    text(-0.75, 0, sprintf('Subj %d', s), 'Rotation', 90, ...
                        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
                        'FontSize', 20, 'FontWeight', 'bold');
                end
            end
        end

        cb_B = colorbar('Position', [0.91, 0.15, 0.018, 0.72]);
        cb_B.Limits           = [-0.4, 0.4];
        cb_B.Ticks            = -0.4 : 0.2 : 0.4;
        cb_B.Label.String     = 'Spatial Weight (a.u.)';
        cb_B.Label.FontSize   = 20;
        cb_B.Label.FontWeight = 'bold';
        cb_B.FontSize         = 16;

        colormap(figB, parula(256));
        all_axes_B = findall(figB, 'type', 'axes');
        for a = 1:length(all_axes_B), colormap(all_axes_B(a), parula(256)); end

        set(figB, 'Color', 'w', 'InvertHardcopy', 'off');
        set(figB, 'PaperUnits', 'inches', 'PaperSize', [fig_w_B/100, fig_h_B/100], ...
            'PaperPosition', [0, 0, fig_w_B/100, fig_h_B/100], 'PaperPositionMode', 'manual');

        save_file_B = fullfile(group_dir, file_name_B);
        exportgraphics(figB, [save_file_B, '.png'], 'Resolution', 600, 'BackgroundColor', 'white');
        exportgraphics(figB, [save_file_B, '.svg'], 'ContentType', 'vector');
        fprintf('  -> Exported Figure 2B (%s): %s\n', stage_lbl_B, [save_file_B, '.png']);
        close(figB);
    end


    % ==================================================================
    % RENDER BOTH FIGURE 2C VERSIONS (BEFORE & AFTER HUNGARIAN ALIGNMENT)
    % ==================================================================
    fig2C_stages = { ...
        'BeforeMatchPairs', subj_subj_sim_before, true_mean_sim_before, null_mean_sim_before, p_vals_before, thresh_95_before; ...
        'AfterMatchPairs',  subj_subj_sim,        true_mean_sim,        null_mean_sim,        p_vals,        thresh_95};

    fig_w = 1920;
    fig_h = 880;

    for st_c = 1:size(fig2C_stages, 1)
        st_tag  = fig2C_stages{st_c, 1};
        sim_mat = fig2C_stages{st_c, 2};
        obs_sim = fig2C_stages{st_c, 3};
        nul_sim = fig2C_stages{st_c, 4};
        p_vec   = fig2C_stages{st_c, 5};
        th_vec  = fig2C_stages{st_c, 6};

        figC_comb = figure('Units', 'pixels', 'Position', [60, 40, fig_w, fig_h], ...
            'Color', 'w', 'Visible', 'off', ...
            'Name', sprintf('Figure 2C (%s — %s)', band_name, st_tag), ...
            'PaperUnits', 'inches', 'PaperSize', [fig_w/100, fig_h/100], ...
            'PaperPosition', [0, 0, fig_w/100, fig_h/100], 'PaperPositionMode', 'manual');

        left_m  = 0.065;
        right_m = 0.085;
        h_gap   = 0.024;
        avail_w = 1.0 - left_m - right_m;
        col_w   = (avail_w - (cfg.m - 1) * h_gap) / cfg.m;

        h_hm   = (col_w * fig_w) / fig_h;
        h_hist = 0.75 * h_hm;
        y_hist = 0.090;
        v_gap  = 0.140;
        y_hm   = y_hist + h_hist + v_gap;

        % ROW 1: PAIRWISE COSINE SIMILARITY HEATMAPS
        for k = 1:cfg.m
            x_col = left_m + (k - 1) * (col_w + h_gap);
            ax_hm = axes('Position', [x_col, y_hm, col_w, h_hm], 'Color', 'w');

            imagesc(ax_hm, sim_mat(:, :, k));
            colormap(ax_hm, parula(256)); clim(ax_hm, [0, 1]); axis(ax_hm, 'square');
            set(ax_hm, 'FontSize', 16, 'FontWeight', 'bold', 'LineWidth', 1.2, 'TickDir', 'out');

            title(ax_hm, sprintf('\\xi_%d', k), 'FontSize', 24, 'FontWeight', 'bold');
            xticks(ax_hm, [1, n_ret]); yticks(ax_hm, [1, n_ret]);
            xlabel(ax_hm, 'Subject', 'FontSize', 16, 'FontWeight', 'bold');

            if k == 1
                ylabel(ax_hm, 'Subject Index', 'FontSize', 20, 'FontWeight', 'bold');
            else
                yticklabels(ax_hm, {});
            end
        end

        % COLORBAR RESTRICTED TO HEATMAP ROW
        x_cb = left_m + cfg.m * col_w + (cfg.m - 1) * h_gap + 0.015;
        w_cb = 0.012;
        ax_cb = axes('Position', [x_cb, y_hm, w_cb, h_hm], 'Visible', 'off');
        colormap(ax_cb, parula(256)); clim(ax_cb, [0, 1]);
        cb_sim = colorbar(ax_cb, 'Position', [x_cb, y_hm, w_cb, h_hm]);
        cb_sim.AxisLocation     = 'out';
        cb_sim.TickDirection    = 'out';
        cb_sim.FontSize         = 15;
        cb_sim.Label.String     = '|Cosine Similarity|';
        cb_sim.Label.FontSize   = 18;
        cb_sim.Label.FontWeight = 'bold';

        % ROW 2: PERMUTATION TEST HISTOGRAMS
        for k = 1:cfg.m
            x_col = left_m + (k - 1) * (col_w + h_gap);
            ax_hist = axes('Position', [x_col, y_hist, col_w, h_hist], 'Color', 'w');
            hold(ax_hist, 'on');
            set(ax_hist, 'FontSize', 15, 'FontWeight', 'bold', 'LineWidth', 1.2, 'TickDir', 'out');

            histogram(ax_hist, nul_sim(k, :), 30, 'Normalization', 'probability', ...
                'FaceColor', [0.72 0.72 0.72], 'EdgeColor', 'none');

            xline(ax_hist, th_vec(k), 'k--', 'LineWidth', 1.8, 'Label', '95% Thresh', ...
                'LabelOrientation', 'horizontal', 'LabelVerticalAlignment', 'top', ...
                'LabelHorizontalAlignment', 'left', 'FontSize', 13);

            if p_vec(k) < alpha_cons && obs_sim(k) >= min_sim_cons
                line_color = [0.80 0.40 0.00]; % Conserved mode (Okabe-Ito vermillion)
            else
                line_color = [0.25 0.25 0.25]; % Non-conserved mode (gray)
            end
            xline(ax_hist, obs_sim(k), '-', 'Color', line_color, 'LineWidth', 2.6, ...
                'Label', 'True Sim', 'LabelOrientation', 'horizontal', ...
                'LabelVerticalAlignment', 'middle', 'LabelHorizontalAlignment', 'left', 'FontSize', 13);

            title(ax_hist, sprintf('p = %.3f', p_vec(k)), 'FontSize', 18, 'FontWeight', 'bold');
            xlabel(ax_hist, 'Mean |Cosine Sim|', 'FontSize', 16, 'FontWeight', 'bold');

            if k == 1
                ylabel(ax_hist, 'Probability', 'FontSize', 18, 'FontWeight', 'bold');
            else
                yticklabels(ax_hist, {});
            end

            xlim(ax_hist, [0, max([max(nul_sim(k, :)), obs_sim(k)]) * 1.18]);
            grid(ax_hist, 'on'); box(ax_hist, 'on');
        end

        all_axes = findall(figC_comb, 'type', 'axes');
        for a = 1:length(all_axes), colormap(all_axes(a), parula(256)); end
        set(figC_comb, 'Color', 'w', 'InvertHardcopy', 'off');
        set(figC_comb, 'PaperUnits', 'inches', 'PaperSize', [fig_w/100, fig_h/100], ...
            'PaperPosition', [0, 0, fig_w/100, fig_h/100], 'PaperPositionMode', 'manual');

        save_comb_main = fullfile(group_dir, sprintf('Figure_2C_Deliverable_C_SubjSubj_Sim_Permutation_%s', st_tag));
        exportgraphics(figC_comb, [save_comb_main, '.png'], 'Resolution', 600, 'BackgroundColor', 'white');
        exportgraphics(figC_comb, [save_comb_main, '.svg'], 'ContentType', 'vector');
        fprintf('  -> Exported Figure 2C (%s): %s\n', st_tag, [save_comb_main, '.png']);
        close(figC_comb);
    end

    % ------------------------------------------------------------------
    % FIGURES 2D & 2E: FULL m x m CROSS-COMPONENT COSINE SIMILARITY
    % (BEFORE vs. AFTER HUNGARIAN MATCHPAIRS ALIGNMENT)
    % ------------------------------------------------------------------
    m_grid        = cfg.m;
    band_disp_2d  = strrep(strrep(band_name, 'BetaAlphaRatio', 'Beta/Alpha Ratio'), 'Raw', 'Broadband Raw');
    subj_tick_lbls = arrayfun(@(x) sprintf('%d', x), valid_retained_subjs, 'UniformOutput', false);

    align_stages = { ...
        'Before_MatchPairs', 'Before Hungarian Alignment', 'Figure_2D_CrossComponent_BeforeMatchPairs', Xi_unaligned; ...
        'After_MatchPairs',  'After Hungarian Alignment',  'Figure_2E_CrossComponent_AfterMatchPairs',  Xi_aligned};

    cross_comp_before = nan(n_ret, n_ret, m_grid, m_grid);
    cross_comp_after  = nan(n_ret, n_ret, m_grid, m_grid);

    for st_idx = 1:size(align_stages, 1)
        stage_title = align_stages{st_idx, 2};
        file_prefix = align_stages{st_idx, 3};
        Xi_curr     = align_stages{st_idx, 4};

        cross_comp_sim = nan(n_ret, n_ret, m_grid, m_grid);
        for k1 = 1:m_grid
            for k2 = 1:m_grid
                for idx1 = 1:n_ret
                    s1 = valid_retained_subjs(idx1);
                    v1 = Xi_curr(:, k1, s1);
                    n1 = norm(v1) + eps;
                    for idx2 = 1:n_ret
                        s2 = valid_retained_subjs(idx2);
                        v2 = Xi_curr(:, k2, s2);
                        cross_comp_sim(idx1, idx2, k1, k2) = abs(dot(v1, v2)) / (n1 * (norm(v2) + eps));
                    end
                end
            end
        end

        if st_idx == 1
            cross_comp_before = cross_comp_sim;
        else
            cross_comp_after  = cross_comp_sim;
        end

        % Locked canvas dimensions (16.5 x 15.0 in) for both 600 ppi PNG & Vector SVG
        fig_w_2d = 1650;
        fig_h_2d = 1500;
        figCC = figure('Units', 'pixels', 'Position', [50, 30, fig_w_2d, fig_h_2d], ...
            'Color', 'w', 'Visible', 'off', ...
            'Name', sprintf('%s (%s)', stage_title, band_disp_2d), ...
            'PaperUnits', 'inches', 'PaperSize', [16.5, 15.0], ...
            'PaperPosition', [0, 0, 16.5, 15.0], 'PaperPositionMode', 'manual');

        left_m  = 0.085;
        right_m = 0.130;
        top_m   = 0.085;
        bot_m   = 0.080;
        gap_x   = 0.015;
        gap_y   = 0.016;

        avail_w = 1.0 - left_m - right_m;
        avail_h = 1.0 - top_m  - bot_m;

        tile_px = min(((avail_w - (m_grid - 1) * gap_x) / m_grid) * fig_w_2d, ...
            ((avail_h - (m_grid - 1) * gap_y) / m_grid) * fig_h_2d);
        tile_w  = tile_px / fig_w_2d;
        tile_h  = tile_px / fig_h_2d;

        grid_total_w = m_grid * tile_w + (m_grid - 1) * gap_x;
        grid_total_h = m_grid * tile_h + (m_grid - 1) * gap_y;

        for k1 = 1:m_grid
            y_pos = bot_m + (m_grid - k1) * (tile_h + gap_y);
            for k2 = 1:m_grid
                x_pos = left_m + (k2 - 1) * (tile_w + gap_x);
                ax_cc = axes('Parent', figCC, 'Position', [x_pos, y_pos, tile_w, tile_h], 'Color', 'w');

                imagesc(ax_cc, cross_comp_sim(:, :, k1, k2));
                colormap(ax_cc, parula(256));
                clim(ax_cc, [0, 1]);
                axis(ax_cc, 'square');

                if k1 == k2, lw_box = 2.4; else, lw_box = 1.0; end
                set(ax_cc, 'FontSize', 10, 'FontWeight', 'bold', 'LineWidth', lw_box, 'TickDir', 'out');

                xticks(ax_cc, 1:n_ret);
                yticks(ax_cc, 1:n_ret);

                if k1 == 1
                    title(ax_cc, sprintf('\\xi_%d', k2), 'FontSize', 22, 'FontWeight', 'bold');
                end
                if k2 == 1
                    yticklabels(ax_cc, subj_tick_lbls);
                    ylabel(ax_cc, sprintf('\\xi_%d', k1), 'FontSize', 22, 'FontWeight', 'bold');
                else
                    yticklabels(ax_cc, {});
                end
                if k1 == m_grid
                    xticklabels(ax_cc, subj_tick_lbls);
                    xtickangle(ax_cc, 90);
                else
                    xticklabels(ax_cc, {});
                end
            end
        end

        ax_ov2d = axes('Parent', figCC, 'Position', [0, 0, 1, 1], 'Visible', 'off', ...
            'XLim', [0, 1], 'YLim', [0, 1]);
        text(ax_ov2d, left_m + grid_total_w / 2, 0.968, ...
            sprintf('Cross-Component |Cosine Sim| — %s (%s)', band_disp_2d, stage_title), ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
            'FontSize', 23, 'FontWeight', 'bold', 'Color', 'k');
        text(ax_ov2d, left_m + grid_total_w / 2, 0.022, 'Subject ID (Column Component)', ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
            'FontSize', 20, 'FontWeight', 'bold', 'Color', 'k');
        text(ax_ov2d, 0.018, bot_m + grid_total_h / 2, 'Subject ID (Row Component)', ...
            'Rotation', 90, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
            'FontSize', 20, 'FontWeight', 'bold', 'Color', 'k');

        x_cb2d = left_m + grid_total_w + 0.022;
        w_cb2d = 0.018;
        ax_cb2d = axes('Parent', figCC, 'Position', [x_cb2d, bot_m, w_cb2d, grid_total_h], 'Visible', 'off');
        colormap(ax_cb2d, parula(256));
        clim(ax_cb2d, [0, 1]);
        cb2d = colorbar(ax_cb2d, 'Position', [x_cb2d, bot_m, w_cb2d, grid_total_h]);
        cb2d.AxisLocation     = 'out';
        cb2d.TickDirection    = 'out';
        cb2d.FontSize         = 16;
        cb2d.Label.String     = '|Cosine Similarity|';
        cb2d.Label.FontSize   = 20;
        cb2d.Label.FontWeight = 'bold';

        set(figCC, 'Color', 'w', 'InvertHardcopy', 'off');
        set(figCC, 'PaperUnits', 'inches', 'PaperSize', [16.5, 15.0], ...
            'PaperPosition', [0, 0, 16.5, 15.0], 'PaperPositionMode', 'manual');

        save_cc_base = fullfile(group_dir, sprintf('%s_%s', file_prefix, band_name));
        exportgraphics(figCC, [save_cc_base, '.png'], 'Resolution', 600, 'BackgroundColor', 'white');
        exportgraphics(figCC, [save_cc_base, '.svg'], 'ContentType', 'vector');
        fprintf('  -> Exported %s: %s\n', stage_title, [save_cc_base, '.png']);
        close(figCC);
    end

    save(fullfile(group_dir, 'cross_component_similarity.mat'), ...
        'cross_comp_before', 'cross_comp_after', 'valid_retained_subjs', 'match_order_log', 'm_grid');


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
