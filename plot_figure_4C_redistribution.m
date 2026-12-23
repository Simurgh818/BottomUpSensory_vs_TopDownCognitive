function tbl_logS = plot_figure_4C_redistribution(fig_data)
% PLOT_FIGURE_4C_REDISTRIBUTION Visualizes pure spatial redistribution
%   log(s_i / s_Cued) across the first 3 spatial directions (Xi_1..Xi_3)
%   for Broadband Raw, Alpha (8-12 Hz), and Beta (15-30 Hz), matching the
%   3x2 violin layout of Figure 4A. Also prints and exports a summary table.
%
%   Usage:
%     plot_figure_4C_redistribution()          % loads manuscript_figure_data.mat
%     plot_figure_4C_redistribution(fig_data)  % called from main script

if nargin < 1, fig_data = []; end
fig_data = local_resolve_fig_data(fig_data);

if ~isfield(fig_data, 'aggregate_log_s')
    error('plot_figure_4C_redistribution:MissingLogS', ...
        'fig_data.aggregate_log_s not found. Run condition_subspace_cov_v2_4.m first.');
end

style       = get_plot_style();
clean_name  = style.clean_name;
cond_colors = style.cond_colors;

cfg              = fig_data.cfg;
output_path      = fig_data.output_path;
subj_group_names = fig_data.subj_group_names;
fig_tags         = fig_data.fig_tags;
aggregate_log_s  = fig_data.aggregate_log_s;
conserved_by_bd  = fig_data.conserved_dirs_by_band;

bands_4c       = {'Raw', 'Alpha', 'Beta'};
band_titles_4c = {'Broadband Raw', 'Alpha (8–12 Hz)', 'Beta (15–30 Hz)'};
n_dirs_plot    = 3;       % Visualize first 3 directions (Xi_1..Xi_3)
use_fdr_stars  = false;   % false = uncorrected p<0.05 (matches Fig 4A); true = BH-FDR q<0.05

fprintf('\nGenerating Figure 4C: Pure Spatial Redistribution log(s_i / s_Cued) Violins (Xi_1..Xi_3)...\n');

% --- 1. COMPUTE SYNCHRONIZED Y-LIMITS ACROSS RAW, ALPHA, AND BETA ---
all_y_4c = [];
for g_chk = 1:length(subj_group_names)
    for b_idx = 1:length(bands_4c)
        b_name = bands_4c{b_idx};
        if ~isfield(aggregate_log_s, b_name) || length(aggregate_log_s.(b_name).cohort) < g_chk
            continue;
        end
        s_mat  = aggregate_log_s.(b_name).cohort(g_chk).subj_data; % [nConds x m_cons x nSubjs]
        b_dirs = local_get_band_dirs(conserved_by_bd, b_name, size(s_mat, 2));
        for k = 1:n_dirs_plot
            d_pos = find(b_dirs == k, 1);
            if ~isempty(d_pos)
                vals = s_mat(:, d_pos, :);
                all_y_4c = [all_y_4c; vals(:)]; %#ok<AGROW>
            end
        end
    end
end
all_y_4c = all_y_4c(isfinite(all_y_4c));
if isempty(all_y_4c), all_y_4c = [-0.8, 0.8]; end

y_span_raw     = max(all_y_4c) - min(all_y_4c);
if y_span_raw <= 0, y_span_raw = 1.0; end
global_4c_ymin = floor((min(all_y_4c) - 0.12 * y_span_raw) * 4) / 4;
global_4c_ymax = ceil((max(all_y_4c)  + 0.30 * y_span_raw) * 4) / 4; % Extra headroom for top brackets
global_4c_ymin = min(global_4c_ymin, -1.0);
global_4c_ymax = max(global_4c_ymax,  1.0);
y_span         = global_4c_ymax - global_4c_ymin;

dx_offset_4c = [-0.18, +0.18];
violin_hw_4c = 0.14;

% --- 2. GENERATE 3x2 VIOLIN FIGURE ---
for g = 1:length(subj_group_names)
    cohort_str = strrep(subj_group_names{g}, '_', ' ');

    fig4C = figure('Position', [100, 40, 1750, 1400], ...
        'Name', sprintf('Figure 4C: Pure Spatial Redistribution Violins — %s', cohort_str), ...
        'Color', 'w', 'Visible', 'off');
    tiledlayout(3, 2, 'TileSpacing', 'loose', 'Padding', 'normal');

    for r_idx = 1:3
        b_name  = bands_4c{r_idx};
        b_title = band_titles_4c{r_idx};
        has_band_data = isfield(aggregate_log_s, b_name) && ...
            length(aggregate_log_s.(b_name).cohort) >= g && ...
            isfield(aggregate_log_s.(b_name).cohort(g), 'subj_data');

        if has_band_data
            s_data = aggregate_log_s.(b_name).cohort(g).subj_data; % [nConds x m_cons x nSubjs]
            b_dirs = local_get_band_dirs(conserved_by_bd, b_name, size(s_data, 2));
        end

        for col_idx = 1:2
            if col_idx == 1
                cond_group  = cfg.group_A; % {'P2_500', 'P3_500'}
                panel_label = sprintf('%s — Delivered (Pure Redistribution)', b_title);
            else
                cond_group  = cfg.group_B; % {'P2_2000', 'P3_missing'}
                panel_label = sprintf('%s — Omitted / Delayed (Pure Redistribution)', b_title);
            end

            ax_curr = nexttile; hold(ax_curr, 'on');
            set(ax_curr, 'FontSize', 20, 'FontWeight', 'bold', 'LineWidth', 1.5, 'TickDir', 'out', 'Color', 'w');

            h_base_4c = yline(ax_curr, 0, 'k--', 'LineWidth', 2.0, 'DisplayName', 'Cued Baseline (0)');
            for k_div = 1:(n_dirs_plot - 1)
                xline(ax_curr, k_div + 0.5, ':', 'Color', [0.82 0.82 0.82], 'LineWidth', 1.2, 'HandleVisibility', 'off');
            end

            h_lgd_4c = gobjects(1, length(cond_group));

            if has_band_data
                for i = 1:length(cond_group)
                    c_key = cond_group{i};
                    c_idx = find(strcmp(cfg.all_conds, c_key), 1);
                    if isempty(c_idx), continue; end
                    col_c = cond_colors(c_key);

                    p_dirs  = ones(1, n_dirs_plot);
                    y_top_k = zeros(1, n_dirs_plot);

                    for k = 1:n_dirs_plot
                        d_pos = find(b_dirs == k, 1);
                        if isempty(d_pos), continue; end

                        x_pos = k + dx_offset_4c(i);
                        pts   = squeeze(s_data(c_idx, d_pos, :));
                        pts   = pts(isfinite(pts));
                        if isempty(pts), continue; end

                        m_val  = mean(pts, 'omitnan');
                        se_val = std(pts, 0, 'omitnan') / sqrt(length(pts));
                        y_top_k(k) = max(pts);

                        % 1. Symmetric Violin Envelope
                        if length(pts) > 2 && std(pts) > 1e-4
                            [f_dens, y_eval_v] = ksdensity(pts);
                            v_ceil_clip = global_4c_ymax - 0.14 * y_span;
                            valid_v  = (y_eval_v >= global_4c_ymin + 0.02 * y_span) & (y_eval_v <= v_ceil_clip);
                            f_dens   = f_dens(valid_v);
                            y_eval_v = y_eval_v(valid_v);

                            if ~isempty(f_dens) && max(f_dens) > 0
                                f_norm = (f_dens / max(f_dens)) * violin_hw_4c;
                                h_patch = fill(ax_curr, [x_pos - f_norm, fliplr(x_pos + f_norm)], ...
                                    [y_eval_v, fliplr(y_eval_v)], col_c, ...
                                    'FaceAlpha', 0.28, 'EdgeColor', col_c, 'LineWidth', 1.4, ...
                                    'DisplayName', clean_name(c_key));
                                vis_env = y_eval_v(f_norm > 0.05 * violin_hw_4c);
                                if ~isempty(vis_env)
                                    y_top_k(k) = max(y_top_k(k), max(vis_env));
                                end
                                if k == 1
                                    h_lgd_4c(i) = h_patch;
                                else
                                    h_patch.HandleVisibility = 'off';
                                end
                            end
                        end

                        % 2. Overlaid Individual Subject Dots
                        rng(800 * r_idx + 100 * col_idx + 10 * k + i);
                        x_jit = x_pos + (rand(size(pts)) - 0.5) * (violin_hw_4c * 0.80);
                        h_sc = scatter(ax_curr, x_jit, pts, 38, col_c, 'filled', ...
                            'MarkerFaceAlpha', 0.80, 'MarkerEdgeColor', 'k', 'LineWidth', 0.5, ...
                            'DisplayName', clean_name(c_key));
                        if k == 1 && ~isgraphics(h_lgd_4c(i))
                            h_lgd_4c(i) = h_sc;
                        else
                            h_sc.HandleVisibility = 'off';
                        end

                        % 3. Mean Bar & SEM Error Bar
                        plot(ax_curr, [x_pos - violin_hw_4c*0.75, x_pos + violin_hw_4c*0.75], ...
                            [m_val, m_val], 'k-', 'LineWidth', 2.8, 'HandleVisibility', 'off');
                        errorbar(ax_curr, x_pos, m_val, se_val, 'k', ...
                            'LineStyle', 'none', 'LineWidth', 1.8, 'CapSize', 4, 'HandleVisibility', 'off');

                        % 4. Two-Tailed Wilcoxon Signed-Rank Test vs. 0
                        if length(pts) > 1
                            p_dirs(k) = signrank(pts, 0, 'tail', 'both');
                        end
                    end

                    q_dirs = local_bh_fdr(p_dirs);

                    % 5. Top Brackets & Stars
                    for k = 1:n_dirs_plot
                        stat_val = p_dirs(k);
                        if use_fdr_stars, stat_val = q_dirs(k); end
                        if stat_val < 0.05
                            x_pos = k + dx_offset_4c(i);
                            star  = '*';
                            if stat_val < 0.01,  star = '**';  end
                            if stat_val < 0.001, star = '***'; end

                            by_base  = min(y_top_k(k) + 0.04 * y_span, global_4c_ymax - 0.11 * y_span);
                            by_tick  = by_base - 0.025 * y_span;
                            bx_left  = x_pos - violin_hw_4c * 0.95;
                            bx_right = x_pos + violin_hw_4c * 0.95;

                            plot(ax_curr, [bx_left, bx_left, bx_right, bx_right], ...
                                [by_tick, by_base, by_base, by_tick], ...
                                'k-', 'LineWidth', 2.5, 'HandleVisibility', 'off');
                            text(ax_curr, x_pos, by_base + 0.005 * y_span, star, ...
                                'FontSize', 26, 'FontWeight', 'bold', ...
                                'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Color', 'k');
                        end
                    end
                end
            end

            grid(ax_curr, 'on'); box(ax_curr, 'off');
            xlim(ax_curr, [0.4, n_dirs_plot + 0.6]); xticks(ax_curr, 1:n_dirs_plot);
            ylim(ax_curr, [global_4c_ymin, global_4c_ymax]);
            h_ttl = title(ax_curr, panel_label, 'FontSize', 18, 'FontWeight', 'bold');
            h_ttl.Clipping = 'off';

            if col_idx == 1
                ylabel(ax_curr, 'log(s_i / s_{Cued})', 'FontSize', 22, 'FontWeight', 'bold');
            end
            if r_idx == 1
                valid_h = [h_lgd_4c(isgraphics(h_lgd_4c)), h_base_4c];
                legend(ax_curr, valid_h, 'Location', 'southwest', 'Box', 'on', 'FontSize', 14);
            end
            if r_idx < 3
                xticklabels(ax_curr, {});
            else
                xticklabels(ax_curr, arrayfun(@(d) sprintf('\\xi_%d', d), 1:n_dirs_plot, 'UniformOutput', false));
                xlabel(ax_curr, 'Spatial Direction', 'FontSize', 22, 'FontWeight', 'bold');
            end
        end
    end

    set(fig4C, 'Color', 'w', 'InvertHardcopy', 'off');
    drawnow;
    save_file_4c = fullfile(output_path, sprintf('Figure_4C_PureRedistribution_LogS_%s', fig_tags{g}));
    try
        exportgraphics(fig4C, [save_file_4c, '.png'], 'Resolution', 600, 'BackgroundColor', 'white');
        saveas(fig4C, [save_file_4c, '.svg']);
        fprintf('  -> Successfully saved Figure 4C Pure Redistribution Plot: %s\n', [save_file_4c, '.png']);
    catch
        saveas(fig4C, [save_file_4c, '.png']);
    end
    close(fig4C);
end

% --- 3. PRINT & EXPORT PURE REDISTRIBUTION SUMMARY TABLE ---
fprintf('\n========================================================================================================================================\n');
fprintf(' PURE SPATIAL REDISTRIBUTION log(s_i / s_Cued) +/- SEM ACROSS XI_1..XI_3 (TWO-TAILED WILCOXON + BH-FDR)\n');
fprintf('========================================================================================================================================\n');

supp_conds = {'P2_500', 'P3_500', 'P2_2000', 'P3_missing'};
st_band = {}; st_cond = {}; st_dirs = cell(0, n_dirs_plot);

for b_idx = 1:length(bands_4c)
    b_name  = bands_4c{b_idx};
    b_title = band_titles_4c{b_idx};
    if ~isfield(aggregate_log_s, b_name), continue; end

    s_mat  = aggregate_log_s.(b_name).cohort(1).subj_data;
    b_dirs = local_get_band_dirs(conserved_by_bd, b_name, size(s_mat, 2));

    for c_i = 1:length(supp_conds)
        c_key = supp_conds{c_i};
        c_idx = find(strcmp(cfg.all_conds, c_key), 1);
        if isempty(c_idx), continue; end

        means_k = nan(1, n_dirs_plot);
        sems_k  = nan(1, n_dirs_plot);
        p_dirs  = ones(1, n_dirs_plot);

        for k = 1:n_dirs_plot
            d_pos = find(b_dirs == k, 1);
            if isempty(d_pos), continue; end
            d_vec = squeeze(s_mat(c_idx, d_pos, :));
            d_vec = d_vec(isfinite(d_vec));
            if isempty(d_vec), continue; end
            means_k(k) = mean(d_vec, 'omitnan');
            sems_k(k)  = std(d_vec, 0, 'omitnan') / sqrt(length(d_vec));
            if length(d_vec) > 1
                p_dirs(k) = signrank(d_vec, 0, 'tail', 'both');
            end
        end
        q_dirs = local_bh_fdr(p_dirs);

        st_band{end+1, 1} = b_title; %#ok<AGROW>
        st_cond{end+1, 1} = clean_name(c_key); %#ok<AGROW>
        row_idx = length(st_band);

        row_str = sprintf('%-16s | %-12s', b_title, clean_name(c_key));
        for k = 1:n_dirs_plot
            ps = ''; if p_dirs(k) < 0.001, ps = '***'; elseif p_dirs(k) < 0.01, ps = '**'; elseif p_dirs(k) < 0.05, ps = '*'; end
            qs = ''; if q_dirs(k) < 0.001, qs = '***'; elseif q_dirs(k) < 0.01, qs = '**'; elseif q_dirs(k) < 0.05, qs = '*'; end
            cell_str = sprintf('%+.3f +/- %.3f (p=%.3f%s, q=%.3f%s)', ...
                means_k(k), sems_k(k), p_dirs(k), ps, q_dirs(k), qs);
            st_dirs{row_idx, k} = cell_str; %#ok<AGROW>
            row_str = [row_str, sprintf(' | %-36s', cell_str)]; %#ok<AGROW>
        end
        fprintf('%s\n', row_str);
    end
    fprintf('%s\n', repmat('-', 1, 32 + 39 * n_dirs_plot));
end

tbl_logS = table(st_band, st_cond, st_dirs(:, 1), st_dirs(:, 2), st_dirs(:, 3), ...
    'VariableNames', {'Band', 'Condition', 'Xi_1_Anterior_Posterior', 'Xi_2_Centroparietal', 'Xi_3_Lateralized_Dipole'});
csv_out = fullfile(output_path, 'Supplemental_Table_PureRedistribution_LogS_3D.csv');
writetable(tbl_logS, csv_out);
fprintf('  -> Saved Pure Redistribution Table to: %s\n', csv_out);
end

function b_dirs = local_get_band_dirs(conserved_by_bd, b_name, n_cols)
if isfield(conserved_by_bd, b_name) && ~isempty(conserved_by_bd.(b_name))
    b_dirs = conserved_by_bd.(b_name);
else
    b_dirs = 1:n_cols;
end
end

function q_vec = local_bh_fdr(p_vec)
m = length(p_vec);
[p_sort, sort_idx] = sort(p_vec(:));
q_sort = p_sort .* (m ./ (1:m)');
for k_d = (m - 1):-1:1
    q_sort(k_d) = min(q_sort(k_d), q_sort(k_d + 1));
end
q_vec = ones(size(p_vec));
q_vec(sort_idx) = min(1, q_sort);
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
    error('Could not find %s. Run condition_subspace_cov_v2_4.m first.', mat_path);
end
fprintf('Loading saved figure workspace from: %s\n', mat_path);
S = load(mat_path, 'fig_data');
fig_data = S.fig_data;
end