function plot_trial_effect(fig_data)
% PLOT_TRIAL_EFFECT Visualizes the Trial Effect (1st 10 Early vs. Last 10 Late
% clean trials projected onto the fixed Middle-10 spatial basis).
%   Panel A: log(G_late / G_early) across all 4 bands and 5 conditions (violins + two-tailed Wilcoxon vs 0)
%   Panel B: Broadband Raw Xi_1..Xi_3 Early (dashed) vs. Late (solid) stepped trajectories (100 ms / 50 ms step)

if nargin < 1 || isempty(fig_data)
    fig_data = local_load_te_fig_data();
end

cfg         = fig_data.cfg;
output_path = fig_data.output_path;
t_centers   = fig_data.t_centers;

if isfield(fig_data, 'trial_effect') && ~isempty(fig_data.trial_effect)
    te_res = fig_data.trial_effect;
else
    te_mat = fullfile(output_path, 'Trial_Effect_First10_vs_Last10.mat');
    if exist(te_mat, 'file')
        S_te = load(te_mat, 'trial_effect_results');
        te_res = S_te.trial_effect_results;
    else
        error('plot_trial_effect:MissingData', ...
            'trial_effect not found in fig_data or Trial_Effect_First10_vs_Last10.mat.');
    end
end

[cond_colors, clean_name] = local_palette_and_names();
plot_bands  = {'Raw', 'Alpha', 'Beta', 'BetaAlphaRatio'};
band_labels = {'Broadband', 'Alpha (8–12 Hz)', 'Beta (15–30 Hz)', 'Beta/Alpha Ratio'};
n_conds     = length(cfg.all_conds);

% =========================================================================
% PANEL A: log(V_late / V_early) ACROSS ALL 4 BANDS & 5 CONDITIONS
% =========================================================================
all_lg = [];
for b = 1:length(plot_bands)
    if isfield(te_res, plot_bands{b})
        all_lg = [all_lg; te_res.(plot_bands{b}).logG_le(:)]; %#ok<AGROW>
    end
end
all_lg = all_lg(isfinite(all_lg));
if isempty(all_lg), all_lg = [-1.5, 1.5]; end
ymin_a = min(-1.5, floor(min(all_lg) * 1.15 * 2) / 2);
ymax_a = max( 1.5, ceil(max(all_lg)  * 1.25 * 2) / 2);

figA = figure('Units', 'pixels', 'Position', [60, 60, 1950, 780], ...
    'Name', 'Trial Effect (1st 10 vs Last 10): Global Gain Shift', ...
    'Color', 'w', 'Visible', 'off', ...
    'PaperUnits', 'inches', 'PaperSize', [19.5, 7.8], ...
    'PaperPosition', [0, 0, 19.5, 7.8], 'PaperPositionMode', 'manual');
axA = axes('Parent', figA, 'Color', 'w'); hold(axA, 'on');
set(axA, 'FontSize', 20, 'FontWeight', 'bold', 'LineWidth', 1.5, 'TickDir', 'out', 'Color', 'w');

h_zero = yline(axA, 0, 'k--', 'LineWidth', 2.0, 'DisplayName', 'No Trial Effect (0)');
for b_div = 1:(length(plot_bands) - 1)
    xline(axA, b_div + 0.5, ':', 'Color', [0.80 0.80 0.80], 'LineWidth', 1.3, 'HandleVisibility', 'off');
end

gw     = 0.78;
get_xp = @(b, c) b - gw/2 + (2*c - 1) * gw / (2 * n_conds);
vhw    = (gw / (2 * n_conds)) * 0.82;
h_lgd  = gobjects(1, n_conds);

for b = 1:length(plot_bands)
    b_name = plot_bands{b};
    if ~isfield(te_res, b_name), continue; end
    lg_mat = te_res.(b_name).logG_le; % [5 x n_ret]

    for c = 1:n_conds
        c_key = cfg.all_conds{c};
        col_c = cond_colors(c_key);
        xp    = get_xp(b, c);
        pts   = lg_mat(c, :);
        pts   = pts(isfinite(pts));
        if isempty(pts), continue; end

        y_top = max(pts);
        if length(pts) > 2 && std(pts) > 1e-4
            [fd, yv] = ksdensity(pts);
            ok = (yv >= ymin_a * 0.96) & (yv <= ymax_a * 0.88);
            fd = fd(ok); yv = yv(ok);
            if ~isempty(fd) && max(fd) > 0
                fn = (fd / max(fd)) * vhw;
                hp = fill(axA, [xp - fn, fliplr(xp + fn)], [yv, fliplr(yv)], col_c, ...
                    'FaceAlpha', 0.28, 'EdgeColor', col_c, 'LineWidth', 1.4, ...
                    'DisplayName', clean_name(c_key));
                vis = yv(fn > 0.05 * vhw);
                if ~isempty(vis), y_top = max(y_top, max(vis)); end
                if b == 1, h_lgd(c) = hp; else, hp.HandleVisibility = 'off'; end
            end
        end

        rng(600 * b + 15 * c);
        xj = xp + (rand(size(pts)) - 0.5) * (vhw * 0.80);
        hs = scatter(axA, xj, pts, 38, col_c, 'filled', ...
            'MarkerFaceAlpha', 0.80, 'MarkerEdgeColor', 'k', 'LineWidth', 0.5, ...
            'DisplayName', clean_name(c_key));
        if b == 1 && ~isgraphics(h_lgd(c)), h_lgd(c) = hs; else, hs.HandleVisibility = 'off'; end

        mv  = mean(pts);
        sev = std(pts) / sqrt(length(pts));
        plot(axA, [xp - vhw*0.75, xp + vhw*0.75], [mv, mv], 'k-', 'LineWidth', 2.6, 'HandleVisibility', 'off');
        errorbar(axA, xp, mv, sev, 'k', 'LineStyle', 'none', 'LineWidth', 1.8, 'CapSize', 4, 'HandleVisibility', 'off');

        if length(pts) > 1
            p_val = signrank(pts, 0, 'tail', 'both');
            if p_val < 0.05
                st = '*'; if p_val < 0.01, st = '**'; end; if p_val < 0.001, st = '***'; end
                by = min(y_top + 0.10, ymax_a * 0.90);
                text(axA, xp, by, st, 'FontSize', 22, 'FontWeight', 'bold', ...
                    'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Color', 'k');
            end
        end
    end
end

xlim(axA, [0.4, length(plot_bands) + 0.6]);
ylim(axA, [ymin_a, ymax_a]);
xticks(axA, 1:length(plot_bands));
xticklabels(axA, band_labels);
ylabel(axA, 'log(V_{Last 10} / V_{First 10})', 'FontSize', 22, 'FontWeight', 'bold');
title(axA, 'Trial Effect Across Signal Tiers: Last 10 vs. First 10 Clean Trials (Middle-10 Basis)', ...
    'FontSize', 21, 'FontWeight', 'bold');
legend(axA, [h_lgd(isgraphics(h_lgd)), h_zero], 'Location', 'northoutside', ...
    'Orientation', 'horizontal', 'Box', 'off', 'FontSize', 15);
grid(axA, 'on'); box(axA, 'off');

set(figA, 'Color', 'w', 'InvertHardcopy', 'off');
save_te_a = fullfile(output_path, 'Figure_TrialEffect_LogGain_First10_vs_Last10');
exportgraphics(figA, [save_te_a, '_600ppi.png'], 'Resolution', 600, 'BackgroundColor', 'white');
exportgraphics(figA, [save_te_a, '.svg'], 'ContentType', 'vector');
fprintf('  -> Saved Trial Effect Gain Figure: %s\n', [save_te_a, '_600ppi.png']);
close(figA);

% =========================================================================
% PANEL B: BROADBAND RAW Xi_1..Xi_3 EARLY (DASHED) vs. LATE (SOLID)
% =========================================================================
if isfield(te_res, 'Raw')
    m_show = min(3, length(te_res.Raw.conserved_dirs));
    if m_show < 1, m_show = 1; end
    dirs_show = te_res.Raw.conserved_dirs(1:m_show);

    conds_del = {'P1', 'P2_500', 'P3_500'};
    t_mask    = (t_centers >= -0.1) & (t_centers <= 1.0);
    t_zoom    = t_centers(t_mask);

    figB = figure('Units', 'pixels', 'Position', [80, 40, 1750, 360 * m_show + 140], ...
        'Name', 'Trial Effect Trajectories: Early (1st 10) vs. Late (Last 10)', ...
        'Color', 'w', 'Visible', 'off', ...
        'PaperUnits', 'inches', 'PaperSize', [17.5, (360 * m_show + 140)/100], ...
        'PaperPosition', [0, 0, 17.5, (360 * m_show + 140)/100], 'PaperPositionMode', 'manual');
    tB = tiledlayout(m_show, 3, 'TileSpacing', 'compact', 'Padding', 'normal');

    for r_i = 1:m_show
        k = dirs_show(r_i);

        % --- Pre-compute shared y-axis ceiling across all 3 conditions for row k ---
        row_upper = 0;
        for c_i = 1:3
            c_idx = find(strcmp(cfg.all_conds, conds_del{c_i}), 1);
            tr_e  = squeeze(te_res.Raw.traj_early(c_idx, k, t_mask, :));
            tr_l  = squeeze(te_res.Raw.traj_late(c_idx,  k, t_mask, :));

            m_e  = mean(tr_e, 2, 'omitnan')'; se_e = std(tr_e, 0, 2, 'omitnan')' / sqrt(size(tr_e, 2));
            m_l  = mean(tr_l, 2, 'omitnan')'; se_l = std(tr_l, 0, 2, 'omitnan')' / sqrt(size(tr_l, 2));

            row_upper = max([row_upper, max(m_e + se_e, [], 'omitnan'), max(m_l + se_l, [], 'omitnan')]);
        end
        if ~isfinite(row_upper) || row_upper <= 0, row_upper = 10; end
        row_ylim = [0, row_upper * 1.08]; % 8% top headroom

        for c_i = 1:3
            c_key = conds_del{c_i};
            c_idx = find(strcmp(cfg.all_conds, c_key), 1);
            col_c = cond_colors(c_key);

            tr_e = squeeze(te_res.Raw.traj_early(c_idx, k, t_mask, :)); % [n_t x n_ret]
            tr_l = squeeze(te_res.Raw.traj_late(c_idx,  k, t_mask, :));

            m_e  = mean(tr_e, 2, 'omitnan')'; se_e = std(tr_e, 0, 2, 'omitnan')' / sqrt(size(tr_e, 2));
            m_l  = mean(tr_l, 2, 'omitnan')'; se_l = std(tr_l, 0, 2, 'omitnan')' / sqrt(size(tr_l, 2));

            ax = nexttile(tB); hold(ax, 'on');
            set(ax, 'FontSize', 16, 'FontWeight', 'bold', 'LineWidth', 1.4, 'TickDir', 'out', 'Color', 'w');
            xline(ax, 0, 'k--', 'LineWidth', 1.3, 'HandleVisibility', 'off');

            fill(ax, [t_zoom, fliplr(t_zoom)], max(0, [m_e + se_e, fliplr(m_e - se_e)]), ...
                col_c, 'FaceAlpha', 0.12, 'EdgeColor', 'none', 'HandleVisibility', 'off');
            fill(ax, [t_zoom, fliplr(t_zoom)], max(0, [m_l + se_l, fliplr(m_l - se_l)]), ...
                col_c, 'FaceAlpha', 0.25, 'EdgeColor', 'none', 'HandleVisibility', 'off');

            plot(ax, t_zoom, m_e, '--', 'Color', col_c, 'LineWidth', 2.2, 'DisplayName', 'First 10 (Early)');
            plot(ax, t_zoom, m_l, '-',  'Color', col_c, 'LineWidth', 2.8, 'DisplayName', 'Last 10 (Late)');

            xlim(ax, [-0.1, 1.0]);
            ylim(ax, row_ylim);
            xticks(ax, 0:0.2:1.0);

            if r_i == 1, title(ax, clean_name(c_key), 'FontSize', 18, 'FontWeight', 'bold'); end
            if c_i == 1
                ylabel(ax, sprintf('\\xi_%d Proj. Var', k), 'FontSize', 18, 'FontWeight', 'bold');
            else
                yticklabels(ax, {}); % Optional: remove redundant tick labels on cols 2-3
            end
            if r_i == m_show, xlabel(ax, 'Time (s)', 'FontSize', 18, 'FontWeight', 'bold'); end
            if r_i == 1 && c_i == 3, legend(ax, 'Location', 'northeast', 'Box', 'off', 'FontSize', 13); end
            grid(ax, 'on'); box(ax, 'off');
        end
    end

    title(tB, 'Broadband Raw Trajectories (100 ms Window, 50 ms Step): First 10 vs. Last 10 Trials', ...
        'FontSize', 20, 'FontWeight', 'bold');
    set(figB, 'Color', 'w', 'InvertHardcopy', 'off');
    save_te_b = fullfile(output_path, 'Figure_TrialEffect_Trajectories_First10_vs_Last10');
    exportgraphics(figB, [save_te_b, '_600ppi.png'], 'Resolution', 600, 'BackgroundColor', 'white');
    exportgraphics(figB, [save_te_b, '.svg'], 'ContentType', 'vector');
    fprintf('  -> Saved Trial Effect Trajectory Figure: %s\n', [save_te_b, '_600ppi.png']);
    close(figB);
end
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

function fig_data = local_load_te_fig_data()
if exist('I:\', 'dir')
    base_out = 'C:\Users\sinad\OneDrive - Georgia Institute of Technology\Dr. Sederberg MaTRIX Lab\Research Paper\';
elseif exist('H:\', 'dir')
    base_out = 'C:\Users\sinad\OneDrive - Georgia Institute of Technology\Dr. Sederberg MaTRIX Lab\Research Paper\';
elseif exist('G:\', 'dir')
    base_out = 'C:\Users\sdabiri\OneDrive - Georgia Institute of Technology\Dr. Sederberg MaTRIX Lab\Research Paper\';
else
    error('plot_trial_effect:NoData', 'Pass fig_data or run condition_subspace_cov_v2_6 first.');
end
ws_f = fullfile(base_out, 'ch-ch_cov', 'manuscript_figure_data.mat');
if exist(ws_f, 'file')
    S = load(ws_f, 'fig_data');
    fig_data = S.fig_data;
else
    error('plot_trial_effect:MissingWorkspace', 'Could not find %s.', ws_f);
end
end
