function plot_figure_5(fig_data)
% PLOT_FIGURE_5 Generates Figure 5 (Single-Trial Alpha & Beta Power Gain +
% BH-FDR Geometry) and Figure 5 Companion Topoplots, with helper routines for
% individual subplot rendering. Can be called with `fig_data` from
% `condition_subspace_cov_v2_4.m` or run standalone from saved `.mat` files.

if nargin < 1 || isempty(fig_data)
    fig_data = local_load_fallback_fig_data();
end

cfg              = fig_data.cfg;
output_path      = fig_data.output_path;
valid_subjs      = fig_data.valid_retained_subjs;
chanlocs         = fig_data.chanlocs;
conserved_by_bd  = fig_data.conserved_dirs_by_band;

if isfield(fig_data, 'pow_results') && ~isempty(fig_data.pow_results)
    pow_results = fig_data.pow_results;
else
    pow_mat = fullfile(output_path, 'SingleTrialPower_25ms_Results.mat');
    if exist(pow_mat, 'file')
        S_pow = load(pow_mat, 'pow_results');
        pow_results = S_pow.pow_results;
    else
        error('plot_figure_5:MissingPowResults', ...
            'pow_results not found in fig_data or SingleTrialPower_25ms_Results.mat.');
    end
end

m_plot_5 = min(3, cfg.m);
[cond_colors, clean_name] = local_palette_and_names();

% --- 1. COMBINED FIGURE 5 (3x2: Row 1 = Panel A Gain, Rows 2-3 = Panel B Geometry) ---
fig5 = figure('Units', 'pixels', 'Position', [40, 20, 1950, 1750], ...
    'Name', 'Figure 5: Single-Trial Power Gain & Geometry', ...
    'Color', 'w', 'Visible', 'off', ...
    'PaperUnits', 'inches', 'PaperSize', [19.5, 17.5], ...
    'PaperPosition', [0, 0, 19.5, 17.5], 'PaperPositionMode', 'manual');
t5 = tiledlayout(3, 2, 'TileSpacing', 'loose', 'Padding', 'normal');

% Panel A (Row 1, Cols 1-2)
plot_fig5_panel_a_gain(t5, cfg, pow_results, cond_colors, clean_name, 1, 7.8);
plot_fig5_panel_a_gain(t5, cfg, pow_results, cond_colors, clean_name, 2, 7.8);

% Panel B (Rows 2-3, Cols 1-2)
all_lr_5 = [reshape(pow_results.AlphaPower.logr_subj(:, 1:m_plot_5, :), [], 1); ...
            reshape(pow_results.BetaPower.logr_subj(:,  1:m_plot_5, :), [], 1)];
all_lr_5 = all_lr_5(isfinite(all_lr_5));
if isempty(all_lr_5), all_lr_5 = [-1.0, 1.0]; end
ymin_5lr = min(-1.5, floor(min(all_lr_5) * 1.15 * 2) / 2);
ymax_5lr = max( 1.65, ceil(max(all_lr_5) * 1.35 * 2) / 2);

for b = 1:2
    for col_idx = 1:2
        plot_fig5_panel_b_geometry(t5, cfg, pow_results, b, col_idx, m_plot_5, ...
            ymin_5lr, ymax_5lr, cond_colors, clean_name);
    end
end

set(fig5, 'Color', 'w', 'InvertHardcopy', 'off');
save_fig5 = fullfile(output_path, 'Figure_5_SingleTrialPower_Gain_Geometry');
exportgraphics(fig5, [save_fig5, '_600ppi.png'], 'Resolution', 600, 'BackgroundColor', 'white');
exportgraphics(fig5, [save_fig5, '.svg'], 'ContentType', 'vector');
fprintf('  -> Successfully saved Figure 5: %s\n', [save_fig5, '_600ppi.png']);
close(fig5);

% --- 2. COMPANION TOPOPLOTS FOR ALPHA & BETA POWER MODES ---
plot_fig5_companion_topoplots(output_path, valid_subjs, chanlocs, pow_results, ...
    conserved_by_bd, m_plot_5);
end

function plot_fig5_panel_a_gain(parent_layout, cfg, pow_results, cond_colors, clean_name, col_idx, ymax_5g)
% Renders one column (Delivered = 1, Omitted/Delayed = 2) of Figure 5 Panel A (Global Gain G).
pow_bands     = {'AlphaPower', 'BetaPower'};
pow_tick_lbls = {'Alpha (8–12 Hz)', 'Beta (15–30 Hz)'};
idx_P1_5      = find(strcmp(cfg.all_conds, 'P1'));

if col_idx == 1
    conds_p  = [{'P1'}, cfg.group_A];
    ttl_gain = 'A. Global Gain (G) — Delivered';
else
    conds_p  = [{'P1'}, cfg.group_B];
    ttl_gain = 'Global Gain (G) — Omitted / Delayed';
end
nC = length(conds_p);

ax_g = nexttile(parent_layout); hold(ax_g, 'on');
set(ax_g, 'FontSize', 18, 'FontWeight', 'bold', 'LineWidth', 1.5, 'TickDir', 'out', 'Color', 'w');
xline(ax_g, 1.5, ':', 'Color', [0.82 0.82 0.82], 'LineWidth', 1.3, 'HandleVisibility', 'off');
h_ref_g = yline(ax_g, 1.0, 'k--', 'LineWidth', 2.0, 'DisplayName', 'Cued Baseline (1.0)');

gw      = min(0.75, nC / (nC + 1.5));
get_xg  = @(b, i) b - gw/2 + (2*i - 1) * gw / (2*nC);
vhw_g   = (gw / (2 * nC)) * 0.80;
h_lgd_g = gobjects(1, nC);

for b = 1:2
    G_mat = pow_results.(pow_bands{b}).G_subj;
    if isfield(pow_results.(pow_bands{b}), 'logG_subj')
        logG_mat = pow_results.(pow_bands{b}).logG_subj;
    else
        logG_mat = log(G_mat + eps);
    end
    Y_top = zeros(1, nC);

    for i = 1:nC
        c_key = conds_p{i};
        c_idx = find(strcmp(cfg.all_conds, c_key));
        col_c = cond_colors(c_key);
        xp    = get_xg(b, i);

        pts = G_mat(c_idx, :); pts = pts(isfinite(pts));
        if isempty(pts), continue; end
        Y_top(i) = max(pts);

        if length(pts) > 2 && std(pts) > 1e-4
            [fd, yv] = ksdensity(pts);
            ok = (yv >= 0) & (yv <= ymax_5g * 0.97);
            fd = fd(ok); yv = yv(ok);
            if ~isempty(fd) && max(fd) > 0
                fn = (fd / max(fd)) * vhw_g;
                hp = fill(ax_g, [xp - fn, fliplr(xp + fn)], [yv, fliplr(yv)], col_c, ...
                    'FaceAlpha', 0.28, 'EdgeColor', col_c, 'LineWidth', 1.4, ...
                    'DisplayName', clean_name(c_key));
                vis = yv(fn > 0.05 * vhw_g);
                if ~isempty(vis), Y_top(i) = max(Y_top(i), max(vis)); end
                if b == 1, h_lgd_g(i) = hp; else, hp.HandleVisibility = 'off'; end
            end
        end

        rng(900 * col_idx + 40 * b + i);
        xj = xp + (rand(size(pts)) - 0.5) * (vhw_g * 0.80);
        hs = scatter(ax_g, xj, pts, 38, col_c, 'filled', ...
            'MarkerFaceAlpha', 0.80, 'MarkerEdgeColor', 'k', 'LineWidth', 0.5, ...
            'DisplayName', clean_name(c_key));
        if b == 1 && ~isgraphics(h_lgd_g(i)), h_lgd_g(i) = hs; else, hs.HandleVisibility = 'off'; end

        mv = mean(pts); sev = std(pts) / sqrt(length(pts));
        plot(ax_g, [xp - vhw_g*0.75, xp + vhw_g*0.75], [mv, mv], 'k-', 'LineWidth', 2.6, 'HandleVisibility', 'off');
        errorbar(ax_g, xp, mv, sev, 'k', 'LineStyle', 'none', 'LineWidth', 1.8, 'CapSize', 4, 'HandleVisibility', 'off');
    end

    y_curr = min(max(Y_top) + ymax_5g * 0.04, ymax_5g * 0.86);
    for i = 2:nC
        c_idx = find(strcmp(cfg.all_conds, conds_p{i}));
        lg_vec = logG_mat(c_idx, :);
        lg_vec = lg_vec(isfinite(lg_vec));
        if length(lg_vec) < 2, continue; end
        p_val = signrank(lg_vec, 0, 'tail', 'both');
        if p_val < 0.05
            x1 = get_xg(b, 1); x2 = get_xg(b, i);
            hb = ymax_5g * 0.018;
            plot(ax_g, [x1, x1, x2, x2], [y_curr, y_curr + hb, y_curr + hb, y_curr], 'k-', 'LineWidth', 1.6, 'HandleVisibility', 'off');
            st = '*'; if p_val < 0.01, st = '**'; end; if p_val < 0.001, st = '***'; end
            text(ax_g, mean([x1, x2]), y_curr + hb * 1.15, st, 'FontSize', 22, 'FontWeight', 'bold', ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
            y_curr = y_curr + ymax_5g * 0.085;
        end
    end
end

xlim(ax_g, [0.45, 2.55]); ylim(ax_g, [0, ymax_5g]);
xticks(ax_g, 1:2); xticklabels(ax_g, pow_tick_lbls);
title(ax_g, ttl_gain, 'FontSize', 20, 'FontWeight', 'bold');
if col_idx == 1, ylabel(ax_g, 'Global Subspace Gain (G)', 'FontSize', 20, 'FontWeight', 'bold'); end
legend(ax_g, [h_lgd_g(isgraphics(h_lgd_g)), h_ref_g], 'Location', 'eastoutside', 'Box', 'on', 'FontSize', 14);
grid(ax_g, 'on'); box(ax_g, 'off');
end

function plot_fig5_panel_b_geometry(parent_layout, cfg, pow_results, b, col_idx, ...
    m_plot_5, ymin_5lr, ymax_5lr, cond_colors, clean_name)
% Renders one cell (band b in {1,2}, column col_idx in {1,2}) of Figure 5 Panel B
% (per-direction log(r_i) violins with BH-FDR stars).
pow_bands  = {'AlphaPower', 'BetaPower'};
pow_titles = {'Alpha Power (8–12 Hz)', 'Beta Power (15–30 Hz)'};
b_name     = pow_bands{b};
b_title    = pow_titles{b};
s_data     = pow_results.(b_name).logr_subj;

if col_idx == 1
    cond_grp = cfg.group_A;
    if b == 1
        ttl_geom = sprintf('B. %s — Delivered (FDR)', b_title);
    else
        ttl_geom = sprintf('%s — Delivered (FDR)', b_title);
    end
else
    cond_grp = cfg.group_B;
    ttl_geom = sprintf('%s — Omitted / Delayed (FDR)', b_title);
end

dx_5b  = [-0.18, +0.18];
vhw_5b = 0.14;

ax_lr = nexttile(parent_layout); hold(ax_lr, 'on');
set(ax_lr, 'FontSize', 18, 'FontWeight', 'bold', 'LineWidth', 1.5, 'TickDir', 'out', 'Color', 'w');
h_ref_lr = yline(ax_lr, 0, 'k--', 'LineWidth', 2.0, 'DisplayName', 'Cued Baseline (0)');
for kd = 1:(m_plot_5 - 1)
    xline(ax_lr, kd + 0.5, ':', 'Color', [0.82 0.82 0.82], 'LineWidth', 1.2, 'HandleVisibility', 'off');
end

h_lgd_lr = gobjects(1, length(cond_grp));
for i = 1:length(cond_grp)
    c_key = cond_grp{i};
    c_idx = find(strcmp(cfg.all_conds, c_key));
    col_c = cond_colors(c_key);

    p_dirs = ones(1, m_plot_5);
    y_top  = zeros(1, m_plot_5);

    for k = 1:m_plot_5
        xp  = k + dx_5b(i);
        pts = squeeze(s_data(c_idx, k, :));
        pts = pts(isfinite(pts));
        if isempty(pts), continue; end
        y_top(k) = max(pts);

        if length(pts) > 2 && std(pts) > 1e-4
            [fd, yv] = ksdensity(pts);
            ok = (yv >= ymin_5lr * 0.96) & (yv <= ymax_5lr * 0.78);
            fd = fd(ok); yv = yv(ok);
            if ~isempty(fd) && max(fd) > 0
                fn = (fd / max(fd)) * vhw_5b;
                hp = fill(ax_lr, [xp - fn, fliplr(xp + fn)], [yv, fliplr(yv)], col_c, ...
                    'FaceAlpha', 0.28, 'EdgeColor', col_c, 'LineWidth', 1.4, ...
                    'DisplayName', clean_name(c_key));
                vis = yv(fn > 0.05 * vhw_5b);
                if ~isempty(vis), y_top(k) = max(y_top(k), max(vis)); end
                if k == 1, h_lgd_lr(i) = hp; else, hp.HandleVisibility = 'off'; end
            end
        end

        rng(1100 * b + 100 * col_idx + 10 * k + i);
        xj = xp + (rand(size(pts)) - 0.5) * (vhw_5b * 0.80);
        hs = scatter(ax_lr, xj, pts, 38, col_c, 'filled', ...
            'MarkerFaceAlpha', 0.80, 'MarkerEdgeColor', 'k', 'LineWidth', 0.5, ...
            'DisplayName', clean_name(c_key));
        if k == 1 && ~isgraphics(h_lgd_lr(i)), h_lgd_lr(i) = hs; else, hs.HandleVisibility = 'off'; end

        mv = mean(pts); sev = std(pts) / sqrt(length(pts));
        plot(ax_lr, [xp - vhw_5b*0.75, xp + vhw_5b*0.75], [mv, mv], 'k-', 'LineWidth', 2.6, 'HandleVisibility', 'off');
        errorbar(ax_lr, xp, mv, sev, 'k', 'LineStyle', 'none', 'LineWidth', 1.8, 'CapSize', 4, 'HandleVisibility', 'off');

        if length(pts) > 1
            p_dirs(k) = signrank(pts, 0, 'tail', 'both');
        end
    end

    q_dirs = local_bh_fdr_vec(p_dirs);
    for k = 1:m_plot_5
        stat_v = q_dirs(k);
        if stat_v < 0.05
            xp = k + dx_5b(i);
            st = '*'; if stat_v < 0.01, st = '**'; end; if stat_v < 0.001, st = '***'; end
            by = min(max(y_top(k) + 0.12, ymax_5lr * 0.65), ymax_5lr * 0.84);
            bt = by - 0.08;
            plot(ax_lr, [xp - vhw_5b*0.95, xp - vhw_5b*0.95, xp + vhw_5b*0.95, xp + vhw_5b*0.95], ...
                [bt, by, by, bt], 'k-', 'LineWidth', 2.2, 'HandleVisibility', 'off');
            text(ax_lr, xp, by + 0.02, st, 'FontSize', 24, 'FontWeight', 'bold', ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Color', 'k');
        end
    end
end

xlim(ax_lr, [0.4, m_plot_5 + 0.6]); ylim(ax_lr, [ymin_5lr, ymax_5lr]);
xticks(ax_lr, 1:m_plot_5);
h_ttl = title(ax_lr, ttl_geom, 'FontSize', 19, 'FontWeight', 'bold');
h_ttl.Clipping = 'off';
if col_idx == 1, ylabel(ax_lr, 'log(r_i)', 'FontSize', 20, 'FontWeight', 'bold'); end
if b == 1
    xticklabels(ax_lr, {});
    legend(ax_lr, [h_lgd_lr(isgraphics(h_lgd_lr)), h_ref_lr], 'Location', 'eastoutside', 'Box', 'on', 'FontSize', 14);
else
    xticklabels(ax_lr, arrayfun(@(d) sprintf('\\xi_%d', d), 1:m_plot_5, 'UniformOutput', false));
    xlabel(ax_lr, 'Spatial Direction', 'FontSize', 20, 'FontWeight', 'bold');
end
grid(ax_lr, 'on'); box(ax_lr, 'off');
end

function plot_fig5_companion_topoplots(output_path, valid_subjs, chanlocs, pow_results, ...
    conserved_by_bd, m_plot_5)
% Renders the 2 x m_plot_5 scalp topography panel for Alpha & Beta single-trial power modes.
orig_warn_5t = warning('off', 'all');
pow_bands      = {'AlphaPower', 'BetaPower'};
evoked_equiv   = {'Alpha', 'Beta'};
pow_short_lbls = {sprintf('Alpha Power\n(8–12 Hz)'), sprintf('Beta Power\n(15–30 Hz)')};

fig5t_w = 360 * m_plot_5 + 260;
fig5t_h = 780;
fig5_topo = figure('Units', 'pixels', 'Position', [100, 100, fig5t_w, fig5t_h], ...
    'Name', 'Figure 5 Companion: Single-Trial Power Spatial Modes', 'Color', 'w', 'Visible', 'off', ...
    'PaperUnits', 'inches', 'PaperSize', [fig5t_w/100, fig5t_h/100], ...
    'PaperPosition', [0, 0, fig5t_w/100, fig5t_h/100], 'PaperPositionMode', 'manual');

clim_5t = [-0.4, 0.4];
left_5t = 0.11; right_5t = 0.14; top_5t = 0.10; bot_5t = 0.06;
gapx_5t = 0.03; gapy_5t = 0.12;
col_w_5t = (1 - left_5t - right_5t - (m_plot_5 - 1) * gapx_5t) / m_plot_5;
row_h_5t = (1 - top_5t  - bot_5t   - gapy_5t) / 2;

for b = 1:2
    b_name   = pow_bands{b};
    ev_name  = evoked_equiv{b};
    Xi_bar_p = pow_results.(b_name).Xi_bar;
    sim_p    = pow_results.(b_name).true_sim;
    pval_p   = pow_results.(b_name).p_vals;

    ev_file   = fullfile(output_path, 'group', ev_name, 'Universal_5D', 'subj_subj_similarity.mat');
    has_ev_xi = false;
    if exist(ev_file, 'file')
        ev_tmp = load(ev_file, 'Xi_aligned');
        if isfield(ev_tmp, 'Xi_aligned')
            Xi_ev_bar = mean(ev_tmp.Xi_aligned(:, :, valid_subjs), 3, 'omitnan');
            Xi_ev_bar = Xi_ev_bar ./ (vecnorm(Xi_ev_bar) + eps);
            has_ev_xi = true;
        end
    end

    y_pos = bot_5t + (2 - b) * (row_h_5t + gapy_5t);
    for k = 1:m_plot_5
        x_pos = left_5t + (k - 1) * (col_w_5t + gapx_5t);
        ax_t  = axes('Parent', fig5_topo, 'Position', [x_pos, y_pos, col_w_5t, row_h_5t], 'Color', 'w');

        xi_k = Xi_bar_p(:, k);
        topoplot(xi_k, chanlocs, 'maplimits', clim_5t, ...
            'electrodes', 'on', 'style', 'map', 'shading', 'interp', 'colormap', parula(256));
        colormap(ax_t, parula(256)); clim(ax_t, clim_5t);

        if has_ev_xi
            [max_ev_cos, best_ev_k] = max(abs(Xi_ev_bar(:, 1:m_plot_5)' * xi_k));
            ttl_str = sprintf('\\xi_%d  (sim=%.2f, p=%.3f)\nmax |cos| vs evoked \\xi_%d = %.2f', ...
                k, sim_p(k), pval_p(k), best_ev_k, max_ev_cos);
        else
            ttl_str = sprintf('\\xi_%d  (sim=%.2f, p=%.3f)', k, sim_p(k), pval_p(k));
        end
        title(ax_t, ttl_str, 'FontSize', 14, 'FontWeight', 'bold');

        if k == 1
            text(ax_t, -0.78, 0, pow_short_lbls{b}, 'Rotation', 90, ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
                'FontSize', 18, 'FontWeight', 'bold', 'Clipping', 'off');
        end
    end
end

x_cb5t = 1 - right_5t + 0.025;
ax_cb5 = axes('Parent', fig5_topo, 'Position', [x_cb5t, bot_5t + 0.04, 0.020, 1 - top_5t - bot_5t - 0.08], 'Visible', 'off');
colormap(ax_cb5, parula(256)); clim(ax_cb5, clim_5t);
cb5t = colorbar(ax_cb5, 'Position', [x_cb5t, bot_5t + 0.04, 0.020, 1 - top_5t - bot_5t - 0.08]);
cb5t.Limits           = clim_5t;
cb5t.Ticks            = -0.4 : 0.2 : 0.4;
cb5t.FontSize         = 15;
cb5t.Label.String     = 'Spatial Weight (a.u.)';
cb5t.Label.FontSize   = 18;
cb5t.Label.FontWeight = 'bold';

all_ax_5t = findall(fig5_topo, 'type', 'axes');
for a = 1:length(all_ax_5t), colormap(all_ax_5t(a), parula(256)); end
set(fig5_topo, 'Color', 'w', 'InvertHardcopy', 'off');
set(fig5_topo, 'PaperUnits', 'inches', 'PaperSize', [fig5t_w/100, fig5t_h/100], ...
    'PaperPosition', [0, 0, fig5t_w/100, fig5t_h/100], 'PaperPositionMode', 'manual');

save_fig5t = fullfile(output_path, 'Figure_5_SingleTrialPower_Topoplots');
exportgraphics(fig5_topo, [save_fig5t, '_600ppi.png'], 'Resolution', 600, 'BackgroundColor', 'white');
exportgraphics(fig5_topo, [save_fig5t, '.svg'], 'ContentType', 'vector');
fprintf('  -> Successfully saved Figure 5 Topoplots: %s\n', [save_fig5t, '_600ppi.png']);
close(fig5_topo);
warning(orig_warn_5t);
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

function q_vec = local_bh_fdr_vec(p_vec)
m = length(p_vec);
[p_sort, sort_idx] = sort(p_vec(:));
q_sort = p_sort .* (m ./ (1:m)');
for k_d = (m - 1):-1:1
    q_sort(k_d) = min(q_sort(k_d), q_sort(k_d + 1));
end
q_vec = ones(size(p_vec));
q_vec(sort_idx) = min(1, q_sort);
end

function fig_data = local_load_fallback_fig_data()
if exist('I:\', 'dir')
    base_out = 'C:\Users\sinad\OneDrive - Georgia Institute of Technology\Dr. Sederberg MaTRIX Lab\Research Paper\';
elseif exist('H:\', 'dir')
    base_out = 'C:\Users\sinad\OneDrive - Georgia Institute of Technology\Dr. Sederberg MaTRIX Lab\Research Paper\';
elseif exist('G:\', 'dir')
    base_out = 'C:\Users\sdabiri\OneDrive - Georgia Institute of Technology\Dr. Sederberg MaTRIX Lab\Research Paper\';
else
    error('plot_figure_5:NoData', 'Pass fig_data or run condition_subspace_cov_v2_4 first.');
end
out_p = fullfile(base_out, 'ch-ch_cov');
ws_f  = fullfile(out_p, 'manuscript_figure_data.mat');
if exist(ws_f, 'file')
    S = load(ws_f, 'fig_data');
    fig_data = S.fig_data;
else
    error('plot_figure_5:MissingWorkspace', 'Could not find %s.', ws_f);
end
end
