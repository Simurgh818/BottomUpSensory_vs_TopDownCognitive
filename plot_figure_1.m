function plot_figure_1(fig_data)
% PLOT_FIGURE_1 Generates Manuscript Figures 1A, 1B, 1C (Stacked ERPs), and 1C/1D (Spectral Topos).
%   Can be called from condition_subspace_cov.m with fig_data, or run standalone:
%     plot_figure_1()
%     plot_figure_1('path/to/manuscript_figure_data.mat')

if nargin < 1, fig_data = []; end
fig_data = local_resolve_fig_data(fig_data);

style       = get_plot_style();
clean_name  = style.clean_name;
cond_colors = style.cond_colors;

cfg                  = fig_data.cfg;
output_path          = fig_data.output_path;
time_s               = fig_data.time_s;
chan_c3              = fig_data.chan_c3;
EEG                  = struct('chanlocs', fig_data.chanlocs);
valid_retained_subjs = fig_data.valid_retained_subjs;
data_all_conds       = fig_data.data_all_conds;

%% =========================================================================
%% FIGURE 1A: EXPERIMENTAL PARADIGM (0–3.5 s)
%% =========================================================================
fprintf('\nGenerating Figure 1A (Updated Naming & Uncolored Stimulus Indicators)...\n');

fig1A = figure('Position', [80, 80, 2200, 1150], 'Color', 'w', ...
    'Name', 'Figure 1A: Experimental Paradigm', 'Visible', 'off');

% Widened left margin (x = 0.280) to fit descriptive condition names cleanly
ax = axes('Parent', fig1A, 'Position', [0.280, 0.18, 0.52, 0.64]);
hold(ax, 'on');
set(ax, 'FontSize', 24, 'FontName', 'Arial', 'LineWidth', 2.0, ...
    'TickDir', 'out', 'Box', 'off');

t_min = 0; t_max = 3.5;
y_min = 0.3; y_max = 7.8;
xlim(ax, [t_min, t_max]); ylim(ax, [y_min, y_max]);
xticks(ax, 0:0.5:3.5);
xticklabels(ax, {'0', '0.5', '1.0', '1.5', '2.0', '2.5', '3.0', '3.5'});
xlabel(ax, 'Time (s)', 'FontSize', 28, 'FontWeight', 'bold');
yticks(ax, []);

ax_pos = ax.Position;
x_to_fig = @(x) ax_pos(1) + (x - t_min)/(t_max - t_min) * ax_pos(3);
y_to_fig = @(y) ax_pos(2) + (y - y_min)/(y_max - y_min) * ax_pos(4);

window_edges   = [0, 0.5, 1.0, 1.5, 2.5, 3.5];
window_centers = (window_edges(1:end-1) + window_edges(2:end)) / 2;

for x = window_edges
    line(ax, [x, x], [0.8, 7.2], 'Color', [0.80, 0.80, 0.80], ...
        'LineStyle', '--', 'LineWidth', 1.6, 'HandleVisibility', 'off');
end

window_labels = {sprintf('Baseline\nWindow'), sprintf('Auditory\nWindow'), ...
    sprintf('Tactile\nWindow'), sprintf('Interstimulus\nInterval'), sprintf('Late Tactile\nWindow')};

y_levels = 7:-1:1;
for r = 1:7
    line(ax, [t_min, t_max], [y_levels(r), y_levels(r)], ...
        'Color', [0.60, 0.60, 0.60], 'LineStyle', '-', ...
        'LineWidth', 2.0, 'HandleVisibility', 'off');
end

% Neutral black/charcoal for all stimulus indicators (no color coding on markers)
ind_col = [0.15, 0.15, 0.15];

draw_auditory = @(x, y) plot(ax, [x, x], [y, y + 0.55], ...
    'Color', ind_col, 'LineWidth', 4.0, 'Marker', '^', ...
    'MarkerSize', 13, 'MarkerFaceColor', ind_col, ...
    'MarkerIndices', 2, 'HandleVisibility', 'off');

draw_tactile = @(x, y) plot(ax, [x, x], [y, y + 0.55], ...
    'Color', ind_col, 'LineWidth', 4.0, 'Marker', 'o', ...
    'MarkerSize', 14, 'MarkerFaceColor', ind_col, ...
    'MarkerIndices', 2, 'HandleVisibility', 'off');

% Stimulus markers for 7 rows: BLA, BLT, P1, P2-500, P2-2000, P3-500, P3-null
draw_auditory(0.5, y_levels(1));                                  % BLA
draw_tactile(1.0,  y_levels(2));                                  % BLT
draw_auditory(0.5, y_levels(3)); draw_tactile(1.0, y_levels(3));  % P1
draw_auditory(0.5, y_levels(4)); draw_tactile(1.0, y_levels(4));  % P2-500
draw_auditory(0.5, y_levels(5)); draw_tactile(2.5, y_levels(5));  % P2-2000
draw_auditory(0.5, y_levels(6)); draw_tactile(1.0, y_levels(6));  % P3-500
draw_auditory(0.5, y_levels(7));                                  % P3-null

% Overlay text axes
ax_txt = axes('Parent', fig1A, 'Position', [0, 0, 1, 1], ...
    'Visible', 'off', 'XLim', [0, 1], 'YLim', [0, 1]);
hold(ax_txt, 'on');

for w = 1:5
    text(ax_txt, x_to_fig(window_centers(w)), 0.855, window_labels{w}, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
        'FontSize', 24, 'FontWeight', 'bold', 'FontName', 'Arial', 'Color', 'k');
end

% Condition labels without parenthetical codes (BLA, BLT, P1, P2, P3 removed)
text(ax_txt, 0.135, y_to_fig(7), 'Baseline Auditory', ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
    'FontSize', 22, 'FontWeight', 'bold', 'Color', 'k');

text(ax_txt, 0.135, y_to_fig(6), 'Baseline Tactile', ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
    'FontSize', 22, 'FontWeight', 'bold', 'Color', 'k');

text(ax_txt, 0.135, y_to_fig(5), sprintf('Constant Interstimulus\nInterval'), ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
    'FontSize', 22, 'FontWeight', 'bold', 'Color', cond_colors('P1'));

% P2 group: Unpredictable Interstimulus Interval
text(ax_txt, 0.095, mean(y_to_fig([4, 3])), sprintf('Unpredictable\nInterstimulus\nInterval'), ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
    'FontSize', 21, 'FontWeight', 'bold', 'Color', 'k');

text(ax_txt, 0.178, mean(y_to_fig([4, 3])), '}', ...
    'FontSize', 48, 'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'middle', 'Color', [0.3, 0.3, 0.3], 'Interpreter', 'none');

text(ax_txt, 0.268, y_to_fig(4), 'Unpred. 500', ...
    'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle', ...
    'FontSize', 22, 'FontWeight', 'bold', 'Color', cond_colors('P2_500'));

text(ax_txt, 0.268, y_to_fig(3), 'Unpred. 2000', ...
    'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle', ...
    'FontSize', 22, 'FontWeight', 'bold', 'Color', cond_colors('P2_2000'));

% P3 group: Random Stimulus presence
text(ax_txt, 0.095, mean(y_to_fig([2, 1])), sprintf('Random Stimulus\npresence'), ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
    'FontSize', 21, 'FontWeight', 'bold', 'Color', 'k');

text(ax_txt, 0.178, mean(y_to_fig([2, 1])), '}', ...
    'FontSize', 48, 'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'middle', 'Color', [0.3, 0.3, 0.3], 'Interpreter', 'none');

text(ax_txt, 0.268, y_to_fig(2), 'Rand. 500', ...
    'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle', ...
    'FontSize', 22, 'FontWeight', 'bold', 'Color', cond_colors('P3_500'));

text(ax_txt, 0.268, y_to_fig(1), 'Rand. Null', ...
    'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle', ...
    'FontSize', 22, 'FontWeight', 'bold', 'Color', cond_colors('P3_missing'));

% Uncolored Legend Box
rectangle(ax_txt, 'Position', [0.815, 0.40, 0.150, 0.20], ...
    'EdgeColor', [0.55, 0.55, 0.55], 'FaceColor', 'white', 'LineWidth', 1.5);

plot(ax_txt, [0.830, 0.830], [0.53, 0.56], 'Color', ind_col, 'LineWidth', 3.5, ...
    'Marker', '^', 'MarkerSize', 11, 'MarkerFaceColor', ind_col, 'MarkerIndices', 2);
text(ax_txt, 0.845, 0.545, 'Auditory input', 'FontSize', 22, 'FontWeight', 'bold', 'Color', 'k');

plot(ax_txt, [0.830, 0.830], [0.44, 0.47], 'Color', ind_col, 'LineWidth', 3.5, ...
    'Marker', 'o', 'MarkerSize', 12, 'MarkerFaceColor', ind_col, 'MarkerIndices', 2);
text(ax_txt, 0.845, 0.455, 'Tactile input', 'FontSize', 22, 'FontWeight', 'bold', 'Color', 'k');

fig1A_png = fullfile(output_path, 'Figure_1A_Experimental_Design_600ppi.png');
fig1A_svg = fullfile(output_path, 'Figure_1A_Experimental_Design.svg');
exportgraphics(fig1A, fig1A_png, 'Resolution', 600, 'BackgroundColor', 'white');
saveas(fig1A, fig1A_svg);
close(fig1A);



%% =========================================================================
%% FIGURE 1B: CHANNEL C3 ERP DYNAMICS + THREE-ROW TOPOPLOTS + PARULA COLORBAR
%% =========================================================================
fprintf('\nGenerating Figure 1B (Halved Subplot Gap, 115 ms Topo Gap, Centered Colorbar)...\n');
orig_warn_1B = warning('off', 'all');

time_win      = [-0.200, 1.000];
topo_times    = [0.150, 0.400, 0.900];
topo_half_win = 0.025;

subjs_plot   = valid_retained_subjs;
n_subjs_plot = length(subjs_plot);
time_mask    = (time_s >= time_win(1)) & (time_s <= time_win(2));
t_eval       = time_s(time_mask);
n_t          = length(t_eval);

cond_list = {'P1', 'P2_500', 'P3_500', 'P2_2000', 'P3_missing'};
erp_stats = struct();

for c_i = 1:length(cond_list)
    c_name      = cond_list{c_i};
    subj_traces = zeros(n_t, n_subjs_plot);
    subj_32ch   = zeros(cfg.num_ch, length(time_s), n_subjs_plot);
    for s_i = 1:n_subjs_plot
        s = subjs_plot(s_i);
        raw_mat = data_all_conds.Raw.(c_name){s};
        erp_s   = mean(raw_mat, 3, 'omitnan');
        subj_32ch(:, :, s_i) = erp_s;
        subj_traces(:, s_i)  = erp_s(chan_c3, time_mask)';
    end
    erp_stats.(c_name).subj_traces = subj_traces;
    erp_stats.(c_name).mean        = mean(subj_traces, 2, 'omitnan');
    erp_stats.(c_name).topo_32ch   = mean(subj_32ch, 3, 'omitnan');
end

% Extract 3-latency vectors for each condition
topo_vecs = struct();
for c_i = 1:length(cond_list)
    c_name  = cond_list{c_i};
    vec_mat = zeros(cfg.num_ch, length(topo_times));
    for k = 1:length(topo_times)
        idx_w = (time_s >= (topo_times(k) - topo_half_win)) & (time_s <= (topo_times(k) + topo_half_win));
        vec_mat(:, k) = mean(erp_stats.(c_name).topo_32ch(:, idx_w), 2, 'omitnan');
    end
    topo_vecs.(c_name) = vec_mat;
end

all_topo_vals = [topo_vecs.P1(:); topo_vecs.P2_500(:); topo_vecs.P3_500(:); ...
    topo_vecs.P2_2000(:); topo_vecs.P3_missing(:)];
max_topo   = max(abs(all_topo_vals), [], 'omitnan');
c_lim_topo = [-max_topo, max_topo];

% Wilcoxon tests
pairs_A  = {'P2_500', 'P3_500'};
pairs_B  = {'P2_2000', 'P3_missing'};
p_vals_A = ones(2, n_t); p_vals_B = ones(2, n_t);

for p_i = 1:2
    for t_i = 1:n_t
        p_vals_A(p_i, t_i) = signrank(erp_stats.(pairs_A{p_i}).subj_traces(t_i, :), erp_stats.P1.subj_traces(t_i, :));
        p_vals_B(p_i, t_i) = signrank(erp_stats.(pairs_B{p_i}).subj_traces(t_i, :), erp_stats.P1.subj_traces(t_i, :));
    end
end
min_pts = max(1, round((20 / 1000) * cfg.fs));
sig_A = false(2, n_t); sig_B = false(2, n_t);
for p_i = 1:2
    sig_A(p_i, :) = filter_contiguous_runs(p_vals_A(p_i, :) < 0.05, min_pts);
    sig_B(p_i, :) = filter_contiguous_runs(p_vals_B(p_i, :) < 0.05, min_pts);
end

all_means = cell2mat(cellfun(@(c) erp_stats.(c).mean, cond_list, 'UniformOutput', false)');
ylim_shared = [min(all_means) - 0.22*range(all_means), max(all_means) + 0.12*range(all_means)];

fig1B = figure('Position', [50, 40, 1720, 960], 'Color', 'w', ...
    'Name', 'Figure 1B: Channel C3 ERP Dynamics');
colormap(fig1B, parula(256));

% Subplots with halved gap (gap = 0.525 - 0.455 = 0.070)
ax1_pos = [0.075, 0.08, 0.380, 0.40];
ax2_pos = [0.525, 0.08, 0.380, 0.40];

% Exact 0.115 vertical row gap: 0.770 -> 0.655 -> 0.540
topo_w = 0.062; topo_h = 0.105;
topo_row1_y = 0.770; % Cued
topo_row2_y = 0.655; % Unpred (0.770 - 0.115)
topo_row3_y = 0.540; % Rand   (0.655 - 0.115)
t_span = time_win(2) - time_win(1);

% ==================== SUBPLOT 1: STIMULUS DELIVERED ====================
ax1 = axes('Position', ax1_pos, 'Color', 'w'); hold(ax1, 'on');
set(ax1, 'FontSize', 20, 'FontName', 'Arial', 'LineWidth', 1.5, 'TickDir', 'out');
box(ax1, 'off');

% Background lines: HandleVisibility OFF
yline(ax1, 0, 'Color', [0.80 0.80 0.80], 'LineWidth', 1.2, 'HandleVisibility', 'off');
xline(ax1, 0, 'k--', 'LineWidth', 1.2, 'Alpha', 0.6, 'HandleVisibility', 'off');
for k = 1:3
    plot(ax1, [topo_times(k), topo_times(k)], ylim_shared, 'k:', 'LineWidth', 1.2, 'HandleVisibility', 'off');
end

% Condition lines (Solid)
h1A = plot(ax1, t_eval, erp_stats.P1.mean,     'Color', cond_colors('P1'),     'LineStyle', '-', 'LineWidth', 2.8, 'DisplayName', clean_name('P1'));
h2A = plot(ax1, t_eval, erp_stats.P2_500.mean, 'Color', cond_colors('P2_500'), 'LineStyle', '-', 'LineWidth', 2.8, 'DisplayName', clean_name('P2_500'));
h3A = plot(ax1, t_eval, erp_stats.P3_500.mean, 'Color', cond_colors('P3_500'), 'LineStyle', '-', 'LineWidth', 2.8, 'DisplayName', clean_name('P3_500'));

y_bar_base = ylim_shared(1) + 0.04 * range(ylim_shared);
y_bar_step = 0.045 * range(ylim_shared);
draw_sig_bars(ax1, t_eval, sig_A(1, :), y_bar_base + y_bar_step, cond_colors('P2_500'), 5.0);
draw_sig_bars(ax1, t_eval, sig_A(2, :), y_bar_base,              cond_colors('P3_500'), 5.0);

legend(ax1, [h1A, h2A, h3A], 'Location', 'northeast', 'Box', 'off', 'FontSize', 16);

xlim(ax1, time_win); ylim(ax1, ylim_shared);
xticks(ax1, -0.2:0.2:1.0);
xticklabels(ax1, {'-200', '0', '200', '400', '600', '800', '1000'});
xlabel(ax1, 'Time after expected stimulus (ms)', 'FontSize', 22, 'FontWeight', 'bold');
ylabel(ax1, 'EEG Amplitude at Channel C3 (\muV)', 'FontSize', 22, 'FontWeight', 'bold');

% ==================== SUBPLOT 2: STIMULUS OMITTED / DELAYED ====================
ax2 = axes('Position', ax2_pos, 'Color', 'w'); hold(ax2, 'on');
set(ax2, 'FontSize', 20, 'FontName', 'Arial', 'LineWidth', 1.5, 'TickDir', 'out');
box(ax2, 'off');

% Background lines: HandleVisibility OFF
yline(ax2, 0, 'Color', [0.80 0.80 0.80], 'LineWidth', 1.2, 'HandleVisibility', 'off');
xline(ax2, 0, 'k--', 'LineWidth', 1.2, 'Alpha', 0.6, 'HandleVisibility', 'off');
for k = 1:3
    plot(ax2, [topo_times(k), topo_times(k)], ylim_shared, 'k:', 'LineWidth', 1.2, 'HandleVisibility', 'off');
end

% Condition lines (Solid)
h1B = plot(ax2, t_eval, erp_stats.P1.mean,         'Color', cond_colors('P1'),         'LineStyle', '-', 'LineWidth', 2.8, 'DisplayName', clean_name('P1'));
h2B = plot(ax2, t_eval, erp_stats.P2_2000.mean,    'Color', cond_colors('P2_2000'),    'LineStyle', '-', 'LineWidth', 2.8, 'DisplayName', clean_name('P2_2000'));
h3B = plot(ax2, t_eval, erp_stats.P3_missing.mean, 'Color', cond_colors('P3_missing'), 'LineStyle', '-', 'LineWidth', 2.8, 'DisplayName', clean_name('P3_missing'));

draw_sig_bars(ax2, t_eval, sig_B(1, :), y_bar_base + y_bar_step, cond_colors('P2_2000'),    5.0);
draw_sig_bars(ax2, t_eval, sig_B(2, :), y_bar_base,              cond_colors('P3_missing'), 5.0);

legend(ax2, [h1B, h2B, h3B], 'Location', 'northeast', 'Box', 'off', 'FontSize', 16);

xlim(ax2, time_win); ylim(ax2, ylim_shared);
xticks(ax2, -0.2:0.2:1.0);
xticklabels(ax2, {'-200', '0', '200', '400', '600', '800', '1000'});
xlabel(ax2, 'Time after expected stimulus (ms)', 'FontSize', 22, 'FontWeight', 'bold');
% Removed redundant colliding ylabel on ax2 since ax1 labels C3 amplitude for both shared-scale panels
ylabel(ax2, '');


% ==================== 3 ROWS OF TOPOPLOTS ====================
% Panel 1 Topoplots (Delivered): Cued (Row 1), P2_500 (Row 2), P3_500 (Row 3)
for k = 1:3
    plot_single_topo(topo_vecs.P1(:, k),     EEG.chanlocs, c_lim_topo, ax1_pos(1) + ((topo_times(k)-time_win(1))/t_span)*ax1_pos(3)-topo_w/2, topo_row1_y, topo_w, topo_h, k, topo_times(k), 'Cued', 1);
    plot_single_topo(topo_vecs.P2_500(:, k), EEG.chanlocs, c_lim_topo, ax1_pos(1) + ((topo_times(k)-time_win(1))/t_span)*ax1_pos(3)-topo_w/2, topo_row2_y, topo_w, topo_h, k, topo_times(k), 'P2-500', 0);
    plot_single_topo(topo_vecs.P3_500(:, k), EEG.chanlocs, c_lim_topo, ax1_pos(1) + ((topo_times(k)-time_win(1))/t_span)*ax1_pos(3)-topo_w/2, topo_row3_y, topo_w, topo_h, k, topo_times(k), 'P3-500', 0);
end

% Panel 2 Topoplots (Omitted/Delayed): Cued (Row 1), P2_2000 (Row 2), P3_missing (Row 3)
for k = 1:3
    plot_single_topo(topo_vecs.P1(:, k),         EEG.chanlocs, c_lim_topo, ax2_pos(1) + ((topo_times(k)-time_win(1))/t_span)*ax2_pos(3)-topo_w/2, topo_row1_y, topo_w, topo_h, k, topo_times(k), 'Cued', 1);
    plot_single_topo(topo_vecs.P2_2000(:, k),    EEG.chanlocs, c_lim_topo, ax2_pos(1) + ((topo_times(k)-time_win(1))/t_span)*ax2_pos(3)-topo_w/2, topo_row2_y, topo_w, topo_h, k, topo_times(k), 'P2-2000', 0);
    plot_single_topo(topo_vecs.P3_missing(:, k), EEG.chanlocs, c_lim_topo, ax2_pos(1) + ((topo_times(k)-time_win(1))/t_span)*ax2_pos(3)-topo_w/2, topo_row3_y, topo_w, topo_h, k, topo_times(k), 'P3-null', 0);
end

% ==================== COLORBAR POSITIONED IN CENTER GAP ====================
% Placed in the center gap at x = 0.468 (width = 0.012) between the topoplot sets.
% Tick numbers render outward to the right in [0.485, 0.510].
cb_x = 0.485;
cb_w = 0.012;
cb_y = topo_row3_y + 0.005;
cb_h = (topo_row1_y + topo_h) - cb_y;

ax_cb = axes('Position', [cb_x, cb_y, cb_w, cb_h], 'Visible', 'off');
colormap(ax_cb, parula(256)); clim(ax_cb, c_lim_topo);
cb = colorbar(ax_cb, 'Position', [cb_x, cb_y, cb_w, cb_h]);

% Colorbar numbers and ticks strictly on the right side
cb.AxisLocation  = 'out';
cb.TickDirection = 'out';
cb.FontSize      = 15;
cb.Title.String  = '\muV';
cb.Title.FontSize = 17;
cb.Title.FontWeight = 'bold';

% Enforce Parula across all axes in fig1B
all_axes = findall(fig1B, 'type', 'axes');
for a = 1:length(all_axes), colormap(all_axes(a), parula(256)); end

% Override EEGLAB topoplot background
set(fig1B, 'Color', 'w', 'InvertHardcopy', 'off');

fig1B_png = fullfile(output_path, 'Figure_1B_Channel_C3_Dynamics_600ppi.png');
fig1B_svg = fullfile(output_path, 'Figure_1B_Channel_C3_Dynamics.svg');
exportgraphics(fig1B, fig1B_png, 'Resolution', 600, 'BackgroundColor', 'white');
saveas(fig1B, fig1B_svg);
close(fig1B);
warning(orig_warn_1B);


%% =========================================================================
%% FIGURE 1C: MULTI-CHANNEL STACKED ERPs (1x5 LAYOUT, [-0.6, 1.0 s] WINDOW)
%% =========================================================================
fprintf('\nGenerating Figure 1C: Multi-Channel Stacked ERPs ([-0.6, 1.0 s], Trial Average +/- 1 SD)...\n');

subj_to_plot = 1;

plot_chan_labels = {'AF3', 'F3', 'FZ', 'FC5', 'FC1', 'T7', 'C3', 'Cz', ...
    'C4', 'T8', 'TP7', 'CP3', 'CP1', 'P5', 'P1', 'O1', 'Oz', 'O2'};
n_plot_chans = length(plot_chan_labels);

time_win_sec = [-0.600, 1.000];

chan_indices = zeros(n_plot_chans, 1);
if exist('EEG', 'var') && isfield(EEG, 'chanlocs') && ~isempty(EEG.chanlocs)
    eeg_labels = upper({EEG.chanlocs.labels});
    for k = 1:n_plot_chans
        idx = find(strcmpi(eeg_labels, upper(plot_chan_labels{k})), 1);
        if ~isempty(idx)
            chan_indices(k) = idx;
        else
            chan_indices(k) = min(k, cfg.num_ch);
        end
    end
else
    chan_indices = 1:min(n_plot_chans, cfg.num_ch);
end

time_mask = (time_s >= time_win_sec(1)) & (time_s <= time_win_sec(2));
t_plot    = time_s(time_mask);

iLocalBase = (t_plot >= -0.600) & (t_plot <= -0.500);

c_P1      = [0.07, 0.35, 0.37];
c_P2_500  = [0.47, 0.12, 0.08];
c_P3_500  = [0.88, 0.57, 0.10];
c_P2_2000 = [0.90, 0.59, 0.51];
c_P3_null = [0.94, 0.75, 0.47];

all_conds_1c = {'P1', 'P2_500', 'P3_500', 'P2_2000', 'P3_missing'};
names_1c     = {'Cued', 'Unpred. 500', 'Rand. 500', 'Unpred. 2000', 'Rand. Null'};
colors_1c    = {cond_colors('P1'), cond_colors('P2_500'), cond_colors('P3_500'), ...
    cond_colors('P2_2000'), cond_colors('P3_missing')};

data_1c  = struct();
all_stds = [];
all_p2p  = [];

for col = 1:length(all_conds_1c)
    c_name = all_conds_1c{col};

    if isnumeric(subj_to_plot)
        raw_mat   = data_all_conds.Raw.(c_name){subj_to_plot};
        sub_chans = raw_mat(chan_indices, time_mask, :);
        m_stack   = mean(sub_chans, 3, 'omitnan');
        s_stack   = std(sub_chans, 0, 3, 'omitnan');
    else
        subjs_valid = valid_retained_subjs;
        subj_means  = zeros(n_plot_chans, length(t_plot), length(subjs_valid));
        for s_idx = 1:length(subjs_valid)
            s_num = subjs_valid(s_idx);
            raw_s = data_all_conds.Raw.(c_name){s_num};
            subj_means(:, :, s_idx) = mean(raw_s(chan_indices, time_mask, :), 3, 'omitnan');
        end
        m_stack = mean(subj_means, 3, 'omitnan');
        s_stack = std(subj_means, 0, 3, 'omitnan');
    end

    if any(iLocalBase)
        m_stack = m_stack - mean(m_stack(:, iLocalBase), 2, 'omitnan');
    end

    data_1c.(c_name).mean = m_stack;
    data_1c.(c_name).std  = s_stack;

    all_stds = [all_stds; s_stack(:)];
    all_p2p  = [all_p2p; max(m_stack, [], 2) - min(m_stack, [], 2)];
end

med_sd  = median(all_stds(~isnan(all_stds)));
p90_erp = prctile(all_p2p(~isnan(all_p2p)), 90);
if isempty(med_sd) || isnan(med_sd) || med_sd <= 0, med_sd = 8; end
if isempty(p90_erp) || isnan(p90_erp) || p90_erp <= 0, p90_erp = 8; end

chan_step = max(1.35 * med_sd, 1.40 * p90_erp);
y_offsets = (n_plot_chans:-1:1)' * chan_step;

fig1C = figure('Position', [50, 50, 2200, 1500], 'Color', 'w', ...
    'Name', 'Figure 1C: Multi-Channel Stacked ERPs');
t_layout = tiledlayout(1, 5, 'TileSpacing', 'compact', 'Padding', 'normal');

for col = 1:5
    c_name  = all_conds_1c{col};
    c_color = colors_1c{col};
    c_title = names_1c{col};

    ax = nexttile(col); hold on; set(gca, 'FontSize', 22, 'LineWidth', 1.5);
    box off;

    xline(-0.5, 'k--', 'LineWidth', 1.4, 'Alpha', 0.75, 'HandleVisibility', 'off');

    if ismember(c_name, {'P1', 'P2_500', 'P3_500'})
        xline(0.0, 'Color', [0.15 0.65 0.25], 'LineStyle', '--', 'LineWidth', 1.5, 'HandleVisibility', 'off');
    else
        xline(0.0, 'Color', [0.45 0.45 0.45], 'LineStyle', ':', 'LineWidth', 1.4, 'HandleVisibility', 'off');
    end

    m_mat = data_1c.(c_name).mean;
    s_mat = data_1c.(c_name).std;

    t_fill = [t_plot, fliplr(t_plot)];
    for ch = 1:n_plot_chans
        base_y = y_offsets(ch);
        y_m    = m_mat(ch, :) + base_y;
        y_s    = min(s_mat(ch, :), 1.15 * chan_step);

        fill(t_fill, [y_m + y_s, fliplr(y_m - y_s)], c_color, ...
            'FaceAlpha', 0.18, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    end
    for ch = 1:n_plot_chans
        base_y = y_offsets(ch);
        y_m    = m_mat(ch, :) + base_y;
        plot(t_plot, y_m, 'Color', c_color, 'LineWidth', 1.9);
    end

    xlim([-0.6, 1.0]);
    xticks([-0.5, 0, 0.5, 1.0]);
    ylim([0, (n_plot_chans + 1) * chan_step]);

    yticks(sort(y_offsets));
    if col == 1
        yticklabels(fliplr(plot_chan_labels));
        ylabel('Channels (stacked)', 'FontSize', 26, 'FontWeight', 'bold');
    else
        yticklabels({});
    end

    title(c_title, 'FontSize', 18, 'FontWeight', 'bold', 'Color', c_color);
    xlabel('Time (s)', 'FontSize', 18, 'FontWeight', 'bold');
    grid on; set(gca, 'XMinorGrid', 'off', 'YMinorGrid', 'off');
end

if isnumeric(subj_to_plot)
    % title(t_layout, sprintf('Subject %d: Multi-Channel ERP Dynamics (Trial Average \\pm 1 SD)', subj_to_plot), ...
    %     'FontSize', 28, 'FontWeight', 'bold');
    out_tag = sprintf('Subj%02d', subj_to_plot);
else
    % title(t_layout, 'Grand Average: Multi-Channel ERP Dynamics (Mean \\pm 1 SD across Subjects)', ...
    %     'FontSize', 28, 'FontWeight', 'bold');
    out_tag = 'GrandAvg';
end

% -------------------------------------------------------------------------
% 6. EXPORT 600 PPI PUBLICATION IMAGES (PNG + VECTOR SVG)exportgraphics(
% -------------------------------------------------------------------------
% Changed destination from screening_fig_dir to output_path
fig1C_out_png = fullfile(output_path, sprintf('Figure_1C_Stacked_Channels_%s_600ppi.png', out_tag));
fig1C_out_svg = fullfile(output_path, sprintf('Figure_1C_Stacked_Channels_%s.svg', out_tag));

try
    exportgraphics(fig1C, fig1C_out_png, 'Resolution', 600);
    saveas(fig1C, fig1C_out_svg);
    fprintf('  -> Saved Figure 1C High-Res PNG: %s\n', fig1C_out_png);
    fprintf('  -> Saved Figure 1C Vector SVG: %s\n', fig1C_out_svg);
catch
    print(fig1C, fig1C_out_png, '-dpng', '-r600');
end
close(fig1C);


%% =========================================================================
%% FIGURE 1C & 1D: COMBINED 4-ROW SPECTRAL TOPOPLOTS (clim [-1, 1], 2nd Y-AXIS EQUATIONS)
%% =========================================================================
fprintf('\nGenerating Combined Figure 1C & 1D: 4-Row Spectral Topoplots (clim [-1, 1])...\n');

% --- 1. DEFINE SLIDING WINDOWS & TIME CENTERS ---
step_fig2    = 0.20;
win_starts_2 = -0.200 : step_fig2 : (1.000 - step_fig2); % [-0.2, 0.0, 0.2, 0.4, 0.6, 0.8]
t_centers_2  = win_starts_2 + step_fig2 / 2;
n_win_2      = length(win_starts_2); % Exactly 6 windows

subjs_fig2   = valid_retained_subjs;
n_subjs_2    = length(subjs_fig2);

% --- 2. EXTRACT HILBERT POWER ACROSS BANDS IF NOT ALREADY IN WORKSPACE ---
if ~exist('pow_groups', 'var') || ~isfield(pow_groups, 'P1')
    conds_fig2 = {'P1', 'P3_missing', 'P2_2000'};
    pow_groups = struct();

    for c_i = 1:length(conds_fig2)
        c_name   = conds_fig2{c_i};
        pow_cell = cell(n_subjs_2, 3);

        for s_i = 1:n_subjs_2
            s = subjs_fig2(s_i);

            X_raw = data_all_conds.Raw.(c_name){s};
            X_a   = data_all_conds.Alpha.(c_name){s};
            X_b   = data_all_conds.Beta.(c_name){s};
            [nc, nt, ntr] = size(X_a);

            valid_tr  = find(~isnan(squeeze(X_a(1, 1, :))));
            P_raw_win = nan(nc, n_win_2, length(valid_tr));
            P_a_win   = nan(nc, n_win_2, length(valid_tr));
            P_b_win   = nan(nc, n_win_2, length(valid_tr));

            for tr_i = 1:length(valid_tr)
                tr = valid_tr(tr_i);

                env_raw_sq = abs(hilbert(double(X_raw(:, :, tr))')).^2;
                env_a_sq   = abs(hilbert(double(X_a(:, :, tr))')).^2;
                env_b_sq   = abs(hilbert(double(X_b(:, :, tr))')).^2;

                for w = 1:n_win_2
                    w_mask = (time_s >= win_starts_2(w)) & (time_s < win_starts_2(w) + step_fig2);
                    P_raw_win(:, w, tr_i) = mean(env_raw_sq(w_mask, :), 1, 'omitnan')';
                    P_a_win(:, w, tr_i)   = mean(env_a_sq(w_mask, :), 1, 'omitnan')';
                    P_b_win(:, w, tr_i)   = mean(env_b_sq(w_mask, :), 1, 'omitnan')';
                end
            end

            pow_cell{s_i, 1} = P_raw_win;
            pow_cell{s_i, 2} = P_a_win;
            pow_cell{s_i, 3} = P_b_win;
        end
        pow_groups.(c_name) = pow_cell;
    end
end

% --- 3. RENDER COMBINED FIGURE 1C & 1D ---
row_labels_1cd = {'Broadband', 'Alpha (8-12 Hz)', 'Beta (15-30 Hz)', 'Beta / Alpha'};
clim_1cd       = [-1.0, 1.0]; % Colorbar range [-1, 1]
n_rows_1cd     = 4;
n_cols_1cd     = n_win_2;

% Widened canvas to 2650 px to give generous room for the left equation, colorbar, and right equation
fig1CD  = figure('Position', [20, 50, 2650, 950], 'Color', 'w', 'Visible', 'off');
fid_cap = fopen(fullfile(output_path, 'Figure1CD_Significant_Channels_For_Caption.txt'), 'w');
fprintf(fid_cap, 'SIGNIFICANT CHANNELS (p < 0.05) FOR FIGURE 1C & 1D CAPTION:\n===========================================================\n');

% Adjusted x_start and panel_w so:
% Panel 1C spans [0.045 to 0.435], Equation 1C sits at x = 0.452, Colorbar sits at x = 0.490,
% Panel 1D spans [0.555 to 0.945], Equation 1D sits at x = 0.968.
comparisons_1cd = {
    'P3_missing', 'Rand. Null',   '(Cued - Rand. Null) / Cued',   0.045, 0.390; % Left Panel (1C)
    'P2_2000',    'Unpred. 2000', '(Cued - Unpred. 2000) / Cued', 0.555, 0.390  % Right Panel (1D)
    };

for panel_idx = 1:2
    comp_field  = comparisons_1cd{panel_idx, 1};
    comp_name   = comparisons_1cd{panel_idx, 2};
    x_start     = comparisons_1cd{panel_idx, 4};
    panel_w     = comparisons_1cd{panel_idx, 5};

    pow_ref  = pow_groups.P1;
    pow_test = pow_groups.(comp_field);

    fprintf(fid_cap, '\n--- Panel %s: Cued vs. %s ---\n', char('B' + panel_idx), comp_name);

    cell_w = panel_w / n_cols_1cd;
    cell_h = 0.78 / n_rows_1cd;

    for r = 1:n_rows_1cd
        for w = 1:n_cols_1cd
            subj_idx_mat = nan(cfg.num_ch, n_subjs_2);
            for s_i = 1:n_subjs_2
                if r <= 3
                    m_ref  = mean(pow_ref{s_i, r}(:, w, :), 3, 'omitnan');
                    m_test = mean(pow_test{s_i, r}(:, w, :), 3, 'omitnan');
                else
                    % Row 4: Beta / Alpha Ratio
                    m_ref  = mean(pow_ref{s_i, 3}(:, w, :), 3, 'omitnan') ./ (mean(pow_ref{s_i, 2}(:, w, :), 3, 'omitnan') + eps);
                    m_test = mean(pow_test{s_i, 3}(:, w, :), 3, 'omitnan') ./ (mean(pow_test{s_i, 2}(:, w, :), 3, 'omitnan') + eps);
                end
                subj_idx_mat(:, s_i) = (m_ref - m_test) ./ (abs(m_ref) + eps);
            end

            mean_topo = mean(subj_idx_mat, 2, 'omitnan');
            p_chans   = ones(cfg.num_ch, 1);
            for ch = 1:cfg.num_ch
                v_ch = subj_idx_mat(ch, :);
                if any(~isnan(v_ch))
                    p_chans(ch) = signrank(v_ch, 0);
                end
            end
            sig_ch = find(p_chans < 0.05);
            if ~isempty(sig_ch)
                ch_names = strjoin({EEG.chanlocs(sig_ch).labels}, ', ');
                fprintf(fid_cap, 'Row %d | %.1f to %.1fs: %s\n', r, win_starts_2(w), win_starts_2(w)+step_fig2, ch_names);
            end

            ax_pos = [x_start + (w-1)*cell_w, 0.88 - r*cell_h, cell_w*0.92, cell_h*0.88];
            ax_t = axes('Position', ax_pos, 'Color', 'w'); %#ok<LAXES>

            % Significant channels drawn as prominent black dots (marker size 22, linewidth 2)
            if ~isempty(sig_ch)
                topoplot(mean_topo, EEG.chanlocs, 'maplimits', clim_1cd, ...
                    'electrodes', 'on', 'emarker2', {sig_ch, '.', 'k', 22, 2}, ...
                    'style', 'map', 'shading', 'interp', 'colormap', parula(256));
                colormap(ax_t, parula(256)); clim(ax_t, clim_1cd);
            else
                topoplot(mean_topo, EEG.chanlocs, 'maplimits', clim_1cd, ...
                    'electrodes', 'on', 'style', 'map', 'shading', 'interp', ...
                    'colormap', parula(256));
                colormap(ax_t, parula(256)); clim(ax_t, clim_1cd);
            end
            colormap(ax_t, 'parula'); clim(ax_t, clim_1cd);

            % Row labels on far left of Panel 1C
            if panel_idx == 1 && w == 1 && ~isempty(row_labels_1cd{r})
                text(ax_t, -0.85, 0, row_labels_1cd{r}, 'Units', 'data', ...
                    'Rotation', 90, 'HorizontalAlignment', 'center', ...
                    'FontSize', 16, 'FontWeight', 'bold');
            end

            % Time labels along the bottom row
            if r == n_rows_1cd
                text(ax_t, 0, -0.72, sprintf('%.1f–%.1fs', win_starts_2(w), win_starts_2(w)+step_fig2), ...
                    'HorizontalAlignment', 'center', 'FontSize', 13, 'FontWeight', 'bold');
            end
        end
    end
end
fclose(fid_cap);

% --- ROTATED INDEX EQUATIONS ON SECOND Y-AXIS (USING OVERLAY AXES + TEXT) ---
ax_ov = axes('Position', [0, 0, 1, 1], 'Visible', 'off', 'XLim', [0, 1], 'YLim', [0, 1]);

% Left Panel (1C) 2nd Y-Axis Equation (placed cleanly between Panel 1C and Colorbar)
text(ax_ov, 0.452, 0.49, 'Normalized Index: (Cued - Rand. Null) / Cued', ...
    'Rotation', 90, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
    'FontSize', 17, 'FontWeight', 'bold', 'Color', 'k');

% Right Panel (1D) 2nd Y-Axis Equation (placed cleanly to the right of Panel 1D)
text(ax_ov, 0.968, 0.49, 'Normalized Index: (Cued - Unpred. 2000) / Cued', ...
    'Rotation', 90, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
    'FontSize', 17, 'FontWeight', 'bold', 'Color', 'k');

% --- SINGLE CENTRAL COLORBAR LOCKED TO [-1, 1] (MOVED RIGHT FOR BREATHING ROOM) ---
ax_cb_mid = axes('Position', [0.495, 0.20, 0.013, 0.58], 'Visible', 'off');
colormap(ax_cb_mid, 'parula'); clim(ax_cb_mid, clim_1cd);
cb_mid = colorbar(ax_cb_mid, 'Position', [0.50, 0.20, 0.013, 0.58]);
cb_mid.Limits = clim_1cd;
cb_mid.Ticks  = [-1.0, -0.5, 0, 0.5, 1.0];
cb_mid.FontSize = 15;
cb_mid.Label.String = 'Normalized Power Difference';
cb_mid.Label.FontSize = 17;
cb_mid.Label.FontWeight = 'bold';

% Enforce Parula figure-wide
colormap(fig1CD, parula(256));
all_axes_1cd = findall(fig1CD, 'type', 'axes');
for a = 1:length(all_axes_1cd), colormap(all_axes_1cd(a), parula(256)); end

% --- CRITICAL FIX: Override EEGLAB topoplot's blue background ---
set(fig1CD, 'Color', 'w', 'InvertHardcopy', 'off');

exportgraphics(fig1CD, fullfile(output_path, 'Figure_1CD_Combined_Spectral_Topos_600ppi.png'), ...
    'Resolution', 600, 'BackgroundColor', 'white');
saveas(fig1CD, fullfile(output_path, 'Figure_1CD_Combined_Spectral_Topos.svg'));
close(fig1CD);


end

%% =========================================================================
%% LOCAL HELPER FUNCTIONS FOR FIGURE 1
%% =========================================================================
function plot_single_topo(vec, locs, clim_val, x, y, w, h, k, t_val, c_key, is_top)
ax_t = axes('Position', [x, y, w, h]);
topoplot(vec, locs, 'maplimits', clim_val, 'numcontour', 3, 'electrodes', 'on', ...
    'style', 'map', 'shading', 'interp', 'colormap', parula(256));
colormap(ax_t, parula(256)); clim(ax_t, clim_val);
if is_top
    title(ax_t, sprintf('%d ms', round(t_val*1000)), 'FontSize', 14, 'FontWeight', 'bold');
end
if k == 1
    text(ax_t, -0.82, 0, strrep(c_key, '_', '-'), 'Rotation', 90, ...
        'HorizontalAlignment', 'center', 'FontSize', 14, 'FontWeight', 'bold');
end
end

function clean_mask = filter_contiguous_runs(sig_mask, min_pts)
clean_mask = false(size(sig_mask));
d          = diff([0, double(sig_mask(:)'), 0]);
run_starts = find(d == 1);
run_ends   = find(d == -1) - 1;
for r = 1:length(run_starts)
    if (run_ends(r) - run_starts(r) + 1) >= min_pts
        clean_mask(run_starts(r):run_ends(r)) = true;
    end
end
end

function draw_sig_bars(ax_h, t_vec, sig_mask, y_level, bar_col, lw)
d          = diff([0, double(sig_mask(:)'), 0]);
run_starts = find(d == 1);
run_ends   = find(d == -1) - 1;
for r = 1:length(run_starts)
    t1 = t_vec(run_starts(r));
    t2 = t_vec(run_ends(r));
    plot(ax_h, [t1, t2], [y_level, y_level], '-', ...
        'Color', bar_col, 'LineWidth', lw, 'HandleVisibility', 'off');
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
