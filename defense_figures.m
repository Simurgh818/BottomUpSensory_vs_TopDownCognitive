%% =========================================================================
%% DEFENSE FIGURE 1C: AUDITORY WINDOW (t=0 AT AUDITORY CUE, SINGLE SUBJECT)
%% (LEFT: CHANNEL T7 | RIGHT: 18 STACKED CHANNELS | TRIAL AVG +/- 1 SD)
%% =========================================================================
fprintf('\nGenerating Defense Figure 1C: Auditory Window (T7 + Stacked Channels, Single Subject)...\n');

subj_to_plot = 1; % Subject index to plot
c_name       = 'P1';
c_color      = cond_colors('P1');

plot_chan_labels = {'AF3', 'F3', 'FZ', 'FC5', 'FC1', 'T7', 'C3', 'Cz', ...
                    'C4', 'T8', 'TP7', 'CP3', 'CP1', 'P5', 'P1', 'O1', 'Oz', 'O2'};
n_plot_chans = length(plot_chan_labels);

% Resolve channel indices from EEG.chanlocs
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
    t7_eeg_idx = find(ismember(eeg_labels, {'T7', 'T3'}), 1);
    if isempty(t7_eeg_idx), t7_eeg_idx = chan_indices(strcmpi(plot_chan_labels, 'T7')); end
else
    chan_indices = 1:min(n_plot_chans, cfg.num_ch);
    t7_eeg_idx   = 7;
end

% --- SHIFT TIME AXIS SO t = 0 IS AUDITORY CUE ONSET (was -0.5 s relative to tactile) ---
t_aud       = time_s + 0.500;
aud_win_sec = [0.000, 0.500]; % Auditory window: 0 to 0.5 s (change to [-0.1, 0.5] if desired)

aud_mask  = (t_aud >= aud_win_sec(1)) & (t_aud <= aud_win_sec(2));
iAudBase  = (t_aud >= -0.100) & (t_aud <= 0.000); % 100 ms pre-auditory-cue baseline
t_plot    = t_aud(aud_mask);

% Extract single-subject trials & baseline-correct each trial to [-0.1, 0 s] pre-cue
raw_mat = data_all_conds.Raw.(c_name){subj_to_plot};
if any(iAudBase)
    raw_bc = raw_mat - mean(raw_mat(:, iAudBase, :), 2, 'omitnan');
else
    raw_bc = raw_mat;
end

% Left panel data: Channel T7
t7_trials = squeeze(raw_bc(t7_eeg_idx, aud_mask, :)); % [nTime x nTrials]
m_t7      = mean(t7_trials, 2, 'omitnan')';
s_t7      = std(t7_trials, 0, 2, 'omitnan')';

% Right panel data: Selected 18 channels
sub_chans = raw_bc(chan_indices, aud_mask, :);
m_stack   = mean(sub_chans, 3, 'omitnan');
s_stack   = std(sub_chans, 0, 3, 'omitnan');

% Non-overlapping vertical spacing for stacked channels
y_upper  = m_stack + s_stack;
y_lower  = m_stack - s_stack;
adj_gaps = zeros(n_plot_chans - 1, 1);
for ch = 1:(n_plot_chans - 1)
    adj_gaps(ch) = max(y_upper(ch + 1, :) - y_lower(ch, :), [], 'omitnan');
end
max_adj_gap = max(adj_gaps, [], 'omitnan');
if isempty(max_adj_gap) || ~isfinite(max_adj_gap) || max_adj_gap <= 0
    max_adj_gap = 15;
end

chan_step =  max_adj_gap; % 1.08 *
y_offsets = (n_plot_chans:-1:1)' * chan_step;
y_bot     = y_offsets(end) + min(y_lower(end, :), [], 'omitnan') - 0.15 * chan_step;
y_top     = y_offsets(1)   + max(y_upper(1, :),   [], 'omitnan') + 0.15 * chan_step;

% --- RENDER 1x2 FIGURE (LOCKED 16 x 9.5 INCHES FOR PNG & VECTOR SVG) ---
fig1C_aud = figure('Units', 'pixels', 'Position', [60, 60, 1600, 950], ...
    'Color', 'w', 'Visible', 'off', ...
    'Name', sprintf('Defense Figure 1C: Auditory Window (Subj %02d)', subj_to_plot), ...
    'PaperUnits', 'inches', 'PaperSize', [16, 9.5], ...
    'PaperPosition', [0, 0, 16, 9.5], 'PaperPositionMode', 'manual');

t_fill = [t_plot, fliplr(t_plot)];

% ================= LEFT SUBPLOT: CHANNEL T7 ONLY =================
ax_t7 = axes('Parent', fig1C_aud, 'Position', [0.08, 0.25, 0.36, 0.52], 'Color', 'w');
hold(ax_t7, 'on');
set(ax_t7, 'FontSize', 22, 'FontWeight', 'bold', 'LineWidth', 1.6, 'TickDir', 'out');
box(ax_t7, 'off');

yline(ax_t7, 0, ':', 'Color', [0.65 0.65 0.65], 'LineWidth', 1.4, 'HandleVisibility', 'off');
xline(ax_t7, 0.0, 'k--', 'LineWidth', 1.8, 'Alpha', 0.8, 'HandleVisibility', 'off');

fill(ax_t7, t_fill, [m_t7 + s_t7, fliplr(m_t7 - s_t7)], c_color, ...
    'FaceAlpha', 0.20, 'EdgeColor', 'none', 'HandleVisibility', 'off');
plot(ax_t7, t_plot, m_t7, 'Color', c_color, 'LineWidth', 2.6);

xlim(ax_t7, aud_win_sec);
xticks(ax_t7, aud_win_sec(1):0.1:aud_win_sec(2));
t7_lim = max(abs([m_t7 + s_t7, m_t7 - s_t7]), [], 'omitnan') * 1.12;
if isempty(t7_lim) || ~isfinite(t7_lim) || t7_lim <= 0, t7_lim = 20; end
ylim(ax_t7, [-t7_lim, t7_lim]);

ylabel(ax_t7, 'T7 Amplitude (\muV)', 'FontSize', 26, 'FontWeight', 'bold');
xlabel(ax_t7, 'Time from Auditory Cue (s)', 'FontSize', 24, 'FontWeight', 'bold');
grid(ax_t7, 'on');

% ================= RIGHT SUBPLOT: 18 STACKED CHANNELS =================
ax_st = axes('Parent', fig1C_aud, 'Position', [0.54, 0.10, 0.42, 0.84], 'Color', 'w');
hold(ax_st, 'on');
set(ax_st, 'FontSize', 20, 'FontWeight', 'bold', 'LineWidth', 1.5, 'TickDir', 'out');
box(ax_st, 'off');

xline(ax_st, 0.0, 'k--', 'LineWidth', 1.8, 'Alpha', 0.8, 'HandleVisibility', 'off');

for ch = 1:n_plot_chans
    base_y = y_offsets(ch);
    fill(ax_st, t_fill, [y_upper(ch, :) + base_y, fliplr(y_lower(ch, :) + base_y)], c_color, ...
        'FaceAlpha', 0.18, 'EdgeColor', 'none', 'HandleVisibility', 'off');
end
for ch = 1:n_plot_chans
    base_y = y_offsets(ch);
    plot(ax_st, t_plot, m_stack(ch, :) + base_y, 'Color', c_color, 'LineWidth', 2.0);
end

xlim(ax_st, aud_win_sec);
xticks(ax_st, aud_win_sec(1):0.1:aud_win_sec(2));
ylim(ax_st, [y_bot, y_top]);

yticks(ax_st, sort(y_offsets));
yticklabels(ax_st, fliplr(plot_chan_labels));
ylabel(ax_st, 'Channels (stacked)', 'FontSize', 26, 'FontWeight', 'bold');
xlabel(ax_st, 'Time from Auditory Cue (s)', 'FontSize', 24, 'FontWeight', 'bold');
grid(ax_st, 'on');
set(ax_st, 'XMinorGrid', 'off', 'YMinorGrid', 'off');

% Enforce white background & locked dimensions for both PNG and Vector SVG
set(fig1C_aud, 'Color', 'w', 'InvertHardcopy', 'off');
set(fig1C_aud, 'PaperUnits', 'inches', 'PaperSize', [16, 9.5], ...
    'PaperPosition', [0, 0, 16, 9.5], 'PaperPositionMode', 'manual');

out_tag = sprintf('Subj%02d_Auditory_T7_Stacked', subj_to_plot);
fig1C_aud_png = fullfile(output_path, sprintf('Defense_Figure_1C_%s_600ppi.png', out_tag));
fig1C_aud_svg = fullfile(output_path, sprintf('Defense_Figure_1C_%s.svg', out_tag));

exportgraphics(fig1C_aud, fig1C_aud_png, 'Resolution', 600, 'BackgroundColor', 'white');
print(fig1C_aud, fig1C_aud_svg, '-dsvg', '-vector');
fprintf('  -> Saved Defense Figure 1C PNG: %s\n', fig1C_aud_png);
fprintf('  -> Saved Defense Figure 1C SVG: %s\n', fig1C_aud_svg);
close(fig1C_aud);