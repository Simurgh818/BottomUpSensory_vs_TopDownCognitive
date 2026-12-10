clear; clc; close all;

% --- Paths ---
if exist('I:\', 'dir')
    input_path = 'I:\My Drive\Data\New Data\EEG epoched\';
    base_output_path = 'C:\Users\sinad\OneDrive - Georgia Institute of Technology\Dr. Sederberg MaTRIX Lab\Research Paper\';
elseif exist('H:\', 'dir')
    input_path = 'H:\My Drive\Data\New Data\EEG epoched\';
    base_output_path = 'C:\Users\sinad\OneDrive - Georgia Institute of Technology\Dr. Sederberg MaTRIX Lab\Research Paper\';
elseif exist('G:\', 'dir')
    input_path = 'G:\My Drive\Data\New Data\EEG epoched\';
    base_output_path = 'C:\Users\sdabiri\OneDrive - Georgia Institute of Technology\Dr. Sederberg MaTRIX Lab\Research Paper\';
else
    error('Unknown system: Cannot determine input and output paths.');
end

output_path = fullfile(base_output_path, 'ch-ch_cov');
if ~exist(output_path, 'dir')
    mkdir(output_path);
    fprintf('Created new output directory: %s\n', output_path);
end

screening_fig_dir = fullfile(output_path, 'Trial_Screening_Figures');
if ~exist(screening_fig_dir, 'dir')
    mkdir(screening_fig_dir);
end

conditions = {'BLA','BLT','P1','P2','P3'};
num_ch = 32;
fs = [];
time_ms_eeg = [];
save_trial_cleaned_sets = true;
run_manuscript_figures  = true; % Set false to run analysis & tables only

%% 0.1 Load and import file as EEGLAB matrix
data_all_conds = struct();
data_all_conds.Raw = struct();
data_all_conds.Alpha = struct();
data_all_conds.Beta = struct();
EEG_templates = struct();

% --- PRE-LOAD EXCEL INDICES ONCE ---
excel_p2 = fullfile(input_path, 'Indexes for P2.xlsx');
if exist(excel_p2, 'file')
    epoch_trials_p2_500  = readmatrix(excel_p2, 'Sheet', 'Audio onset with 500 ms tactile');
    epoch_trials_p2_2000 = readmatrix(excel_p2, 'Sheet', 'Audio onset with 2000 ms tactil');
    epoch_trials_p2_500  = epoch_trials_p2_500(~isnan(epoch_trials_p2_500));
    epoch_trials_p2_2000 = epoch_trials_p2_2000(~isnan(epoch_trials_p2_2000));
else
    error('Could not find: %s', excel_p2);
end

excel_p3 = fullfile(input_path, 'Indexes for P3.xlsx');
if exist(excel_p3, 'file')
    epoch_trials_p3_500 = readmatrix(excel_p3, 'Sheet', 'Audio onset with 500 ms tactile');
    epoch_trials_p3_mis = readmatrix(excel_p3, 'Sheet', 'Audio onset with missing tactil');
    epoch_trials_p3_500 = epoch_trials_p3_500(~isnan(epoch_trials_p3_500));
    epoch_trials_p3_mis = epoch_trials_p3_mis(~isnan(epoch_trials_p3_mis));
else
    error('Could not find: %s', excel_p3);
end

for c_idx = 1:length(conditions)
    cond_name = conditions{c_idx};
    in_dir = fullfile(input_path, cond_name);

    set_files = dir(fullfile(in_dir, '*.set'));
    names_sorted = sort(cellstr({set_files.name})');
    num_subjs_cond = length(names_sorted);

    if isempty(names_sorted)
        fprintf('No .set files for %s — skipping\n', cond_name);
        continue;
    end

    for s = 1:num_subjs_cond
        file_to_load = names_sorted{s};

        fprintf('Loading RAW Subj %d/%d (%s) for condition: %s\n', ...
            s, num_subjs_cond, file_to_load, cond_name);

        EEG = pop_loadset('filename', file_to_load, 'filepath', in_dir);

        if save_trial_cleaned_sets && ismember(cond_name, {'P1', 'P2', 'P3'})
            EEG_templates.(cond_name){s} = EEG;
            EEG_templates.(cond_name){s}.filename_orig = file_to_load;
        end

        if isempty(fs), fs = EEG.srate; end
        if isempty(time_ms_eeg)
            time_ms_eeg = linspace(0, 3.5, size(EEG.data, 2));
        end

        if ismember(cond_name, {'BLA', 'BLT', 'P1'})
            epoch_trials = 1:2:EEG.trials; % 60 trials for P1, BLA, BLT
            data_all_conds.Raw.(cond_name){s} = double(EEG.data(:, :, epoch_trials));

        elseif strcmp(cond_name, 'P2')
            data_all_conds.Raw.P2{s}      = double(EEG.data(:, :, 1:2:EEG.trials));
            data_all_conds.Raw.P2_500{s}  = double(EEG.data(:, :, epoch_trials_p2_500));
            data_all_conds.Raw.P2_2000{s} = double(EEG.data(:, :, epoch_trials_p2_2000));

        elseif strcmp(cond_name, 'P3')
            data_all_conds.Raw.P3{s}         = double(EEG.data(:, :, 1:2:EEG.trials));
            data_all_conds.Raw.P3_500{s}     = double(EEG.data(:, :, epoch_trials_p3_500));
            data_all_conds.Raw.P3_missing{s} = double(EEG.data(:, :, epoch_trials_p3_mis));
        end
    end
end

%% =========================================================================
%% SECTION 0.2: BANDPASS FILTERING (ALPHA, BETA, RATIO)
%% =========================================================================
disp('Applying Zero-Phase FIR Filters for Alpha and Beta...');

if isfield(EEG, 'srate') && ~isempty(EEG.srate) && isscalar(EEG.srate) && EEG.srate > 0
    fs = EEG.srate;
elseif exist('time_s', 'var') && length(time_s) > 1
    fs = round(1 / (time_s(2) - time_s(1)));
else
    fs = 512;
end

fn = fs / 2;
fprintf('Filtering sample rate: %d Hz (Nyquist: %d Hz)\n', fs, fn);

ord_alpha = 3 * fix(fs / 8);
ord_beta  = 3 * fix(fs / 15);

b_alpha   = fir1(ord_alpha, [8 12] ./ fn, 'bandpass');
b_beta    = fir1(ord_beta,  [15 30] ./ fn, 'bandpass');

smooth_win = round(0.100 * fs);
smoothing_kernel = ones(smooth_win, 1) / smooth_win;

smooth_win_pow = max(1, round(0.025 * fs));   % 25 ms smoothing kernel for single-trial Alpha/Beta power

data_all_conds.AlphaPower = struct();
data_all_conds.BetaPower  = struct();

% NaN-safe Helper: computes evoked Beta/Alpha envelope ratio from trial-averaged [nc x nt] ERPs
compute_evoked_ratio = @(erp_a, erp_b, ~) ...
    local_compute_evoked_ratio(erp_a, erp_b, smooth_win);

cond_names = fieldnames(data_all_conds.Raw);
for c = 1:length(cond_names)
    c_name = cond_names{c};
    for s = 1:length(data_all_conds.Raw.(c_name))
        raw_data = data_all_conds.Raw.(c_name){s};
        if isempty(raw_data), continue; end

        [nc, nt, ntr] = size(raw_data);

        X_perm   = permute(raw_data, [2, 1, 3]);
        X_2D     = double(reshape(X_perm, nt, nc * ntr));
        nan_mask = isnan(X_2D);
        X_2D(nan_mask) = 0; % Prevent filtfilt from propagating NaNs across entire trials

        X_alpha_2D = filtfilt(b_alpha, 1, X_2D);
        X_beta_2D  = filtfilt(b_beta,  1, X_2D);

        % Per-trial smoothed Hilbert envelope Beta/Alpha ratio (time = dim 1)
        ratio_2D = local_compute_trial_ratio_2d(X_alpha_2D, X_beta_2D, smooth_win);


        % Single-trial instantaneous power (squared Hilbert envelope), 25 ms smoothed
        pow_alpha_2D = movmean(abs(hilbert(X_alpha_2D)).^2, smooth_win_pow, 1, 'omitnan');
        pow_beta_2D  = movmean(abs(hilbert(X_beta_2D)).^2,  smooth_win_pow, 1, 'omitnan');

        % Restore NaN mask after filtering / Hilbert transform
        X_alpha_2D(nan_mask)   = NaN;
        X_beta_2D(nan_mask)    = NaN;
        ratio_2D(nan_mask)     = NaN;
        pow_alpha_2D(nan_mask) = NaN;
        pow_beta_2D(nan_mask)  = NaN;

        data_all_conds.Alpha.(c_name){s}          = permute(reshape(X_alpha_2D,   nt, nc, ntr), [2, 1, 3]);
        data_all_conds.Beta.(c_name){s}           = permute(reshape(X_beta_2D,    nt, nc, ntr), [2, 1, 3]);
        data_all_conds.BetaAlphaRatio.(c_name){s} = permute(reshape(ratio_2D,     nt, nc, ntr), [2, 1, 3]);
        data_all_conds.AlphaPower.(c_name){s}     = permute(reshape(pow_alpha_2D, nt, nc, ntr), [2, 1, 3]);
        data_all_conds.BetaPower.(c_name){s}      = permute(reshape(pow_beta_2D,  nt, nc, ntr), [2, 1, 3]);
    end
end
disp('Zero-phase Alpha/Beta filtering and 25 ms single-trial power extraction complete.');
%% =========================================================================
%% SECTION 1: SYSTEM CONFIGURATION (SET TO 5 STATISTICALLY VALIDATED DIRECTIONS)
%% =========================================================================
cfg = struct();
cfg.num_ch        = 32;
cfg.fs            = fs;
cfg.tStart        = -1.000;
cfg.win           = [0.000, 1.000];
cfg.base          = [-1.000, -0.500];  % 500 ms pre-cue baseline window [-1.0, -0.5 s]
cfg.lat_win       = [0.150, 0.550]; % Restrict latency peak search to 0.2–0.8 s
cfg.nTrialMatch   = 20;                % Matched clean trial subsampling floor
cfg.nRep          = 50;                % Split-half Monte Carlo resampling repetitions
cfg.m             = 5;                 % TRUNCATED TO 5 VALIDATED MANIFOLD DIRECTIONS (p < 0.05)
cfg.seed          = 20260910;
cfg.slide_win     = 0.100;             % 100 ms sliding trajectory window
cfg.slide_step    = 0.025;             % 25 ms step size
cfg.basis_mode    = 'universal';       % Concatenated Universal Basis

%% --- GLOBAL DESCRIPTIVE CONDITION NAMES & UNIFIED COLOR PALETTE ---
clean_name = @(c) strrep(strrep(strrep(strrep(strrep(strrep(strrep(c, ...
    'BLT',        'Tactile (BLT)'), ...
    'BLA',        'Auditory (BLA)'), ...
    'P1',         'Cued'), ...
    'P2_500',     'Unpred. 500'), ...
    'P2_2000',    'Unpred. 2000'), ...
    'P3_500',     'Rand. 500'), ...
    'P3_missing', 'Rand. Null');

% Consistent color palette across ALL figures:
% P1 (Cued): Black | P2-500: Orange | P3-500: Green | P2-2000: Golden | P3-null: Blue
cond_colors = containers.Map( ...
    {'P1', 'P2_500', 'P3_500', 'P2_2000', 'P3_missing', 'BLA', 'BLT'}, ...
    {[0.00 0.00 0.00], ... % Cued (P1): Black
    [0.85 0.33 0.10], ... % Unpred. 500 (P2-500): Orange
    [0.13 0.60 0.27], ... % Rand. 500 (P3-500): Green
    [0.88 0.65 0.00], ... % Unpred. 2000 (P2-2000): Golden
    [0.00 0.45 0.74], ... % Rand. Null (P3-null): Blue
    [0.35 0.35 0.35], ... % Baseline Auditory (BLA): Dark Gray
    [0.55 0.35 0.65]});   % Baseline Tactile (BLT): Purple

% All lines solid without patterns
cond_styles = containers.Map( ...
    {'P1', 'P2_500', 'P3_500', 'P2_2000', 'P3_missing', 'BLA', 'BLT'}, ...
    {'-', '-', '-', '-', '-', '-', '-'});

cond_widths = containers.Map( ...
    {'P1', 'P2_500', 'P3_500', 'P2_2000', 'P3_missing', 'BLA', 'BLT'}, ...
    {2.5, 2.5, 2.5, 2.5, 2.5, 2.5, 2.5});

% Enforce Arial and Parula globally across all MATLAB figures
set(0, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');
set(0, 'DefaultFigureColormap', parula(256));

%% =========================================================================
%% SECTION 2. Time Axis Alignment & Window Masking
%% =========================================================================

nPnts = size(data_all_conds.Raw.P1{1}, 2);
time_s = cfg.tStart + (0:(nPnts - 1)) / cfg.fs;
time_s = time_s(:)';

iWin   = time_s >= cfg.win(1)  & time_s < cfg.win(2);
iBase  = time_s >= cfg.base(1) & time_s < cfg.base(2);
T_win  = nnz(iWin);
t_eval = time_s(iWin);

win_pts     = max(1, round(cfg.slide_win * cfg.fs)); % 100 ms window in samples
t_centers   = time_s;                                % Native sample-level resolution (1/fs)
num_windows = length(t_centers);

iLatSlide   = (t_centers >= cfg.lat_win(1)) & (t_centers <= cfg.lat_win(2));
t_lat_slide = t_centers(iLatSlide);

%% 3. Helper Functions (Unregularized Empirical Covariance)
covCentered = @(X, b) (( (X - b) - mean(X - b, 2) ) * ( (X - b) - mean(X - b, 2) )') / size(X, 2);

%% =========================================================================
%% SECTION 3B: FULL-EPOCH [-0.5, 2.4s] SCREENING (DRIFT + PEAK + PASER 6ms DERIVATIVE)
%% =========================================================================
num_all_subjs    = length(data_all_conds.Raw.P1);
all_target_subjs = 1:num_all_subjs;

% Locate C3, C4, F3, T7, and T8 indices from EEG.chanlocs
chan_c3 = 14; chan_c4 = 18; chan_f3 = 4; chan_t7 = 7; chan_t8 = 24;
non_ocular_chans = 1:cfg.num_ch;
if exist('EEG', 'var') && isfield(EEG, 'chanlocs') && ~isempty(EEG.chanlocs)
    all_labels = {EEG.chanlocs.labels};
    m_c3 = find(strcmpi(all_labels, 'C3'), 1);
    m_c4 = find(strcmpi(all_labels, 'C4'), 1);
    m_f3 = find(strcmpi(all_labels, 'F3'), 1);
    m_t7 = find(ismember(upper(all_labels), {'T7', 'T3'}), 1);
    m_t8 = find(ismember(upper(all_labels), {'T8', 'T4'}), 1);
    if ~isempty(m_c3), chan_c3 = m_c3; end
    if ~isempty(m_c4), chan_c4 = m_c4; end
    if ~isempty(m_f3), chan_f3 = m_f3; end
    if ~isempty(m_t7), chan_t7 = m_t7; end
    if ~isempty(m_t8), chan_t8 = m_t8; end

    ocular_mask = ismember(upper(all_labels), {'FP1', 'FP2', 'FPZ', 'AF3', 'AF4', 'F7', 'F8'});
    if any(~ocular_mask), non_ocular_chans = find(~ocular_mask); end
end
chan_idx  = chan_c3;
core_roi  = unique([chan_c3, chan_c4, chan_f3, chan_t7, chan_t8], 'stable');

fprintf('\nExecuting Screening on {{C3, C4, F3, T7, T8} + Non-Ocular 85th Prctile} (35:50 uV + PASER 6ms Derivative)...\n');

iErpWin   = time_s >= -0.200 & time_s <= 0.800;
iCritWin  = time_s >= -0.500 & time_s <= 1.000; % Active task window [-0.5, 1.0 s]
iFullWin  = time_s >= -0.500 & time_s <= 2.400; % Full epoch [-0.5, 2.4 s]
iZeroZone = time_s >= -0.200 & time_s <= 0.200;
iPreStim  = time_s >= -0.200 & time_s <= 0.000;

cond_keys_screen = {'P1', 'P2_500', 'P3_500', 'P2_2000', 'P3_missing', 'BLA', 'BLT'};
cond_keys_screen = cond_keys_screen(isfield(data_all_conds.Raw, cond_keys_screen));

smooth_pts      = round(0.100 * cfg.fs);        % 100 ms moving-average window (50 samples)
deriv_pts       = max(1, round(0.006 * cfg.fs));% PASER Step 2.2: 6 ms derivative step (3 samples at 500 Hz)
sat_thresh_uV   = 100;                          % Peak saturation ceiling (uV)
deriv_thresh_uV = 60;                           % Physical 6 ms fast-step ceiling (60 uV / 6 ms)
paser_mad_floor = 6.0;                          % PASER Step 2.2: 6 MAD upper threshold for fast derivative
ext_roi         = core_roi;

% --- CONSERVATIVE GRID SEARCH & >=80% RETENTION PARAMETERS ---
drift_grid  = 35 : 1 : 50;       % Updated drift range: 35 to 50 uV
mad_grid    = 4.5 : 0.25 : 10.0; % Conservative MAD floor: 4.5 to 10.0 MAD
min_keep_30 = 24;                % Guarantee >= 24/30 (80.0%) kept trials (excludes Subj 3 & Subj 14)
min_keep_60 = 48;                % Guarantee >= 48/60 (80.0%) kept trials (excludes Subj 3 & Subj 14)

% --- 1. PRE-COMPUTE TRIAL METRICS (DRIFT, PEAK, AND PASER 6ms DERIVATIVE) ---
precomp = struct();
for s = all_target_subjs
    for c = 1:length(cond_keys_screen)
        c_name = cond_keys_screen{c};
        X_raw = data_all_conds.Raw.(c_name){s};
        [~, ~, nTr] = size(X_raw);

        X_bc_all       = zeros(size(X_raw));
        trial_drift_32 = zeros(nTr, 1);
        trial_peak_32  = zeros(nTr, 1);
        trial_deriv_32 = zeros(nTr, 1);

        for tr = 1:nTr
            epoch = X_raw(:, :, tr);
            epoch_bc = epoch - mean(epoch(:, iBase), 2);
            X_bc_all(:, :, tr) = epoch_bc;

            % 1. Smoothed slow drift (100 ms movmean)
            ch_smooth_crit = max(abs(movmean(epoch_bc(:, iCritWin), smooth_pts, 2)), [], 2);
            crit_drift     = max(max(ch_smooth_crit(core_roi)), prctile(ch_smooth_crit(non_ocular_chans), 85));

            ch_smooth_full = max(abs(movmean(epoch_bc(:, iFullWin), smooth_pts, 2)), [], 2);
            late_med_drift = 0.75 * max(max(ch_smooth_full(core_roi)), prctile(ch_smooth_full(non_ocular_chans), 85));
            trial_drift_32(tr) = max(crit_drift, late_med_drift);

            % 2. Peak amplitude (100 uV active / 200 uV full-epoch C.R.A.P.)
            ch_peak_crit = max(abs(epoch_bc(:, iCritWin)), [], 2);
            ch_peak_full = max(abs(epoch_bc(:, iFullWin)), [], 2);
            crit_peak    = max(max(ch_peak_crit(core_roi)), prctile(ch_peak_crit(non_ocular_chans), 85));
            crap_peak    = 0.5 * max(ch_peak_full(ext_roi));
            trial_peak_32(tr) = max(crit_peak, crap_peak);

            % 3. PASER Step 2.2: Fast 6 ms derivative |V(t + 6ms) - V(t)|
            E_crit        = epoch_bc(:, iCritWin);
            ch_deriv_crit = max(abs(E_crit(:, (1+deriv_pts):end) - E_crit(:, 1:(end-deriv_pts))), [], 2);
            trial_deriv_32(tr) = max(max(ch_deriv_crit(core_roi)), prctile(ch_deriv_crit(non_ocular_chans), 85));
        end

        precomp(s).(c_name).X_bc_all       = X_bc_all;
        precomp(s).(c_name).trial_drift_32 = trial_drift_32;
        precomp(s).(c_name).trial_peak_32  = trial_peak_32;
        precomp(s).(c_name).trial_deriv_32 = trial_deriv_32;
        precomp(s).(c_name).c3_traces      = squeeze(X_bc_all(chan_idx, :, :));
    end
end

% --- 2. PER-SUBJECT, PER-CONDITION 2D GRID SEARCH ---
screening_stats = struct();
subj_excluded_2_3 = false(num_all_subjs, 1);

tbl_Subj            = [];
tbl_Cond            = {};
tbl_TotalTr         = [];
tbl_KeptTr          = [];
tbl_RejTr           = [];
tbl_DriftThresh_32  = [];
tbl_MAD_Mult_32     = [];
tbl_MaxKept_Drift   = [];
tbl_MaxKept_MADR    = [];
tbl_Rej_By_Sat      = [];
tbl_Rej_By_Drift    = [];
tbl_Rej_By_Deriv    = [];
tbl_MinKeep_Capped  = [];
tbl_Subj_Excluded   = [];
tbl_Outlier_Trials  = {};

for s = all_target_subjs
    for c = 1:length(cond_keys_screen)
        c_name   = cond_keys_screen{c};
        X_bc_all = precomp(s).(c_name).X_bc_all;
        d_32     = precomp(s).(c_name).trial_drift_32;
        a_32     = precomp(s).(c_name).trial_peak_32;
        v_32     = precomp(s).(c_name).trial_deriv_32;
        nTr      = length(d_32);

        if nTr >= 50
            min_keep = min_keep_60;
        else
            min_keep = min_keep_30;
        end

        best_cost  = inf;
        best_drift = max(drift_grid);
        best_mad   = min(mad_grid);

        for id = 1:length(drift_grid)
            d_lim = drift_grid(id);
            for im = 1:length(mad_grid)
                m_val = mad_grid(im);

                rob_d = median(d_32) + m_val * mad(d_32, 1);
                rob_a = median(a_32) + m_val * mad(a_32, 1);
                rob_v = median(v_32) + max(paser_mad_floor, m_val) * mad(v_32, 1);

                bad_cand = (a_32 > sat_thresh_uV)   | (a_32 > rob_a) | ...
                    (d_32 > d_lim)           | (d_32 > rob_d) | ...
                    (v_32 > deriv_thresh_uV) | (v_32 > rob_v);

                if sum(~bad_cand) < min_keep
                    continue;
                end

                erp_32_cand = mean(X_bc_all(:, :, ~bad_cand), 3, 'omitnan');

                err_pre  = mean(abs(mean(erp_32_cand(core_roi, iPreStim), 2)));
                err_zero = mean(abs(mean(erp_32_cand(core_roi, iZeroZone), 2)));
                err_full = median(abs(mean(erp_32_cand(:, iCritWin), 2)));
                rej_penalty = 0.15 * sum(bad_cand);

                cost_val = 1.2 * err_pre + 1.0 * err_zero + 0.5 * err_full + rej_penalty;

                if cost_val < best_cost
                    best_cost  = cost_val;
                    best_drift = d_lim;
                    best_mad   = m_val;
                end
            end
        end

        drift_thresh_uV = best_drift;
        mad_mult        = best_mad;

        mad_ratio_32  = (d_32 - median(d_32)) ./ (mad(d_32, 1) + eps);
        rob_sat_lim   = median(a_32) + mad_mult * mad(a_32, 1);
        rob_drift_lim = median(d_32) + mad_mult * mad(d_32, 1);
        rob_deriv_lim = median(v_32) + max(paser_mad_floor, mad_mult) * mad(v_32, 1);

        is_saturated = (a_32 > sat_thresh_uV)    | (a_32 > rob_sat_lim);
        is_drifting  = (d_32 > drift_thresh_uV)  | (d_32 > rob_drift_lim);
        is_fast_step = (v_32 > deriv_thresh_uV)  | (v_32 > rob_deriv_lim);
        bad_trials   = is_saturated | is_drifting | is_fast_step;

        was_capped = false;
        if isinf(best_cost) || sum(~bad_trials) < min_keep
            was_capped = true;
            if ismember(c_name, {'P1', 'P2_500', 'P3_500', 'P2_2000', 'P3_missing', 'BLA'})
                subj_excluded_2_3(s) = true;
            end

            artifact_score = (d_32 / (median(d_32) + eps)) + ...
                (a_32 / (median(a_32) + eps)) + ...
                (v_32 / (median(v_32) + eps));
            [~, ord_clean] = sort(artifact_score, 'ascend');
            bad_trials = true(nTr, 1);
            bad_trials(ord_clean(1:min_keep)) = false;
        end

        X_clean = X_bc_all;
        X_clean(:, :, bad_trials) = NaN;
        data_all_conds.Raw.(c_name){s} = X_clean;

        if isfield(data_all_conds.Alpha, c_name)
            data_all_conds.Alpha.(c_name){s}(:, :, bad_trials) = NaN;
        end
        if isfield(data_all_conds.Beta, c_name)
            data_all_conds.Beta.(c_name){s}(:, :, bad_trials) = NaN;
        end
        if isfield(data_all_conds.BetaAlphaRatio, c_name)
            data_all_conds.BetaAlphaRatio.(c_name){s}(:, :, bad_trials) = NaN;
        end
        if isfield(data_all_conds.AlphaPower, c_name)
            data_all_conds.AlphaPower.(c_name){s}(:, :, bad_trials) = NaN;
        end
        if isfield(data_all_conds.BetaPower, c_name)
            data_all_conds.BetaPower.(c_name){s}(:, :, bad_trials) = NaN;
        end

        screening_stats(s).(c_name).bad_trials      = bad_trials;
        screening_stats(s).(c_name).trial_max_amp   = a_32;
        screening_stats(s).(c_name).trial_drift_32  = d_32;
        screening_stats(s).(c_name).trial_deriv_32  = v_32;
        screening_stats(s).(c_name).mad_ratio_32    = mad_ratio_32;
        screening_stats(s).(c_name).X_before        = X_bc_all;
        screening_stats(s).(c_name).X_after         = X_clean;
        screening_stats(s).(c_name).drift_thresh_uV = drift_thresh_uV;
        screening_stats(s).(c_name).mad_mult        = mad_mult;

        rej_idx_list = find(bad_trials)';
        if isempty(rej_idx_list)
            rej_str = 'None';
        else
            rej_str = strjoin(arrayfun(@num2str, rej_idx_list, 'UniformOutput', false), ', ');
        end

        tbl_Subj(end+1, 1)           = s;
        tbl_Cond{end+1, 1}           = c_name;
        tbl_TotalTr(end+1, 1)        = nTr;
        tbl_KeptTr(end+1, 1)         = sum(~bad_trials);
        tbl_RejTr(end+1, 1)          = sum(bad_trials);
        tbl_DriftThresh_32(end+1, 1) = drift_thresh_uV;
        tbl_MAD_Mult_32(end+1, 1)    = mad_mult;
        tbl_MaxKept_Drift(end+1, 1)  = round(max([0; d_32(~bad_trials)]), 2);
        tbl_MaxKept_MADR(end+1, 1)   = round(max([0; mad_ratio_32(~bad_trials)]), 2);
        tbl_Rej_By_Sat(end+1, 1)     = sum(is_saturated & bad_trials);
        tbl_Rej_By_Drift(end+1, 1)   = sum(is_drifting & bad_trials);
        tbl_Rej_By_Deriv(end+1, 1)   = sum(is_fast_step & bad_trials);
        tbl_MinKeep_Capped(end+1, 1) = was_capped;
        tbl_Subj_Excluded(end+1, 1)  = false;
        tbl_Outlier_Trials{end+1, 1} = rej_str;
    end

    if subj_excluded_2_3(s)
        tbl_Subj_Excluded(tbl_Subj == s) = true;
        fprintf('  >>> WARNING: Subject %02d FAILED the >=80%% clean trial retention rule and will be EXCLUDED from group analyses.\n', s);
    end

    if save_trial_cleaned_sets
        EEG_p1 = EEG_templates.P1{s};
        EEG_p1.data(:, :, 1:2:EEG_p1.trials) = single(data_all_conds.Raw.P1{s});
        out_p1 = fullfile(input_path, 'P1_cleaned');
        if ~exist(out_p1, 'dir'), mkdir(out_p1); end
        EEG_p1.icaact = []; EEG_p1 = eeg_checkset(EEG_p1);
        pop_saveset(EEG_p1, 'filename', EEG_p1.filename_orig, 'filepath', out_p1);

        EEG_p2 = EEG_templates.P2{s};
        EEG_p2.data(:, :, epoch_trials_p2_500)  = single(data_all_conds.Raw.P2_500{s});
        EEG_p2.data(:, :, epoch_trials_p2_2000) = single(data_all_conds.Raw.P2_2000{s});
        out_p2 = fullfile(input_path, 'P2_cleaned');
        if ~exist(out_p2, 'dir'), mkdir(out_p2); end
        EEG_p2.icaact = []; EEG_p2 = eeg_checkset(EEG_p2);
        pop_saveset(EEG_p2, 'filename', EEG_p2.filename_orig, 'filepath', out_p2);

        EEG_p3 = EEG_templates.P3{s};
        EEG_p3.data(:, :, epoch_trials_p3_500) = single(data_all_conds.Raw.P3_500{s});
        EEG_p3.data(:, :, epoch_trials_p3_mis) = single(data_all_conds.Raw.P3_missing{s});
        out_p3 = fullfile(input_path, 'P3_cleaned');
        if ~exist(out_p3, 'dir'), mkdir(out_p3); end
        EEG_p3.icaact = []; EEG_p3 = eeg_checkset(EEG_p3);
        pop_saveset(EEG_p3, 'filename', EEG_p3.filename_orig, 'filepath', out_p3);
    end
end

% --- 3. EXPORT OUTLIER TRIAL SUMMARY TABLE ---
Outlier_Summary_Table = table(tbl_Subj, tbl_Cond, tbl_TotalTr, tbl_KeptTr, tbl_RejTr, ...
    tbl_DriftThresh_32, tbl_MAD_Mult_32, tbl_MaxKept_Drift, tbl_MaxKept_MADR, ...
    tbl_Rej_By_Sat, tbl_Rej_By_Drift, tbl_Rej_By_Deriv, tbl_MinKeep_Capped, tbl_Subj_Excluded, tbl_Outlier_Trials, ...
    'VariableNames', {'Subject', 'Condition', 'Total_Trials', 'Kept_Trials', 'Rejected_Trials', ...
    'Drift_Thresh_32Ch_uV', 'MAD_Mult_32Ch', 'Max_Kept_32Ch_Drift_uV', 'Max_Kept_32Ch_MAD_Ratio', ...
    'Rej_By_Saturation', 'Rej_By_Drift', 'Rej_By_Derivative', 'MinKeep_Floor_Triggered', 'Subject_Excluded', 'Outlier_Trial_Indices'});

csv_table_path  = fullfile(screening_fig_dir, 'Trial_Outlier_Summary_Table.csv');
xlsx_table_path = fullfile(screening_fig_dir, 'Trial_Outlier_Summary_Table.xlsx');
txt_table_path  = fullfile(screening_fig_dir, 'Trial_Outlier_Summary_Table.txt');

writetable(Outlier_Summary_Table, csv_table_path);
try writetable(Outlier_Summary_Table, xlsx_table_path); catch, end

fid_tbl = fopen(txt_table_path, 'w');
for out_dest = [1, fid_tbl]
    fprintf(out_dest, '\n============================================================================================================================================================================\n');
    fprintf(out_dest, ' FULL-EPOCH [-0.5, 2.4s] TRIAL OUTLIER REPORT (35:50 uV + PASER 6ms DERIVATIVE, >=80%% KEEP RULE)\n');
    fprintf(out_dest, '============================================================================================================================================================================\n');
    fprintf(out_dest, '%-4s | %-10s | %-7s | %-7s | %-18s | %-13s | %-13s | %-9s | %-7s | %-8s | %s\n', ...
        'Subj', 'Condition', 'Kept/Tr', 'Rej (n)', 'Thresh / MAD', 'MaxKeptDrift', 'MaxKeptMADR', 'RejDeriv', 'Capped?', 'Excluded', 'Rejected Trial Indices');
    fprintf(out_dest, '----------------------------------------------------------------------------------------------------------------------------------------------------------------------------\n');
    for r = 1:height(Outlier_Summary_Table)
        cap_str = 'No'; if Outlier_Summary_Table.MinKeep_Floor_Triggered(r), cap_str = 'YES'; end
        exc_str = 'No'; if Outlier_Summary_Table.Subject_Excluded(r), exc_str = 'EXCLUDED'; end
        fprintf(out_dest, 'S%02d  | %-10s | %2d/%-4d | %2d      | %2d uV / %5.2f MAD  | %10.2f uV | %13.2f | %9d | %-7s | %-8s | %s\n', ...
            Outlier_Summary_Table.Subject(r), Outlier_Summary_Table.Condition{r}, ...
            Outlier_Summary_Table.Kept_Trials(r), Outlier_Summary_Table.Total_Trials(r), ...
            Outlier_Summary_Table.Rejected_Trials(r), ...
            Outlier_Summary_Table.Drift_Thresh_32Ch_uV(r), Outlier_Summary_Table.MAD_Mult_32Ch(r), ...
            Outlier_Summary_Table.Max_Kept_32Ch_Drift_uV(r), Outlier_Summary_Table.Max_Kept_32Ch_MAD_Ratio(r), ...
            Outlier_Summary_Table.Rej_By_Derivative(r), ...
            cap_str, exc_str, Outlier_Summary_Table.Outlier_Trial_Indices{r});
    end
    fprintf(out_dest, '============================================================================================================================================================================\n\n');
end
fclose(fid_tbl);

% --- 4. SAVE 600 PPI PNG VERIFICATION FIGURES (WITH TOP TITLE INSIDE TILEDLAYOUT) ---
fprintf('\nGenerating and saving 600 ppi PNG Trial Screening figures for all %d subjects...\n', num_all_subjs);

for s = all_target_subjs
    d_thresh_500 = screening_stats(s).P3_500.drift_thresh_uV;
    mad_500      = screening_stats(s).P3_500.mad_mult;
    d_thresh_mis = screening_stats(s).P3_missing.drift_thresh_uV;
    mad_mis      = screening_stats(s).P3_missing.mad_mult;

    fig_verify = figure('Position', [50, 50, 1700, 950], 'Visible', 'off', 'Color', 'w', ...
        'Name', sprintf('Subject %d Trial Screening & ERP Cleanup', s));

    t_verify = tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'normal');

    erp_p1_clean = squeeze(mean(data_all_conds.Raw.P1{s}(chan_idx, :, :), 3, 'omitnan'));
    erp_500_bef  = squeeze(mean(screening_stats(s).P3_500.X_before(chan_idx, :, :), 3, 'omitnan'));
    erp_500_aft  = squeeze(mean(data_all_conds.Raw.P3_500{s}(chan_idx, :, :), 3, 'omitnan'));

    erp_mis_bef  = squeeze(mean(screening_stats(s).P3_missing.X_before(chan_idx, :, :), 3, 'omitnan'));
    erp_mis_aft  = squeeze(mean(data_all_conds.Raw.P3_missing{s}(chan_idx, :, :), 3, 'omitnan'));

    drift_v_500 = screening_stats(s).P3_500.trial_drift_32;
    sat_v_500   = screening_stats(s).P3_500.trial_max_amp;
    deriv_v_500 = screening_stats(s).P3_500.trial_deriv_32;
    drift_v_mis = screening_stats(s).P3_missing.trial_drift_32;
    sat_v_mis   = screening_stats(s).P3_missing.trial_max_amp;
    deriv_v_mis = screening_stats(s).P3_missing.trial_deriv_32;
    col1_max    = max([drift_v_500(:); sat_v_500(:); deriv_v_500(:); drift_v_mis(:); sat_v_mis(:); deriv_v_mis(:); sat_thresh_uV]);
    if isempty(col1_max) || isnan(col1_max) || col1_max <= 0, col1_max = 100; end
    ylim_col1   = [0, col1_max * 1.05];

    X_bef_500 = screening_stats(s).P3_500.X_before;
    X_bef_mis = screening_stats(s).P3_missing.X_before;
    tr_500_bc = squeeze(X_bef_500(chan_idx, :, :));
    tr_mis_bc = squeeze(X_bef_mis(chan_idx, :, :));

    col2_bound = max(abs([tr_500_bc(:); tr_mis_bc(:)]));
    if isempty(col2_bound) || isnan(col2_bound) || col2_bound <= 0, col2_bound = 100; end
    ylim_col2  = [-col2_bound * 1.05, col2_bound * 1.05];

    v_p1 = erp_p1_clean(iErpWin);
    v_5b = erp_500_bef(iErpWin);
    v_5a = erp_500_aft(iErpWin);
    v_mb = erp_mis_bef(iErpWin);
    v_ma = erp_mis_aft(iErpWin);

    all_erps = [v_p1(:); v_5b(:); v_5a(:); v_mb(:); v_ma(:)];
    all_erps = all_erps(~isnan(all_erps));

    if isempty(all_erps)
        ylim_col3 = [-5, 5];
    else
        col3_min = min(all_erps);
        col3_max = max(all_erps);
        pad3     = (col3_max - col3_min) * 0.15;
        if pad3 == 0 || isnan(pad3), pad3 = 2; end
        ylim_col3 = [col3_min - pad3, col3_max + pad3];
    end
    if ylim_col3(1) >= ylim_col3(2)
        ylim_col3 = [ylim_col3(1) - 5, ylim_col3(2) + 5];
    end

    % ================= ROW 1: RAND 500 =================
    nexttile(t_verify, 1); hold on; set(gca, 'FontSize', 14);
    bad_tr_500 = screening_stats(s).P3_500.bad_trials;
    tr_idx_500 = 1:length(bad_tr_500);

    plot(tr_idx_500, drift_v_500, 'b-o', 'LineWidth', 1.5, 'DisplayName', '|ROI+Scalp Drift| (\muV)');
    plot(tr_idx_500, sat_v_500, 'k-s', 'LineWidth', 1.5, 'DisplayName', '|ROI+Scalp Peak| (\muV)');
    plot(tr_idx_500, deriv_v_500, 'g-^', 'Color', [0.15 0.65 0.25], 'LineWidth', 1.4, 'DisplayName', '|6ms Step Deriv| (\muV)');
    if any(bad_tr_500)
        plot(tr_idx_500(bad_tr_500), sat_v_500(bad_tr_500), 'rx', 'MarkerSize', 10, 'LineWidth', 2.5, 'DisplayName', 'Rejected');
        plot(tr_idx_500(bad_tr_500), drift_v_500(bad_tr_500), 'rx', 'MarkerSize', 10, 'LineWidth', 2.5, 'HandleVisibility', 'off');
    end
    yline(d_thresh_500, 'b--', sprintf('Drift Thresh (%g \\muV)', d_thresh_500), 'LineWidth', 1.2, 'HandleVisibility', 'off');
    yline(sat_thresh_uV, 'r--', sprintf('Sat Thresh (%g \\muV)', sat_thresh_uV), 'LineWidth', 1.2, 'HandleVisibility', 'off');
    xlabel('Trial Index (Rand 500)'); ylabel('|Amplitude / Drift| (\muV)');
    title(sprintf('Rand 500 Screening (Rej: %d/%d)', sum(bad_tr_500), length(bad_tr_500)), 'FontSize', 16, 'FontWeight', 'bold');
    legend('Location', 'best'); grid on; ylim(ylim_col1);

    nexttile(t_verify, 2); hold on; set(gca, 'FontSize', 14);
    for tr = 1:size(X_bef_500, 3)
        trace_c3 = tr_500_bc(:, tr);
        if bad_tr_500(tr)
            plot(time_s, trace_c3, 'Color', [0.9 0.2 0.2 0.6], 'LineWidth', 1.5, 'HandleVisibility', 'off');
        else
            plot(time_s, trace_c3, 'Color', [0.6 0.6 0.6 0.45], 'LineWidth', 0.9, 'HandleVisibility', 'off');
        end
    end
    plot(nan, nan, 'Color', [0.6 0.6 0.6], 'LineWidth', 2, 'DisplayName', 'Kept');
    plot(nan, nan, 'Color', [0.9 0.2 0.2], 'LineWidth', 2, 'DisplayName', 'Rejected');
    yline(0, 'k:', 'LineWidth', 1.2, 'HandleVisibility', 'off');
    yline(d_thresh_500, 'b--', 'LineWidth', 1.2, 'HandleVisibility', 'off');
    yline(-d_thresh_500, 'b--', 'LineWidth', 1.2, 'HandleVisibility', 'off');
    xline(0, 'k--', 'LineWidth', 1.5, 'HandleVisibility', 'off');
    xlim([-0.5, 0.8]); ylim(ylim_col2);
    xlabel('Time (s)'); ylabel('C3 Voltage (\muV)');
    title(sprintf('Rand 500 Traces (\\pm%g \\muV Bounds, %.2f MAD)', d_thresh_500, mad_500), 'FontSize', 16, 'FontWeight', 'bold');
    legend('Location', 'best'); grid on;

    nexttile(t_verify, 3); hold on; set(gca, 'FontSize', 14);
    xline(0, 'k--', 'LineWidth', 1.5, 'HandleVisibility', 'off');
    yline(0, 'k:', 'HandleVisibility', 'off');
    plot(time_s, erp_500_bef, '--', 'Color', [0.9 0.6 0.1 0.4], 'LineWidth', 1.8, 'DisplayName', 'Rand 500 (Before)');
    plot(time_s, erp_p1_clean, 'k-', 'LineWidth', 2.0, 'DisplayName', 'Cued P1 (Cleaned)');
    plot(time_s, erp_500_aft, '-', 'Color', [0.9 0.6 0.1], 'LineWidth', 2.5, 'DisplayName', 'Rand 500 (Cleaned)');
    xlim([-0.2, 0.8]); ylim(ylim_col3);
    xlabel('Time (s)'); ylabel('Voltage (\muV)');
    title(sprintf('S%d C3 ERP: Rand 500', s), 'FontSize', 16, 'FontWeight', 'bold');
    legend('Location', 'best'); grid on;

    % ================= ROW 2: RAND NULL =================
    nexttile(t_verify, 4); hold on; set(gca, 'FontSize', 14);
    bad_tr_mis = screening_stats(s).P3_missing.bad_trials;
    tr_idx_mis = 1:length(bad_tr_mis);

    plot(tr_idx_mis, drift_v_mis, 'b-o', 'LineWidth', 1.5, 'DisplayName', '|ROI+Scalp Drift| (\muV)');
    plot(tr_idx_mis, sat_v_mis, 'k-s', 'LineWidth', 1.5, 'DisplayName', '|ROI+Scalp Peak| (\muV)');
    plot(tr_idx_mis, deriv_v_mis, 'g-^', 'Color', [0.15 0.65 0.25], 'LineWidth', 1.4, 'DisplayName', '|6ms Step Deriv| (\muV)');
    if any(bad_tr_mis)
        plot(tr_idx_mis(bad_tr_mis), sat_v_mis(bad_tr_mis), 'rx', 'MarkerSize', 10, 'LineWidth', 2.5, 'DisplayName', 'Rejected');
        plot(tr_idx_mis(bad_tr_mis), drift_v_mis(bad_tr_mis), 'rx', 'MarkerSize', 10, 'LineWidth', 2.5, 'HandleVisibility', 'off');
    end
    yline(d_thresh_mis, 'b--', sprintf('Drift Thresh (%g \\muV)', d_thresh_mis), 'LineWidth', 1.2, 'HandleVisibility', 'off');
    yline(sat_thresh_uV, 'r--', sprintf('Sat Thresh (%g \\muV)', sat_thresh_uV), 'LineWidth', 1.2, 'HandleVisibility', 'off');
    xlabel('Trial Index (Rand Null)'); ylabel('|Amplitude / Drift| (\muV)');
    title(sprintf('Rand Null Screening (Rej: %d/%d)', sum(bad_tr_mis), length(bad_tr_mis)), 'FontSize', 16, 'FontWeight', 'bold');
    legend('Location', 'best'); grid on; ylim(ylim_col1);

    nexttile(t_verify, 5); hold on; set(gca, 'FontSize', 14);
    for tr = 1:size(X_bef_mis, 3)
        trace_c3 = tr_mis_bc(:, tr);
        if bad_tr_mis(tr)
            plot(time_s, trace_c3, 'Color', [0.9 0.2 0.2 0.6], 'LineWidth', 1.5, 'HandleVisibility', 'off');
        else
            plot(time_s, trace_c3, 'Color', [0.6 0.6 0.6 0.45], 'LineWidth', 0.9, 'HandleVisibility', 'off');
        end
    end
    plot(nan, nan, 'Color', [0.6 0.6 0.6], 'LineWidth', 2, 'DisplayName', 'Kept');
    plot(nan, nan, 'Color', [0.9 0.2 0.2], 'LineWidth', 2, 'DisplayName', 'Rejected');
    yline(0, 'k:', 'LineWidth', 1.2, 'HandleVisibility', 'off');
    yline(d_thresh_mis, 'b--', 'LineWidth', 1.2, 'HandleVisibility', 'off');
    yline(-d_thresh_mis, 'b--', 'LineWidth', 1.2, 'HandleVisibility', 'off');
    xline(0, 'k--', 'LineWidth', 1.5, 'HandleVisibility', 'off');
    xlim([-0.5, 0.8]); ylim(ylim_col2);
    xlabel('Time (s)'); ylabel('C3 Voltage (\muV)');
    title(sprintf('Rand Null Traces (\\pm%g \\muV Bounds, %.2f MAD)', d_thresh_mis, mad_mis), 'FontSize', 16, 'FontWeight', 'bold');
    legend('Location', 'best'); grid on;

    nexttile(t_verify, 6); hold on; set(gca, 'FontSize', 14);
    xline(0, 'k--', 'LineWidth', 1.5, 'HandleVisibility', 'off');
    yline(0, 'k:', 'HandleVisibility', 'off');
    plot(time_s, erp_mis_bef, '--', 'Color', [0.2 0.7 0.9 0.4], 'LineWidth', 1.8, 'DisplayName', 'Rand Null (Before)');
    plot(time_s, erp_p1_clean, 'k-', 'LineWidth', 2.0, 'DisplayName', 'Cued P1 (Cleaned)');
    plot(time_s, erp_mis_aft, '-', 'Color', [0.2 0.7 0.9], 'LineWidth', 2.5, 'DisplayName', 'Rand Null (Cleaned)');
    xlim([-0.2, 0.8]); ylim(ylim_col3);
    xlabel('Time (s)'); ylabel('Voltage (\muV)');
    title(sprintf('S%d C3 ERP: Rand Null', s), 'FontSize', 16, 'FontWeight', 'bold');
    legend('Location', 'best'); grid on;

    % Attach top title directly to t_verify so exportgraphics NEVER crops it out
    excl_tag = '';
    if subj_excluded_2_3(s), excl_tag = ' [EXCLUDED: <80% CLEAN TRIALS]'; end
    title(t_verify, sprintf('Subject %d Trial Screening%s (Rand 500: %g \\muV, %.2f MAD | Rand Null: %g \\muV, %.2f MAD)', ...
        s, excl_tag, d_thresh_500, mad_500, d_thresh_mis, mad_mis), 'FontSize', 20, 'FontWeight', 'bold');

    fig_png_path = fullfile(screening_fig_dir, sprintf('Subject_%02d_Trial_Screening_32Ch_600ppi.png', s));
    try
        exportgraphics(fig_verify, fig_png_path, 'Resolution', 600);
    catch
        print(fig_verify, fig_png_path, '-dpng', '-r600');
    end
    close(fig_verify);
    fprintf('  -> Saved 600 ppi PNG: %s\n', fig_png_path);
end
save(fullfile(screening_fig_dir, 'all_subjects_screening_stats.mat'), ...
    'screening_stats', 'Outlier_Summary_Table', 'subj_excluded_2_3', '-v7.3');

%% =========================================================================
%% MASTER LOOP: 5-DIMENSIONAL CONCATENATED UNIVERSAL BASIS & UNBIASED PROJECTION
%% =========================================================================
bands_to_process = {'Raw', 'Alpha', 'Beta', 'BetaAlphaRatio'};
cfg.ref_cond = 'P1';
cfg.group_A = {'P2_500', 'P3_500'};
cfg.group_B = {'P2_2000', 'P3_missing'}; % BLA excluded from Group B
cfg.all_conds = [{cfg.ref_cond}, cfg.group_A, cfg.group_B];

aggregate_spectra = struct();
aggregate_log_r   = struct();
aggregate_G       = struct();
aggregate_lat     = struct();
aggregate_sust    = struct();

% Single pooled cohort (All Retained Subjects, excluding S3 and S14)
subj_group_names = {'All_Subjects'};
fig_tags         = {'All_Subjects'};

subj_excluded_2_3(intersect([3, 14], 1:num_all_subjs)) = true;
valid_retained_subjs = find(~subj_excluded_2_3(:))';

fprintf('\n======================================================\n');
fprintf(' RETAINED SUBJECTS FOR GROUP ANALYSIS (n=%d/%d): %s\n', ...
    length(valid_retained_subjs), num_all_subjs, mat2str(valid_retained_subjs));
if any(subj_excluded_2_3)
    fprintf(' EXCLUDED SUBJECTS (<80%% Clean Trials): %s\n', mat2str(find(subj_excluded_2_3(:))'));
end
fprintf('======================================================\n');

% Close stale file handles and initialize safe text logging
fclose('all');
summary_log_file = fullfile(output_path, 'Summary_Tables_All_Bands.txt');
fid_sum = fopen(summary_log_file, 'w');
if fid_sum < 0
    warning('Could not open %s. Printing to Command Window only.', summary_log_file);
    dest_list = 1;
else
    dest_list = [1, fid_sum];
end

n_sub_half = 10; % 10 clean trials for Half A (basis) and 10 for Half B (projection)

% ------------------------------------------------------------------
% SECTION 3C: INTRINSIC DIMENSIONALITY (MARCHENKO-PASTUR & VELICER'S MAP)
% ------------------------------------------------------------------
fprintf('\n======================================================\n');
fprintf(' RUNNING INTRINSIC DIMENSIONALITY TESTS (MP & VELICER MAP)\n');
fprintf('======================================================\n');

n_ret_dim = length(valid_retained_subjs);
mp_per_subj  = nan(n_ret_dim, 1);
map_per_subj = nan(n_ret_dim, 1);

for s_i = 1:n_ret_dim
    s = valid_retained_subjs(s_i);

    % Concatenate baseline-corrected clean ERPs across all 5 conditions (Broadband Raw)
    X_concat_dim = [];
    for c_p = 1:length(cfg.all_conds)
        c_pname = cfg.all_conds{c_p};
        if ~isfield(data_all_conds.Raw, c_pname), continue; end
        raw_c  = data_all_conds.Raw.(c_pname){s};
        erp_c  = mean(raw_c, 3, 'omitnan');
        b_c    = mean(erp_c(:, iBase), 2, 'omitnan');
        X_c_bc = erp_c(:, iWin) - b_c;
        X_concat_dim = [X_concat_dim, X_c_bc]; %#ok<AGROW>
    end

    % 1. Marchenko-Pastur (MP) Threshold on [Channels x Time]
    [N_dim, T_dim] = size(X_concat_dim);
    C_dim    = covCentered(X_concat_dim, zeros(N_dim, 1));
    eig_vals = real(eig(C_dim));
    Q_ratio  = T_dim / N_dim;
    sigma2   = mean(eig_vals);
    lam_max  = sigma2 * (1 + sqrt(1 / Q_ratio))^2;
    mp_per_subj(s_i) = sum(eig_vals > lam_max);

    % 2. Velicer's Minimum Average Partial (MAP) Test on [Time x Channels]
    [map_per_subj(s_i), ~] = local_velicer_map(X_concat_dim');

    fprintf('  Subj %02d | MP = %2d PCs | Velicer MAP = %2d factors\n', ...
        s, mp_per_subj(s_i), map_per_subj(s_i));
end

% Cohort-level summary (median across retained subjects)
mp_cohort  = round(median(mp_per_subj, 'omitnan'));
map_cohort = round(median(map_per_subj, 'omitnan'));

% Set initial truncation candidate to min(MP, MAP), floored at 2 for gap/permutation safety
cfg.m = max(2, min(mp_cohort, map_cohort));

fprintf('------------------------------------------------------\n');
fprintf(' Cohort Median MP = %d (Mean = %.2f +/- %.2f SD)\n', ...
    mp_cohort, mean(mp_per_subj, 'omitnan'), std(mp_per_subj, 0, 'omitnan'));
fprintf(' Cohort Median MAP = %d (Mean = %.2f +/- %.2f SD)\n', ...
    map_cohort, mean(map_per_subj, 'omitnan'), std(map_per_subj, 0, 'omitnan'));
fprintf(' >>> Setting initial truncation candidate cfg.m = min(MP, MAP) = %d\n', cfg.m);
fprintf('======================================================\n\n');

% Save per-subject MP and MAP results to CSV
T_dim_summary = table(valid_retained_subjs(:), mp_per_subj, map_per_subj, ...
    min(mp_per_subj, map_per_subj), ...
    'VariableNames', {'Subject', 'Marchenko_Pastur_PCs', 'Velicer_MAP_Factors', 'Min_MP_MAP'});
writetable(T_dim_summary, fullfile(output_path, 'Intrinsic_Dimensionality_MP_MAP.csv'));

conserved_dirs_by_band = struct();
raw_conserved_dirs     = [];
raw_num_sig            = [];

for band_idx = 1:length(bands_to_process)
    band_name = bands_to_process{band_idx};
    % is_evoked_ratio = strcmp(band_name, 'BetaAlphaRatio');

    % if is_evoked_ratio
    %     current_data = data_all_conds.Alpha; % Used only to check condition fields & valid trial indices
    % else
    %     current_data = data_all_conds.(band_name);
    % end
    is_evoked_ratio = false; % BetaAlphaRatio is now pre-computed per trial and averaged across trials
    current_data    = data_all_conds.(band_name);
    num_subjects = length(current_data.(cfg.ref_cond));

    for dest = dest_list
        fprintf(dest, '\n\n==================================================================================\n');
        fprintf(dest, '   BAND: %s | UNIVERSAL BASIS (m = %d VALIDATED DIRECTIONS)\n', upper(band_name), cfg.m);
        fprintf(dest, '==================================================================================\n');
    end

    group_dir = fullfile(output_path, 'group', band_name, 'Universal_5D');
    if ~exist(group_dir, 'dir'), mkdir(group_dir); end

    Xi_all_subjs = nan(cfg.num_ch, cfg.m, num_subjects);
    C_all_subjs  = nan(cfg.num_ch, cfg.num_ch, num_subjects);
    lam_frac_all = nan(cfg.m, num_subjects);
    gap_all      = nan(cfg.m - 1, num_subjects);
    lam_full_all = nan(cfg.num_ch, num_subjects);

    for s = valid_retained_subjs
        rng(cfg.seed + s);

        % 1. Concatenate baseline-corrected Half-A ERPs (10 trials each) across all 5 conditions
        X_concat_A = [];
        for c_p = 1:length(cfg.all_conds)
            c_pname = cfg.all_conds{c_p};
            if ~isfield(current_data, c_pname), continue; end
            raw_c   = current_data.(c_pname){s};
            valid_c = find(~isnan(squeeze(raw_c(1, 1, :))));
            perm_c  = valid_c(randperm(length(valid_c)));
            n_h     = min(n_sub_half, floor(length(valid_c) / 2));

            if is_evoked_ratio
                erp_a  = mean(data_all_conds.Alpha.(c_pname){s}(:, :, perm_c(1:n_h)), 3, 'omitnan');
                erp_b  = mean(data_all_conds.Beta.(c_pname){s}(:, :, perm_c(1:n_h)),  3, 'omitnan');
                erp_cA = compute_evoked_ratio(erp_a, erp_b, smoothing_kernel);
            else
                erp_cA = mean(raw_c(:, :, perm_c(1:n_h)), 3, 'omitnan');
            end
            b_cA    = mean(erp_cA(:, iBase), 2, 'omitnan');
            X_cA_bc = erp_cA(:, iWin) - b_cA;
            X_concat_A = [X_concat_A, X_cA_bc];
        end

        % 2. Centered dynamic covariance across the concatenated 5-condition matrix
        C_A_cent = covCentered(X_concat_A, zeros(cfg.num_ch, 1));
        C_all_subjs(:, :, s) = C_A_cent / (trace(C_A_cent) + eps); % Trace-normalized for unbiased template

        [V, D] = eig(C_A_cent, 'vector');
        [lam, ord] = sort(D, 'descend');
        V = V(:, ord);

        Xi_all_subjs(:, :, s) = V(:, 1:cfg.m);
        lam_frac_all(:, s)    = lam(1:cfg.m) / sum(lam);
        gap_all(:, s)         = (lam(1:cfg.m-1) - lam(2:cfg.m)) ./ lam(1:cfg.m-1);
        lam_full_all(:, s)    = lam / sum(lam);
    end

    aggregate_spectra.(band_name) = mean(cumsum(lam_full_all(:, valid_retained_subjs), 1), 2, 'omitnan') * 100;

    % Preserve raw eigenvalue-ordered eigenvectors for "Before" heatmap diagnostic
    Xi_unaligned = Xi_all_subjs;

    % --- HUNGARIAN (MATCHPAIRS) ALIGNMENT AGAINST GROUP COVARIANCE TEMPLATE ---
    C_group_mean = mean(C_all_subjs(:, :, valid_retained_subjs), 3, 'omitnan');
    [V_tmpl, D_tmpl] = eig(C_group_mean, 'vector');
    [~, ord_tmpl]    = sort(real(D_tmpl), 'descend');
    Xi_template      = real(V_tmpl(:, ord_tmpl(1:cfg.m)));

    % Orient template consistently with the first retained subject for visual continuity
    ref_align_subj = valid_retained_subjs(1);
    for k = 1:cfg.m
        if dot(Xi_template(:, k), Xi_unaligned(:, k, ref_align_subj)) < 0
            Xi_template(:, k) = -Xi_template(:, k);
        end
    end

    Xi_aligned       = nan(size(Xi_all_subjs));
    match_order_log  = nan(num_subjects, cfg.m);

    fprintf('\n--- Hungarian (matchpairs) Component Alignment [%s] ---\n', upper(band_name));
    for s = valid_retained_subjs
        Xi_s = Xi_unaligned(:, :, s);

        % Cost matrix: 1 - |cosine similarity| between template (rows) and subject modes (cols)
        sim_mat  = abs(Xi_template' * Xi_s); % [m x m], columns are unit-norm
        cost_mat = 1 - sim_mat;

        % Solve optimal 1-to-1 assignment minimizing total cost (maximizing total |cos sim|)
        pairs = matchpairs(cost_mat, 10); % costUnmatched = 10 > max cost (1) forces complete matching

        % Sort pairs by template component index 1..cfg.m
        [~, p_ord]  = sort(pairs(:, 1), 'ascend');
        perm_s      = pairs(p_ord, 2)';
        match_order_log(s, :) = perm_s;

        % Reorder subject eigenvectors & variance fractions, then sign-align to template
        Xi_matched = Xi_s(:, perm_s);
        for k = 1:cfg.m
            if dot(Xi_matched(:, k), Xi_template(:, k)) < 0
                Xi_matched(:, k) = -Xi_matched(:, k);
            end
        end
        Xi_aligned(:, :, s) = Xi_matched;
        lam_frac_all(:, s)  = lam_frac_all(perm_s, s);

        if ~isequal(perm_s, 1:cfg.m)
            fprintf('  Subj %02d SWAPPED -> matched order: %s\n', s, mat2str(perm_s));
        else
            fprintf('  Subj %02d unchanged: %s\n', s, mat2str(perm_s));
        end
    end

    save(fullfile(group_dir, 'spectra.mat'), 'lam_frac_all', 'gap_all', ...
        'valid_retained_subjs', 'Xi_template', 'match_order_log');


    % ------------------------------------------------------------------
    % FIGURE 2C: COMBINED HEATMAPS & PERMUTATION HISTOGRAMS
    % (GENERATES BOTH BEFORE-ALIGNMENT AND AFTER-HUNGARIAN-NULL VERSIONS)
    % ------------------------------------------------------------------
    n_ret     = length(valid_retained_subjs);
    num_pairs = (n_ret * (n_ret - 1)) / 2;
    n_perms   = 5000;
    triu_mask = triu(true(n_ret), 1); % Upper triangle (66 unique subject pairs)

    % ==================================================================
    % STAGE 1: BEFORE ALIGNMENT (UNALIGNED EIGENVECTORS + UNALIGNED NULL)
    % ==================================================================
    subj_subj_sim_before = nan(n_ret, n_ret, cfg.m);
    true_mean_sim_before = zeros(cfg.m, 1);
    for k = 1:cfg.m
        Uk = squeeze(Xi_unaligned(:, k, valid_retained_subjs)); % [32 x n_ret]
        Sk = abs(Uk' * Uk);
        subj_subj_sim_before(:, :, k) = Sk;
        true_mean_sim_before(k)       = mean(Sk(triu_mask));
    end

    off_diag_sims = [];
    for idx1 = 1:n_ret
        s1 = valid_retained_subjs(idx1);
        for idx2 = (idx1 + 1):n_ret
            s2 = valid_retained_subjs(idx2);
            for k1 = 1:cfg.m
                for k2 = 1:cfg.m
                    if k1 ~= k2
                        v1 = Xi_unaligned(:, k1, s1);
                        v2 = Xi_unaligned(:, k2, s2);
                        off_diag_sims(end+1, 1) = abs(dot(v1, v2)) / (norm(v1) * norm(v2) + eps);
                    end
                end
            end
        end
    end

    null_mean_sim_before = zeros(cfg.m, n_perms);
    p_vals_before        = zeros(cfg.m, 1);
    thresh_95_before     = zeros(cfg.m, 1);

    rng(cfg.seed + 999);
    for p_idx = 1:n_perms
        for k = 1:cfg.m
            rand_picks = randi(length(off_diag_sims), num_pairs, 1);
            null_mean_sim_before(k, p_idx) = mean(off_diag_sims(rand_picks));
        end
    end
    for k = 1:cfg.m
        p_vals_before(k)    = (1 + sum(null_mean_sim_before(k, :) >= true_mean_sim_before(k))) / (1 + n_perms);
        thresh_95_before(k) = prctile(null_mean_sim_before(k, :), 95);
    end

    % ==================================================================
    % STAGE 2: AFTER ALIGNMENT (HUNGARIAN-MATCHED EIGENVECTORS + HUNGARIAN NULL)
    % ==================================================================
    subj_subj_sim = nan(n_ret, n_ret, cfg.m);
    true_mean_sim = zeros(cfg.m, 1);
    for k = 1:cfg.m
        Uk = squeeze(Xi_aligned(:, k, valid_retained_subjs)); % [32 x n_ret]
        Sk = abs(Uk' * Uk);
        subj_subj_sim(:, :, k) = Sk;
        true_mean_sim(k)       = mean(Sk(triu_mask));
    end

    null_mean_sim = zeros(cfg.m, n_perms);
    p_vals        = zeros(cfg.m, 1);
    thresh_95     = zeros(cfg.m, 1);

    Xi_ret_raw = Xi_unaligned(:, :, valid_retained_subjs); % [32 x m x n_ret]
    C_ret_raw  = C_all_subjs(:, :, valid_retained_subjs);  % [32 x 32 x n_ret]

    rng(cfg.seed + 999);
    for p_idx = 1:n_perms
        Xi_null_raw = zeros(cfg.num_ch, cfg.m, n_ret);
        C_null_sum  = zeros(cfg.num_ch, cfg.num_ch);

        % (a) Independently shuffle 32 channels per subject (preserves orthonormality)
        for idx_s = 1:n_ret
            ch_perm = randperm(cfg.num_ch);
            Xi_null_raw(:, :, idx_s) = Xi_ret_raw(ch_perm, :, idx_s);
            C_null_sum = C_null_sum + C_ret_raw(ch_perm, ch_perm, idx_s);
        end

        % (b) Null group covariance template
        C_null_mean = C_null_sum / n_ret;
        C_null_mean = (C_null_mean + C_null_mean') / 2;
        [V_null_t, D_null_t] = eig(C_null_mean, 'vector');
        [~, ord_null_t]      = sort(real(D_null_t), 'descend');
        Xi_tmpl_null         = real(V_null_t(:, ord_null_t(1:cfg.m)));

        % (c) Hungarian (matchpairs) alignment per subject against null template
        Xi_null_matched = zeros(cfg.num_ch, cfg.m, n_ret);
        for idx_s = 1:n_ret
            Xi_s_null = Xi_null_raw(:, :, idx_s);
            cost_null = 1 - abs(Xi_tmpl_null' * Xi_s_null);
            pairs_n   = matchpairs(cost_null, 10);
            [~, p_o]  = sort(pairs_n(:, 1), 'ascend');
            perm_n    = pairs_n(p_o, 2)';
            Xi_null_matched(:, :, idx_s) = Xi_s_null(:, perm_n);
        end

        % (d) Vectorized mean pairwise |cosine similarity| across 66 subject pairs
        for k = 1:cfg.m
            Uk  = squeeze(Xi_null_matched(:, k, :));
            S_k = abs(Uk' * Uk);
            null_mean_sim(k, p_idx) = mean(S_k(triu_mask));
        end
    end

    for k = 1:cfg.m
        p_vals(k)    = (1 + sum(null_mean_sim(k, :) >= true_mean_sim(k))) / (1 + n_perms);
        thresh_95(k) = prctile(null_mean_sim(k, :), 95);
    end

    % Save both Before and After metrics (After kept under canonical field names for downstream code)
    save(fullfile(group_dir, 'subj_subj_similarity.mat'), ...
        'subj_subj_sim', 'valid_retained_subjs', 'Xi_aligned', 'Xi_unaligned', ...
        'true_mean_sim', 'null_mean_sim', 'p_vals', 'thresh_95', ...
        'subj_subj_sim_before', 'true_mean_sim_before', 'null_mean_sim_before', ...
        'p_vals_before', 'thresh_95_before');

    % Determine order-conserved directions per signal tier
    alpha_cons   = 0.001;
    min_sim_cons = 0.40; % Optional effect-size floor (set to 0 for pure p < 0.001)

    if strcmp(band_name, 'BetaAlphaRatio')
        conserved_dirs = 1;
    else
        conserved_dirs = find((p_vals < alpha_cons) & (true_mean_sim >= min_sim_cons))';
        if isempty(conserved_dirs)
            warning('No directions passed p < %.3f & sim >= %.2f in %s; falling back to Xi_1.', ...
                alpha_cons, min_sim_cons, band_name);
            conserved_dirs = 1;
        end
    end

    m_cons = length(conserved_dirs);
    conserved_dirs_by_band.(band_name) = conserved_dirs;

    % Preserve Broadband Raw's conserved count for shared-axis cross-band layouts
    if strcmp(band_name, 'Raw')
        raw_conserved_dirs = conserved_dirs;
        raw_num_sig        = m_cons;
    end

    fprintf('  -> [%s] Using %d order-conserved direction(s): %s\n', ...
        upper(band_name), m_cons, mat2str(conserved_dirs));


    % ------------------------------------------------------------------
    % 5-DIMENSIONAL SPLIT-HALF RESAMPLING & CONDITION PROJECTIONS
    % ------------------------------------------------------------------
    % Preallocate using the dynamically detected m_cons
    G_splits     = nan(length(cfg.all_conds), cfg.nRep, num_subjects);
    s_splits     = nan(length(cfg.all_conds), m_cons, cfg.nRep, num_subjects);
    log_r_splits = nan(length(cfg.all_conds), cfg.m, cfg.nRep, num_subjects);
    lat_splits   = nan(length(cfg.all_conds), cfg.m, cfg.nRep, num_subjects);
    sust_splits  = nan(length(cfg.all_conds), cfg.m, cfg.nRep, num_subjects);
    traj_splits  = nan(length(cfg.all_conds), cfg.m, num_windows, cfg.nRep, num_subjects);

    for subj = valid_retained_subjs
        subj_dir = fullfile(output_path, sprintf('subj%02d', subj), band_name, 'Universal_5D');
        if ~exist(subj_dir, 'dir'), mkdir(subj_dir); end
        save(fullfile(subj_dir, 'cfg.mat'), 'cfg');

        Xi_stable = Xi_aligned(:, :, subj);

        for rep = 1:cfg.nRep
            rng(cfg.seed + rep + subj*1000);

            halfA_idx      = struct();
            halfB_idx      = struct();
            X_concat_rep_A = [];

            for c_p = 1:length(cfg.all_conds)
                cond_p = cfg.all_conds{c_p};
                if ~isfield(current_data, cond_p), continue; end
                raw_cp   = current_data.(cond_p){subj};
                valid_cp = find(~isnan(squeeze(raw_cp(1, 1, :))));
                perm_cp  = valid_cp(randperm(length(valid_cp)));

                n_sub = min(n_sub_half, floor(length(valid_cp) / 2));
                halfA_idx.(cond_p) = perm_cp(1:n_sub);
                halfB_idx.(cond_p) = perm_cp(n_sub + (1:n_sub));

                if is_evoked_ratio
                    erp_a   = mean(data_all_conds.Alpha.(cond_p){subj}(:, :, halfA_idx.(cond_p)), 3, 'omitnan');
                    erp_b   = mean(data_all_conds.Beta.(cond_p){subj}(:, :, halfA_idx.(cond_p)),  3, 'omitnan');
                    erp_cpA = compute_evoked_ratio(erp_a, erp_b, smoothing_kernel);
                else
                    erp_cpA = mean(raw_cp(:, :, halfA_idx.(cond_p)), 3, 'omitnan');
                end
                b_cpA    = mean(erp_cpA(:, iBase), 2, 'omitnan');
                X_cpA_bc = erp_cpA(:, iWin) - b_cpA;
                X_concat_rep_A = [X_concat_rep_A, X_cpA_bc];
            end

            C_A_cent = covCentered(X_concat_rep_A, zeros(cfg.num_ch, 1));
            [V, D]   = eig(C_A_cent, 'vector');
            [lam, ord] = sort(D, 'descend');
            V = V(:, ord);
            Xi_rep_raw   = V(:, 1:cfg.m);
            lam_frac_raw = lam(1:cfg.m) / sum(lam);
            gap_rep      = (lam(1:cfg.m-1) - lam(2:cfg.m)) ./ lam(1:cfg.m-1);

            % Match split-half eigenvectors to the subject's Hungarian-aligned basis (Xi_stable)
            pairs_rep      = matchpairs(1 - abs(Xi_stable' * Xi_rep_raw), 10);
            [~, p_ord_rep] = sort(pairs_rep(:, 1), 'ascend');
            perm_rep       = pairs_rep(p_ord_rep, 2)';

            Xi_rep       = Xi_rep_raw(:, perm_rep);
            lam_frac_rep = lam_frac_raw(perm_rep);
            for k = 1:cfg.m
                if dot(Xi_rep(:, k), Xi_stable(:, k)) < 0
                    Xi_rep(:, k) = -Xi_rep(:, k);
                end
            end

            basis_vars = struct('Xi', Xi_rep, 'lam', lam, 'lam_frac', lam_frac_rep, 'gap', gap_rep);

            % Held-out Half B of Cued (P1): 5D ceiling & projected-variance peak latency
            raw_ref = current_data.(cfg.ref_cond){subj};
            iA      = halfA_idx.(cfg.ref_cond);
            iB      = halfB_idx.(cfg.ref_cond);
            if is_evoked_ratio
                erpB_a = mean(data_all_conds.Alpha.(cfg.ref_cond){subj}(:, :, iB), 3, 'omitnan');
                erpB_b = mean(data_all_conds.Beta.(cfg.ref_cond){subj}(:, :, iB),  3, 'omitnan');
                erpB   = compute_evoked_ratio(erpB_a, erpB_b, smoothing_kernel);
            else
                erpB   = mean(raw_ref(:, :, iB), 3, 'omitnan');
            end
            bB = mean(erpB(:, iBase), 2, 'omitnan');
            XB = erpB(:, iWin) - bB;

            % Held-out Half B of Cued (P1): conserved-manifold ceiling
            v_ceil = sum((Xi_rep' * XB).^2, 2) / T_win;
            V_ceil = sum(v_ceil(conserved_dirs));

            % Sample-level 100 ms sliding projected variance for Cued (P1)
            traj_B         = movmean((Xi_rep' * (erpB - bB)).^2, win_pts, 2);
            [~, max_idx_B] = max(traj_B(:, iLatSlide), [], 2);
            t_lat_ceil     = t_lat_slide(max_idx_B); % [1 x cfg.m]

            split_vars = struct('iA', iA, 'iB', iB);
            proj_vars  = struct('v_ceil', v_ceil);

            for c = 1:length(cfg.all_conds)

                cond = cfg.all_conds{c};
                if ~isfield(current_data, cond), continue; end

                raw_cond = current_data.(cond){subj};
                idx_k    = halfB_idx.(cond); % Clean held-out Half B
                if is_evoked_ratio
                    erp_k_a = mean(data_all_conds.Alpha.(cond){subj}(:, :, idx_k), 3, 'omitnan');
                    erp_k_b = mean(data_all_conds.Beta.(cond){subj}(:, :, idx_k),  3, 'omitnan');
                    erp_k   = compute_evoked_ratio(erp_k_a, erp_k_b, smoothing_kernel);
                else
                    erp_k   = mean(raw_cond(:, :, idx_k), 3, 'omitnan');
                end
                bk = mean(erp_k(:, iBase), 2, 'omitnan');
                Xk = erp_k(:, iWin) - bk;

                split_vars.(cond) = idx_k;
                % Inside for c = 1:length(cfg.all_conds):
                v_k     = sum((Xi_rep' * Xk).^2, 2) / T_win;
                V_k     = sum(v_k(conserved_dirs));
                G_k     = V_k / V_ceil;
                s_k     = v_k(conserved_dirs) / V_k;
                r_k     = v_k ./ v_ceil;
                log_r_k = log(r_k);

                proj_vars.(cond) = struct('v_k', v_k, 'V_k_conserved', V_k, ...
                    'conserved_dirs', conserved_dirs, 'G', G_k, ...
                    's_k', s_k, 'r', r_k, 'log_r', log_r_k);

                G_splits(c, rep, subj)        = G_k;
                s_splits(c, :, rep, subj)     = s_k;
                log_r_splits(c, :, rep, subj) = log_r_k;

                % Sample-level 100 ms sliding projected variance (matches Fig 3A/3B exactly)
                traj_k = movmean((Xi_rep' * (erp_k - bk)).^2, win_pts, 2);
                traj_splits(c, :, :, rep, subj) = traj_k;

                % Latency shift directly from the projected-variance peak in [0.2, 0.8 s]
                [~, max_idx_k] = max(traj_k(:, iLatSlide), [], 2);
                lat_splits(c, :, rep, subj) = (t_lat_slide(max_idx_k) - t_lat_ceil) * 1000;

                xbar = mean(Xk, 2); Xd = Xk - xbar;
                v_sust = (Xi_rep' * xbar).^2;
                v_dyn  = sum((Xi_rep' * Xd).^2, 2) / T_win;
                sust_splits(c, :, rep, subj) = v_sust ./ (v_sust + v_dyn + eps);
            end

            rep_str = sprintf('%02d', rep);
            save(fullfile(subj_dir, ['split_rep' rep_str '.mat']), '-struct', 'split_vars');
            save(fullfile(subj_dir, ['basis_rep' rep_str '.mat']), '-struct', 'basis_vars');
            save(fullfile(subj_dir, ['proj_rep' rep_str '.mat']), '-struct', 'proj_vars');
        end
    end

    save(fullfile(group_dir, 'results.mat'), 'G_splits', 's_splits', 'conserved_dirs', ...
        'm_cons', 'log_r_splits', 'lat_splits', 'sust_splits', 'traj_splits', 'valid_retained_subjs');
    % ------------------------------------------------------------------
    % CHECKPOINT 2, 3a & 3b: ALL RETAINED SUBJECTS TABLES & FIGURES
    % ------------------------------------------------------------------
    subj_mean_log_r = squeeze(mean(log_r_splits, 3, 'omitnan'));
    subj_mean_traj  = squeeze(mean(traj_splits, 4, 'omitnan'));

    all_subjs    = valid_retained_subjs;
    subj_groups  = {all_subjs};
    cohort_Vital = {sprintf('Average over %d retained subjects (ex. S3, S14)', length(all_subjs))};
    num_groups   = 1;

    time_mask_zoom = (t_centers >= -0.1) & (t_centers <= 1.0);
    time_mask_full = true(size(t_centers));

    global_clims = zeros(cfg.m, 1);
    all_log_r    = [];
    for k = 1:cfg.m
        max_c = 0;
        for g_idx = 1:num_groups
            grp_s = subj_groups{g_idx};
            if isempty(grp_s), continue; end
            Xi_grp_c = mean(Xi_aligned(:, :, grp_s), 3, 'omitnan');
            Xi_grp_c = Xi_grp_c ./ (vecnorm(Xi_grp_c) + eps);
            for c_idx = 1:length(cfg.all_conds)
                cond = cfg.all_conds{c_idx};
                if is_evoked_ratio
                    erp_grp_a = mean(cat(3, data_all_conds.Alpha.(cond){grp_s}), 3, 'omitnan');
                    erp_grp_b = mean(cat(3, data_all_conds.Beta.(cond){grp_s}),  3, 'omitnan');
                    erp_grp   = compute_evoked_ratio(erp_grp_a, erp_grp_b, smoothing_kernel);
                else
                    erp_grp   = mean(cat(3, current_data.(cond){grp_s}), 3, 'omitnan');
                end
                max_c = max(max_c, max(abs(Xi_grp_c(:, k)' * erp_grp)) * 0.5);
                if k == 1
                    g_lr_m = mean(subj_mean_log_r(c_idx, :, grp_s), 3, 'omitnan');
                    g_lr_s = std(subj_mean_log_r(c_idx, :, grp_s), 0, 3, 'omitnan') ./ sqrt(length(grp_s));
                    all_log_r = [all_log_r; g_lr_m(:) + g_lr_s(:); g_lr_m(:) - g_lr_s(:)];
                end
            end
        end
        if max_c <= 0 || isnan(max_c), max_c = 10; end
        global_clims(k) = max_c;
    end
    if isempty(all_log_r), all_log_r = [-1.5, 1.5]; end
    cp2_y_min = min(-1.5, floor(min(all_log_r) * 1.15));
    cp2_y_max = max( 1.5, ceil(max(all_log_r) * 1.15));

    for g = 1:num_groups
        curr_subjs = subj_groups{g};
        curr_n = length(curr_subjs);
        g_name = subj_group_names{g};
        cohort_disp = strrep(g_name, '_', ' ');
        if curr_n == 0, continue; end

        grp_mean_log_r = mean(subj_mean_log_r(:, :, curr_subjs), 3, 'omitnan');
        grp_se_log_r   = std(subj_mean_log_r(:, :, curr_subjs), 0, 3, 'omitnan') ./ sqrt(curr_n);

        aggregate_log_r.(band_name).cohort(g).mean = grp_mean_log_r;
        aggregate_log_r.(band_name).cohort(g).se   = grp_se_log_r;
        aggregate_log_r.(band_name).cohort(g).subj_data = subj_mean_log_r(:, :, curr_subjs);

        subj_mean_G = squeeze(mean(G_splits(:, :, curr_subjs), 2, 'omitnan'));
        if curr_n == 1, subj_mean_G = subj_mean_G(:); end
        grp_mean_G = mean(subj_mean_G, 2, 'omitnan');
        aggregate_G.(band_name).cohort(g).mean = grp_mean_G;
        aggregate_G.(band_name).cohort(g).se   = std(subj_mean_G, 0, 2, 'omitnan') ./ sqrt(curr_n);
        aggregate_G.(band_name).cohort(g).subj_data = subj_mean_G;

        subj_mean_lat = squeeze(mean(mean(lat_splits(:, :, :, curr_subjs), 3, 'omitnan'), 2, 'omitnan'));
        if curr_n == 1, subj_mean_lat = subj_mean_lat(:); end
        lat_dir_mean = squeeze(mean(lat_splits(:, :, :, curr_subjs), 3, 'omitnan'));
        if curr_n == 1, lat_dir_mean = reshape(lat_dir_mean, [length(cfg.all_conds), cfg.m, 1]); end
        grp_mean_lat_dir = mean(lat_dir_mean, 3, 'omitnan');

        aggregate_lat.(band_name).cohort(g).mean = grp_mean_lat_dir;
        aggregate_lat.(band_name).cohort(g).se   = std(lat_dir_mean, 0, 3, 'omitnan') ./ sqrt(curr_n);
        aggregate_lat.(band_name).cohort(g).subj_data = subj_mean_lat;

        sust_dir_mean = squeeze(mean(sust_splits(:, :, :, curr_subjs), 3, 'omitnan')) * 100;
        if curr_n == 1, sust_dir_mean = reshape(sust_dir_mean, [length(cfg.all_conds), cfg.m, 1]); end
        grp_mean_sust_dir = mean(sust_dir_mean, 3, 'omitnan');

        subj_mean_sust = squeeze(mean(mean(sust_splits(:, :, :, curr_subjs), 3, 'omitnan'), 2, 'omitnan')) * 100;
        if curr_n == 1, subj_mean_sust = subj_mean_sust(:); end
        aggregate_sust.(band_name).cohort(g).mean = mean(subj_mean_sust, 2, 'omitnan');
        aggregate_sust.(band_name).cohort(g).se   = std(subj_mean_sust, 0, 2, 'omitnan') ./ sqrt(curr_n);
        aggregate_sust.(band_name).cohort(g).subj_data = subj_mean_sust;

        % Store full [5 conds x 5 directions x 12 subjects] matrices for 60-point expansion
        aggregate_lat.(band_name).cohort(g).subj_dir_data  = lat_dir_mean;  % [5 x 5 x 12]
        aggregate_sust.(band_name).cohort(g).subj_dir_data = sust_dir_mean; % [5 x 5 x 12]

        % --- COMMAND WINDOW & LOG FILE SUMMARY TABLE PRINTOUT ---
        % Consistently evaluate the first 3 validated manifold directions (Xi_1..Xi_3)
        sig_components = conserved_dirs;
        num_sig        = m_cons;

        % Safety check: sanitize dest_list to prevent invalid file identifier crash
        if exist('fid_sum', 'var') && ~isempty(fid_sum) && fid_sum > 2
            [~, open_mode] = fopen(fid_sum);
            if isempty(open_mode)
                dest_list = 1;
            else
                dest_list = [1, fid_sum];
            end
        else
            dest_list = 1;
        end

        for dest = dest_list
            fprintf(dest, '\n======================================================================\n');
            fprintf(dest, 'SUMMARY TABLE: %s REFERENCE (BAND: %s) [%s]\n', ...
                cfg.ref_cond, upper(band_name), cohort_Vital{g});
            fprintf(dest, '======================================================================\n');
            for k_idx = 1:num_sig
                k = sig_components(k_idx);
                fprintf(dest, '\n--- SIGNIFICANT DIRECTION: \\xi_%d (Global p = %.3f) ---\n', k, p_vals(k));
                fprintf(dest, '----------------------------------------------------------------------\n');
                fprintf(dest, '%-10s | %-8s | %-8s | %-22s | %-18s\n', ...
                    'Condition', 'Gain (G)', sprintf('log(r_%d)', k), ...
                    sprintf('\\Delta Latency (\\xi_%d)', k), sprintf('Sustained %% (\\xi_%d)', k));
                fprintf(dest, '----------------------------------------------------------------------\n');
                for c_idx = 1:length(cfg.all_conds)
                    c_str = cfg.all_conds{c_idx};
                    fprintf(dest, '%-10s | %6.3f   | %+6.3f   | %+6.1f ms              | %6.2f%%\n', ...
                        c_str, grp_mean_G(c_idx), grp_mean_log_r(c_idx, k), ...
                        grp_mean_lat_dir(c_idx, k), grp_mean_sust_dir(c_idx, k));
                end
            end
        end

        % -----------------------------------------------------------------
        % CHECKPOINT 2: SUBSPACE REDISTRIBUTION PER BAND
        % -----------------------------------------------------------------
        figChk2 = figure('Position', [100, 100, 1400, 600], 'Visible', 'off');
        tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'normal');

        nexttile; hold on; set(gca, 'FontSize', 18);
        yline(0, 'k--', 'LineWidth', 1.8, 'DisplayName', sprintf('Ceiling (%s B)', cfg.ref_cond));
        colors_A = {[0.850 0.325 0.098], [0.929 0.694 0.125], [0.494 0.184 0.556]};
        for i = 1:length(cfg.group_A)
            c_idx = find(strcmp(cfg.all_conds, cfg.group_A{i}));
            if isempty(c_idx), continue; end
            col_idx = mod(i-1, length(colors_A)) + 1;
            errorbar(1:cfg.m, grp_mean_log_r(c_idx, :), grp_se_log_r(c_idx, :), '-s', ...
                'Color', colors_A{col_idx}, 'MarkerFaceColor', colors_A{col_idx}, ...
                'LineWidth', 2.5, 'MarkerSize', 8, 'DisplayName', clean_name(cfg.group_A{i}));
        end
        grid on; xlim([0.8, cfg.m + 0.2]); xticks(1:cfg.m); ylim([cp2_y_min, cp2_y_max]);
        xlabel('Spatial Direction Index', 'FontSize', 20); ylabel('log(r_i) \pm SEM', 'FontSize', 20);
        title(sprintf('Stimulus Delivered (%s)', cohort_disp), 'FontSize', 20, 'FontWeight', 'bold');
        legend('Location', 'best', 'FontSize', 14);

        nexttile; hold on; set(gca, 'FontSize', 18);
        yline(0, 'k--', 'LineWidth', 1.8, 'DisplayName', sprintf('Ceiling (%s B)', cfg.ref_cond));
        colors_B = {[0.466 0.674 0.188], [0.301 0.745 0.933], [0.494 0.184 0.556]};
        grpB_sub = intersect({'P2_2000', 'P3_missing'}, cfg.group_B, 'stable');
        for i = 1:length(grpB_sub)
            c_idx = find(strcmp(cfg.all_conds, grpB_sub{i}));
            if isempty(c_idx), continue; end
            col_idx = mod(i-1, length(colors_B)) + 1;
            errorbar(1:cfg.m, grp_mean_log_r(c_idx, :), grp_se_log_r(c_idx, :), '-s', ...
                'Color', colors_B{col_idx}, 'MarkerFaceColor', colors_B{col_idx}, ...
                'LineWidth', 2.5, 'MarkerSize', 8, 'DisplayName', clean_name(grpB_sub{i}));
        end
        grid on; xlim([0.8, cfg.m + 0.2]); xticks(1:cfg.m); ylim([cp2_y_min, cp2_y_max]);
        xlabel('Spatial Direction Index', 'FontSize', 20); ylabel('log(r_i) \pm SEM', 'FontSize', 20);
        title(sprintf('Stimulus Omitted / Delayed (%s)', cohort_disp), 'FontSize', 20, 'FontWeight', 'bold');
        legend('Location', 'best', 'FontSize', 14);
        sgtitle(sprintf('Subspace Redistribution: %s %s', band_name, cfg.ref_cond), 'FontSize', 24, 'FontWeight', 'bold');

        save_base_chk2 = fullfile(group_dir, sprintf('Checkpoint2_Redistribution_%s', g_name));
        try saveas(figChk2, [save_base_chk2, '.svg']); saveas(figChk2, [save_base_chk2, '.png']); catch, end
        close(figChk2);

        % -----------------------------------------------------------------
        % 1. HOMOSCEDASTICITY TEST & REPEATED-MEASURES ANOVA (CSV & TXT EXPORT)
        % -----------------------------------------------------------------
        iWin_traj = (t_centers >= 0.0 & t_centers <= 1.0);
        for dest = dest_list
            fprintf(dest, '\n--- FIGURE 3 HOMOSCEDASTICITY & RM-ANOVA [%s] ---\n', upper(band_name));
        end

        stat_dir_names  = cell(cfg.m, 1);
        stat_bartlett_p = zeros(cfg.m, 1);
        stat_homo_pass  = cell(cfg.m, 1);
        stat_rm_F       = zeros(cfg.m, 1);
        stat_rm_p       = zeros(cfg.m, 1);
        stat_rm_p_GG    = zeros(cfg.m, 1);

        stat_txt_path = fullfile(group_dir, sprintf('Figure3_Homoscedasticity_and_RMANOVA_%s.txt', band_name));
        stat_csv_path = fullfile(group_dir, sprintf('Figure3_Homoscedasticity_and_RMANOVA_%s.csv', band_name));
        fid_stat = fopen(stat_txt_path, 'w');

        if fid_stat > 0
            fprintf(fid_stat, '=========================================================================================================\n');
            fprintf(fid_stat, ' FIGURE 2 STATISTICAL REPORT: %s BAND (ACTIVE WINDOW: 0.0 to 1.0 s)\n', upper(band_name));
            fprintf(fid_stat, '=========================================================================================================\n\n');
        end

        for k = 1:cfg.m
            stat_dir_names{k} = sprintf('Xi_%d', k);
            Y_rm = squeeze(mean(subj_mean_traj(:, k, iWin_traj, curr_subjs), 3, 'omitnan'))';
            p_homo = vartestn(Y_rm, 'TestType', 'Bartlett', 'Display', 'off');
            stat_bartlett_p(k) = p_homo;

            if p_homo > 0.05
                stat_homo_pass{k} = 'Pass';
            else
                stat_homo_pass{k} = 'Violated';
            end

            t_rm = array2table(Y_rm, 'VariableNames', {'Cued', 'Unpred_500', 'Rand_500', 'Unpred_2000', 'Rand_Null'});
            WithinDesign = table((1:5)', 'VariableNames', {'Condition'});
            rm_model  = fitrm(t_rm, 'Cued-Rand_Null ~ 1', 'WithinDesign', WithinDesign);
            ranovatbl = ranova(rm_model);

            stat_rm_F(k)    = ranovatbl.F(1);
            stat_rm_p(k)    = ranovatbl.pValue(1);
            stat_rm_p_GG(k) = ranovatbl.pValueGG(1);

            for dest = dest_list
                fprintf(dest, 'Direction Xi_%d | Bartlett p = %.4f (%-8s) | RM-ANOVA F(4,%d) = %5.2f, p = %.4f (p_GG = %.4f)\n', ...
                    k, p_homo, stat_homo_pass{k}, ranovatbl.DF(2), stat_rm_F(k), stat_rm_p(k), stat_rm_p_GG(k));
            end

            if fid_stat > 0
                fprintf(fid_stat, '---------------------------------------------------------------------------------------------------------\n');
                fprintf(fid_stat, 'DIRECTION \\xi_%d:\n', k);
                fprintf(fid_stat, '  - Bartlett Homoscedasticity Test: p = %.5f (Assumption %s)\n', p_homo, stat_homo_pass{k});
                fprintf(fid_stat, '  - RM-ANOVA Main Effect of Condition: F(4, %d) = %.3f, p = %.5f\n', ...
                    ranovatbl.DF(2), stat_rm_F(k), stat_rm_p(k));
                fprintf(fid_stat, '  - Greenhouse-Geisser Adjusted p-value: p_GG = %.5f\n\n', stat_rm_p_GG(k));
            end
        end

        if fid_stat > 0
            fclose(fid_stat);
            fprintf('  -> Saved Statistical Text Report: %s\n', stat_txt_path);
        end

        T_stat_summary = table(stat_dir_names, stat_bartlett_p, stat_homo_pass, stat_rm_F, stat_rm_p, stat_rm_p_GG, ...
            'VariableNames', {'Direction', 'Bartlett_pValue', 'Homoscedasticity_Status', 'RMANOVA_F_Stat', 'RMANOVA_pValue', 'GreenhouseGeisser_pValue'});
        try
            writetable(T_stat_summary, stat_csv_path);
            fprintf('  -> Saved Statistical Summary Table (CSV): %s\n', stat_csv_path);
        catch
            warning('Could not write CSV to %s.', stat_csv_path);
        end


    end
end

if exist('fid_sum', 'var') && ~isempty(fid_sum) && fid_sum > 2
    try fclose(fid_sum); catch, end
end
dest_list = 1; % Enforce Command Window logging for all downstream sections
fprintf('\nAll Summary Tables printed and saved to: %s\n', summary_log_file);

if isempty(raw_num_sig)
    raw_num_sig = cfg.m;
end
num_sig = raw_num_sig;


%% =========================================================================
%% GENERATE PNAS TABLE 1: SUMMARY OF GAIN, GEOMETRY, TIMING & SUSTAINED SHARE
%% (PER-DIRECTION TWO-TAILED WILCOXON + BH-FDR ACROSS XI_1..XI_3; NO DIRECTION AVERAGING)
%% =========================================================================
if ~exist('raw_num_sig', 'var') || isempty(raw_num_sig)
    raw_num_sig = cfg.m;
end

fprintf('\n========================================================================================================================================\n');
fprintf(' PNAS TABLE 1: FREQUENCY-SPECIFIC DIVISION OF LABOR (PER-DIRECTION TWO-TAILED WILCOXON + BH-FDR ACROSS %d DIRECTIONS)\n', raw_num_sig);
fprintf('========================================================================================================================================\n');

% Fallback definition for clean_name if not already in memory
if ~exist('clean_name', 'var') || ~isa(clean_name, 'function_handle')
    clean_name = @(c) strrep(strrep(strrep(strrep(strrep(strrep(strrep(c, ...
        'BLT',        'Tactile-only'), ...
        'BLA',        'Auditory-only'), ...
        'P1',         'Cued'), ...
        'P2_500',     'Unpred. 500'), ...
        'P2_2000',    'Unpred. 2000'), ...
        'P3_500',     'Rand. 500'), ...
        'P3_missing', 'Rand. Null');
end

clean_band = @(b) strrep(strrep(b, 'BetaAlphaRatio', 'Beta/Alpha Ratio'), 'Broadband', 'Raw');

% Inline helper for Benjamini-Hochberg FDR across raw_num_sig directions
bh_fdr_vec = @(p_in) local_bh_fdr_vec(p_in);

t1_band = {}; t1_cond = {}; t1_gain = {}; t1_geom = {}; t1_lat = {}; t1_sust = {};

for b = 1:length(plot_bands)
    b_name = plot_bands{b};
    b_disp = clean_band(b_name);
    
    if isfield(conserved_dirs_by_band, b_name)
        b_dirs = conserved_dirs_by_band.(b_name);
    else
        b_dirs = 1:raw_num_sig;
    end
    n_b_dirs = length(b_dirs);
    
    G_mat  = aggregate_G.(b_name).cohort(1).subj_data;        % [5 x n_ret]
    LR_mat = aggregate_log_r.(b_name).cohort(1).subj_data;    % [5 x m x n_ret]
    LT_mat = aggregate_lat.(b_name).cohort(1).subj_dir_data;  % [5 x m x n_ret]
    SU_mat = aggregate_sust.(b_name).cohort(1).subj_dir_data; % [5 x m x n_ret]
    
    for c_i = 1:length(cfg.all_conds)
        c_str  = cfg.all_conds{c_i};
        c_disp = clean_name(c_str);
        
        % 1. Global Gain (G +/- SEM, two-tailed signrank p vs. Cued)
        g_vals = G_mat(c_i, :);
        g_ref  = G_mat(1, :);
        p_g    = 1.000;
        if c_i > 1
            vg = isfinite(g_vals) & isfinite(g_ref);
            if sum(vg) > 1
                p_g = signrank(g_vals(vg), g_ref(vg), 'tail', 'both');
            end
        end
        g_str = sprintf('%.2f +/- %.2f (p=%.3f)', ...
            mean(g_vals, 'omitnan'), std(g_vals, 0, 'omitnan') / sqrt(sum(isfinite(g_vals))), p_g);
        
        % 2. Geometry log(r_i) across b_dirs
        lr_means = nan(n_b_dirs, 1);
        p_lr     = ones(n_b_dirs, 1);
        for k_idx = 1:n_b_dirs
            k_d   = b_dirs(k_idx);
            d_vec = reshape(LR_mat(c_i, k_d, :), 1, []);
            d_vec = d_vec(isfinite(d_vec));
            lr_means(k_idx) = mean(d_vec, 'omitnan');
            if c_i > 1 && length(d_vec) > 1
                p_lr(k_idx) = signrank(d_vec, 0, 'tail', 'both');
            end
        end
        q_lr = bh_fdr_vec(p_lr);
        [min_p_lr, best_idx_lr] = min(p_lr);
        best_dir_lr = b_dirs(best_idx_lr);
        if c_i == 1
            if n_b_dirs == 1
                geom_str = '+0.00 (p=1.000, q=1.000)';
            else
                geom_str = '[+0.00, +0.00] (p=1.000, q=1.000)';
            end
        elseif n_b_dirs == 1
            geom_str = sprintf('%+.2f (p=%.3f @ Xi_%d, q=%.3f)', ...
                lr_means(1), min_p_lr, best_dir_lr, q_lr(best_idx_lr));
        else
            geom_str = sprintf('[%+.2f, %+.2f] (min p=%.3f @ Xi_%d, q=%.3f)', ...
                min(lr_means), max(lr_means), min_p_lr, best_dir_lr, q_lr(best_idx_lr));
        end
        
        % 3. Latency shift (ms) across b_dirs
        if ismember(c_str, {'P1', 'P2_500', 'P3_500'})
            lt_means = nan(n_b_dirs, 1);
            p_lt     = ones(n_b_dirs, 1);
            for k_idx = 1:n_b_dirs
                k_d   = b_dirs(k_idx);
                d_vec = reshape(LT_mat(c_i, k_d, :), 1, []);
                d_vec = d_vec(isfinite(d_vec));
                lt_means(k_idx) = mean(d_vec, 'omitnan');
                if c_i > 1 && length(d_vec) > 1
                    p_lt(k_idx) = signrank(d_vec, 0, 'tail', 'both');
                end
            end
            q_lt = bh_fdr_vec(p_lt);
            [min_p_lt, best_idx_lt] = min(p_lt);
            best_dir_lt = b_dirs(best_idx_lt);
            if c_i == 1
                if n_b_dirs == 1
                    lat_str = '+0.0 ms (p=1.000, q=1.000)';
                else
                    lat_str = '[+0.0, +0.0] ms (p=1.000, q=1.000)';
                end
            elseif n_b_dirs == 1
                lat_str = sprintf('%+.1f ms (p=%.3f @ Xi_%d, q=%.3f)', ...
                    lt_means(1), min_p_lt, best_dir_lt, q_lt(best_idx_lt));
            else
                lat_str = sprintf('[%+.1f, %+.1f] ms (min p=%.3f @ Xi_%d, q=%.3f)', ...
                    min(lt_means), max(lt_means), min_p_lt, best_dir_lt, q_lt(best_idx_lt));
            end
        else
            lat_str = 'N/A (Withheld)';
        end
        
        % 4. Sustained Share (%) across b_dirs
        su_means = nan(n_b_dirs, 1);
        p_su     = ones(n_b_dirs, 1);
        for k_idx = 1:n_b_dirs
            k_d     = b_dirs(k_idx);
            d_vec   = reshape(SU_mat(c_i, k_d, :), 1, []);
            ref_vec = reshape(SU_mat(1,   k_d, :), 1, []);
            su_means(k_idx) = mean(d_vec, 'omitnan');
            if c_i > 1
                vs = isfinite(d_vec) & isfinite(ref_vec);
                if sum(vs) > 1
                    p_su(k_idx) = signrank(d_vec(vs), ref_vec(vs), 'tail', 'both');
                end
            end
        end
        q_su = bh_fdr_vec(p_su);
        [min_p_su, best_idx_su] = min(p_su);
        best_dir_su = b_dirs(best_idx_su);
        if c_i == 1
            if n_b_dirs == 1
                sust_str = sprintf('%.2f%% (p=1.000, q=1.000)', su_means(1));
            else
                sust_str = sprintf('[%.2f, %.2f]%% (p=1.000, q=1.000)', min(su_means), max(su_means));
            end
        elseif n_b_dirs == 1
            sust_str = sprintf('%.2f%% (p=%.3f @ Xi_%d, q=%.3f)', ...
                su_means(1), min_p_su, best_dir_su, q_su(best_idx_su));
        else
            sust_str = sprintf('[%.2f, %.2f]%% (min p=%.3f @ Xi_%d, q=%.3f)', ...
                min(su_means), max(su_means), min_p_su, best_dir_su, q_su(best_idx_su));
        end
        
        t1_band{end+1,1} = b_disp; 
        t1_cond{end+1,1} = c_disp;
        t1_gain{end+1,1} = g_str;  
        t1_geom{end+1,1} = geom_str;
        t1_lat{end+1,1}  = lat_str; 
        t1_sust{end+1,1} = sust_str;
        
        fprintf('%-16s | %-12s | Gain: %-23s | Geom: %-44s | Lat: %-46s | Sust: %s\n', ...
            b_disp, c_disp, g_str, geom_str, lat_str, sust_str);
    end
end

Table1_PNAS = table(t1_band, t1_cond, t1_gain, t1_geom, t1_lat, t1_sust, ...
    'VariableNames', {'Band', 'Condition', 'Global_Gain_G', 'Geometry_LogR_Range', 'Delta_Latency_ms_Range', 'Sustained_Share_Pct_Range'});
writetable(Table1_PNAS, fullfile(output_path, 'Table1_PNAS_Division_of_Labor.csv'));
fprintf('  -> Successfully exported Per-Direction Table 1 to: %s\n', fullfile(output_path, 'Table1_PNAS_Division_of_Labor.csv'));

%% =========================================================================
%% SUPPLEMENTAL TABLE 2: PER-DIRECTION LOG VARIANCE RATIOS (log r_i, TWO-TAILED)
%% =========================================================================
m_dirs     = raw_num_sig; % Locked to 3 (Xi_1..Xi_3)
tail_label = 'TWO-TAILED';

fprintf('\n========================================================================================================================================\n');
fprintf(' SUPPLEMENTAL TABLE 2: PER-DIRECTION LOG VARIANCE RATIOS (log r_i +/- SEM) ACROSS XI_1..XI_%d (TWO-TAILED WILCOXON + BH-FDR)\n', m_dirs);
fprintf('========================================================================================================================================\n');

supp_bands = {'Raw', 'Alpha', 'Beta', 'BetaAlphaRatio'};
supp_band_labels = containers.Map( ...
    {'Raw', 'Alpha', 'Beta', 'BetaAlphaRatio'}, ...
    {'Broadband Raw', 'Alpha (8-12 Hz)', 'Beta (15-30 Hz)', 'Beta/Alpha Ratio'});

supp_conds = {'P2_500', 'P3_500', 'P2_2000', 'P3_missing'};
supp_cond_labels = containers.Map( ...
    {'P2_500', 'P3_500', 'P2_2000', 'P3_missing'}, ...
    {'Unpred 500', 'Rand 500', 'Unpred 2000', 'Rand Null'});

dir_headers = { ...
    'Xi_1_Anterior_Posterior', ...
    'Xi_2_Centroparietal', ...
    'Xi_3_Lateralized_Dipole', ...
    'Xi_4_Frontoparietal_Complex', ...
    'Xi_5_Higher_Order_Temporal'};
dir_headers = dir_headers(1:m_dirs);

st_band = {};
st_cond = {};
st_dirs = cell(0, m_dirs);

for b_i = 1:length(supp_bands)
    b_name = supp_bands{b_i};
    if ~isfield(aggregate_log_r, b_name), continue; end
    if isfield(conserved_dirs_by_band, b_name)
        b_dirs = conserved_dirs_by_band.(b_name);
    else
        b_dirs = 1:m_dirs;
    end
    n_b_dirs = length(b_dirs);

    LR_mat = aggregate_log_r.(b_name).cohort(1).subj_data; % [nConds x m x nSubjs]

    for c_i = 1:length(supp_conds)
        c_key = supp_conds{c_i};
        c_idx = find(strcmp(cfg.all_conds, c_key), 1);
        if isempty(c_idx), continue; end

        means_k = nan(1, m_dirs);
        sems_k  = nan(1, m_dirs);
        p_dirs  = ones(1, m_dirs);

        % 1. Compute mean, SEM, and TWO-TAILED Wilcoxon signed-rank p-value per direction
        for k = 1:m_dirs
            d_vec = squeeze(LR_mat(c_idx, k, :));
            d_vec = d_vec(~isnan(d_vec));
            n_sub = length(d_vec);

            means_k(k) = mean(d_vec, 'omitnan');
            sems_k(k)  = std(d_vec, 0, 'omitnan') / sqrt(n_sub);

            if n_sub > 1
                p_dirs(k) = signrank(d_vec, 0, 'tail', 'both');
            end
        end

        % 2. Benjamini-Hochberg FDR correction across the m_dirs directions within each condition
        [p_sort, sort_idx] = sort(p_dirs);
        q_sort = p_sort .* (m_dirs ./ (1:m_dirs));
        for k = (m_dirs - 1):-1:1
            q_sort(k) = min(q_sort(k), q_sort(k + 1));
        end
        q_dirs = ones(1, m_dirs);
        q_dirs(sort_idx) = min(1, q_sort);

        % 3. Format strings for each spatial direction column
        st_band{end+1, 1} = supp_band_labels(b_name);
        st_cond{end+1, 1} = supp_cond_labels(c_key);
        row_idx = length(st_band);

        row_print = sprintf('%-16s | %-11s', supp_band_labels(b_name), supp_cond_labels(c_key));
        for k = 1:m_dirs
            p_star = '';
            if p_dirs(k) < 0.001, p_star = '***';
            elseif p_dirs(k) < 0.01, p_star = '**';
            elseif p_dirs(k) < 0.05, p_star = '*';
            end

            q_star = '';
            if q_dirs(k) < 0.001, q_star = '***';
            elseif q_dirs(k) < 0.01, q_star = '**';
            elseif q_dirs(k) < 0.05, q_star = '*';
            end

            if ~ismember(k, b_dirs)
                cell_str = 'N/A (Not conserved)';
            else
                % Use p_dirs(k) and q_dirs(k) computed over b_dirs
                cell_str = sprintf('%+.3f +/- %.3f (p=%.3f%s, q=%.3f%s)', ...
                    means_k(k), sems_k(k), p_dirs(k), p_star, q_dirs(k), q_star);
            end
            st_dirs{row_idx, k} = cell_str;
            row_print = [row_print, sprintf(' | %-36s', cell_str)];
        end
        fprintf('%s\n', row_print);
    end
    fprintf('%s\n', repmat('-', 1, 32 + 39 * m_dirs));
end

% Convert to MATLAB Table and export to CSV & Excel
SuppTable_LogR = table(st_band, st_cond, 'VariableNames', {'Band', 'Condition'});
for k = 1:m_dirs
    SuppTable_LogR.(dir_headers{k}) = st_dirs(:, k);
end

csv_supp_path  = fullfile(output_path, sprintf('Supplemental_Table_2_PerDirection_LogR_%dD_%s.csv', m_dirs, lower(tail_label)));
xlsx_supp_path = fullfile(output_path, sprintf('Supplemental_Table_2_PerDirection_LogR_%dD_%s.xlsx', m_dirs, lower(tail_label)));

writetable(SuppTable_LogR, csv_supp_path);
try writetable(SuppTable_LogR, xlsx_supp_path); catch, end
fprintf('  -> Saved Per-Direction Log(r) Supplemental Table 2 to:\n     %s\n', csv_supp_path);

%% =========================================================================
%% BAYES FACTOR (BF01) FOR BETA GAIN (TWO-TAILED WILCOXON + JZS/BIC BF01)
%% =========================================================================
fprintf('\n--- BAYES FACTOR (BF_01, Evidence for Null Stability) IN BETA BAND ---\n');
G_beta_subjs = aggregate_G.Beta.cohort(1).subj_data; % [5 conds x 12 subjs]
n_s = size(G_beta_subjs, 2);
for c_i = 2:length(cfg.all_conds)
    diff_G = G_beta_subjs(c_i, :) - G_beta_subjs(1, :);
    [~, ~, ~, stats_t] = ttest(diff_G, 0);
    p_sr_2t = signrank(G_beta_subjs(c_i, :), G_beta_subjs(1, :), 'tail', 'both');
    % BIC / unit-information Bayes factor approximation for BF01 (Wagenmakers, 2007; Rouder et al., 2009)
    bf01_G = sqrt(n_s) * (1 + (stats_t.tstat^2) / (n_s - 1))^(-n_s / 2);
    fprintf('Beta Gain %-12s vs P1: Mean G = %.3f | 2-tailed signrank p = %.3f | t = %+.2f | BF_01 = %.2f\n', ...
        cfg.all_conds{c_i}, mean(G_beta_subjs(c_i, :)), p_sr_2t, stats_t.tstat, bf01_G);
end

%% =========================================================================
%% SUPPLEMENTAL TABLE 3: PER-CONDITION BAYES FACTORS (BF01) FOR BETA GAIN (TWO-TAILED)
%% =========================================================================
fprintf('\n=========================================================================================================\n');
fprintf(' SUPPLEMENTAL TABLE 3: PER-CONDITION BAYES FACTORS (BF_01) FOR BETA GAIN STABILITY (TWO-TAILED WILCOXON)\n');
fprintf('=========================================================================================================\n');

G_beta_subjs = aggregate_G.Beta.cohort(1).subj_data; % [5 conds x 12 subjs]
n_s = size(G_beta_subjs, 2);

supp_cond      = {};
supp_mean_gain = {};
supp_diff_gain = {};
supp_t_stat    = [];
supp_df        = [];
supp_p_sr_2t   = [];
supp_bf01      = [];
supp_evidence  = {};

for c_i = 2:length(cfg.all_conds)
    c_str  = cfg.all_conds{c_i};
    c_disp = clean_name(c_str);

    diff_G = G_beta_subjs(c_i, :) - G_beta_subjs(1, :);
    [~, ~, ~, stats_t] = ttest(diff_G, 0);

    % Two-tailed Wilcoxon signed-rank test vs. Cued (P1)
    p_sr_2t = signrank(G_beta_subjs(c_i, :), G_beta_subjs(1, :), 'tail', 'both');

    % JZS / Unit-information Bayes factor approximation for BF01 (Wagenmakers, 2007; Rouder et al., 2009)
    bf01_val = sqrt(n_s) * (1 + (stats_t.tstat^2) / (n_s - 1))^(-n_s / 2);

    % Classification based on Lee & Wagenmakers (2013)
    if bf01_val >= 3.0
        ev_str = 'Moderate evidence for H0 (Stability)';
    elseif bf01_val >= 1.0
        ev_str = 'Anecdotal evidence for H0 (Inconclusive)';
    else
        ev_str = 'Evidence favors H1 (Modulation)';
    end

    mean_g_str = sprintf('%.3f +/- %.3f', mean(G_beta_subjs(c_i, :)), std(G_beta_subjs(c_i, :))/sqrt(n_s));
    diff_g_str = sprintf('%+.3f +/- %.3f', mean(diff_G), std(diff_G)/sqrt(n_s));

    supp_cond{end+1, 1}      = c_disp;
    supp_mean_gain{end+1, 1} = mean_g_str;
    supp_diff_gain{end+1, 1} = diff_g_str;
    supp_t_stat(end+1, 1)    = round(stats_t.tstat, 2);
    supp_df(end+1, 1)        = n_s - 1;
    supp_p_sr_2t(end+1, 1)   = round(p_sr_2t, 3);
    supp_bf01(end+1, 1)      = round(bf01_val, 2);
    supp_evidence{end+1, 1}  = ev_str;

    fprintf('%-14s | Gain: %-18s | Diff: %-18s | t(%d) = %+.2f | p(2-tail)=%.3f | BF_01 = %4.2f | %s\n', ...
        c_disp, mean_g_str, diff_g_str, n_s-1, stats_t.tstat, p_sr_2t, bf01_val, ev_str);
end

Supp_Table_3 = table(supp_cond, supp_mean_gain, supp_diff_gain, supp_t_stat, supp_df, ...
    supp_p_sr_2t, supp_bf01, supp_evidence, ...
    'VariableNames', {'Condition', 'Beta_Gain_Mean_SEM', 'Delta_Gain_vs_Cued', 't_stat', 'df', ...
    'Wilcoxon_p_2tailed', 'Bayes_Factor_BF01', 'Evidence_Interpretation'});

csv_supp3 = fullfile(output_path, 'Supplemental_Table_3_Beta_Gain_BF01.csv');
writetable(Supp_Table_3, csv_supp3);
fprintf('  -> Successfully saved Supplemental Table 3 to: %s\n', csv_supp3);



%% =========================================================================
%% SINGLE-TRIAL POWER COVARIANCE (NO SUSTAINED) & FIGURE 5 (GAIN + GEOMETRY)
%% =========================================================================
fprintf('\n==================================================================================\n');
fprintf(' RUNNING SINGLE-TRIAL POWER COVARIANCE ANALYSIS (25 ms SMOOTHING, PURE CH-CH COV)\n');
fprintf('==================================================================================\n');

pow_bands      = {'AlphaPower', 'BetaPower'};
evoked_equiv   = {'Alpha', 'Beta'};
pow_titles     = {'Alpha Power (8–12 Hz)', 'Beta Power (15–30 Hz)'};
pow_short_lbls = {sprintf('Alpha Power\n(8–12 Hz)'), sprintf('Beta Power\n(15–30 Hz)')};

pow_results    = struct();
n_ret_pow      = length(valid_retained_subjs);
triu_mask_pow  = triu(true(n_ret_pow), 1);
n_perms_pow    = 5000;
alpha_cons_pow = 0.001;
min_sim_pow    = 0.40;

for b_p = 1:length(pow_bands)
    b_name   = pow_bands{b_p};
    cur_data = data_all_conds.(b_name);
    num_sub  = length(cur_data.(cfg.ref_cond));

    Xi_raw_p = nan(cfg.num_ch, cfg.m, num_sub);
    C_sub_p  = nan(cfg.num_ch, cfg.num_ch, num_sub);

    % 1. Half-A concatenated channel-channel covariance per subject
    for s = valid_retained_subjs
        rng(cfg.seed + s);
        X_concat_A = [];
        for c_p = 1:length(cfg.all_conds)
            c_pname = cfg.all_conds{c_p};
            raw_c   = cur_data.(c_pname){s};
            valid_c = find(~isnan(squeeze(raw_c(1, 1, :))));
            perm_c  = valid_c(randperm(length(valid_c)));
            n_h     = min(n_sub_half, floor(length(valid_c) / 2));

            % Average single-trial power across Half-A trials, then center over iWin
            pow_avg_A  = mean(raw_c(:, :, perm_c(1:n_h)), 3, 'omitnan');
            X_cA       = pow_avg_A(:, iWin);
            X_cA_cent  = X_cA - mean(X_cA, 2, 'omitnan');
            X_concat_A = [X_concat_A, X_cA_cent]; 
        end

        C_A = covCentered(X_concat_A, zeros(cfg.num_ch, 1));
        C_sub_p(:, :, s) = C_A / (trace(C_A) + eps);

        [V, D] = eig(C_A, 'vector');
        [~, ord] = sort(real(D), 'descend');
        Xi_raw_p(:, :, s) = real(V(:, ord(1:cfg.m)));
    end

    % 2. Hungarian (matchpairs) alignment against group mean covariance template
    C_grp_p = mean(C_sub_p(:, :, valid_retained_subjs), 3, 'omitnan');
    C_grp_p = (C_grp_p + C_grp_p') / 2;
    [V_tp, D_tp] = eig(C_grp_p, 'vector');
    [~, ord_tp]  = sort(real(D_tp), 'descend');
    Xi_tmpl_p    = real(V_tp(:, ord_tp(1:cfg.m)));

    ref_s = valid_retained_subjs(1);
    for k = 1:cfg.m
        if dot(Xi_tmpl_p(:, k), Xi_raw_p(:, k, ref_s)) < 0
            Xi_tmpl_p(:, k) = -Xi_tmpl_p(:, k);
        end
    end

    Xi_al_p = nan(size(Xi_raw_p));
    for s = valid_retained_subjs
        Xi_s   = Xi_raw_p(:, :, s);
        pairs  = matchpairs(1 - abs(Xi_tmpl_p' * Xi_s), 10);
        [~, o] = sort(pairs(:, 1), 'ascend');
        Xi_m   = Xi_s(:, pairs(o, 2)');
        for k = 1:cfg.m
            if dot(Xi_m(:, k), Xi_tmpl_p(:, k)) < 0
                Xi_m(:, k) = -Xi_m(:, k);
            end
        end
        Xi_al_p(:, :, s) = Xi_m;
    end

    % Group-average normalized spatial modes for topoplot visualization
    Xi_bar_p = mean(Xi_al_p(:, :, valid_retained_subjs), 3, 'omitnan');
    Xi_bar_p = Xi_bar_p ./ (vecnorm(Xi_bar_p) + eps);

    % 3. Cross-subject permutation test for conserved spatial directions
    true_sim_p = zeros(cfg.m, 1);
    for k = 1:cfg.m
        Uk = squeeze(Xi_al_p(:, k, valid_retained_subjs));
        Sk = abs(Uk' * Uk);
        true_sim_p(k) = mean(Sk(triu_mask_pow));
    end

    null_sim_p = zeros(cfg.m, n_perms_pow);
    Xi_ret_p   = Xi_raw_p(:, :, valid_retained_subjs);
    C_ret_p    = C_sub_p(:, :, valid_retained_subjs);

    rng(cfg.seed + 999);
    for p_idx = 1:n_perms_pow
        Xi_n_raw = zeros(cfg.num_ch, cfg.m, n_ret_pow);
        C_n_sum  = zeros(cfg.num_ch, cfg.num_ch);
        for idx_s = 1:n_ret_pow
            ch_perm = randperm(cfg.num_ch);
            Xi_n_raw(:, :, idx_s) = Xi_ret_p(ch_perm, :, idx_s);
            C_n_sum = C_n_sum + C_ret_p(ch_perm, ch_perm, idx_s);
        end
        C_n_m = (C_n_sum / n_ret_pow);
        C_n_m = (C_n_m + C_n_m') / 2;
        [Vn, Dn]  = eig(C_n_m, 'vector');
        [~, on]   = sort(real(Dn), 'descend');
        Xi_tmpl_n = real(Vn(:, on(1:cfg.m)));

        Xi_n_m = zeros(cfg.num_ch, cfg.m, n_ret_pow);
        for idx_s = 1:n_ret_pow
            Xs_n   = Xi_n_raw(:, :, idx_s);
            pn     = matchpairs(1 - abs(Xi_tmpl_n' * Xs_n), 10);
            [~,po] = sort(pn(:, 1), 'ascend');
            Xi_n_m(:, :, idx_s) = Xs_n(:, pn(po, 2)');
        end
        for k = 1:cfg.m
            Uk = squeeze(Xi_n_m(:, k, :));
            Sk = abs(Uk' * Uk);
            null_sim_p(k, p_idx) = mean(Sk(triu_mask_pow));
        end
    end

    p_vals_p = (1 + sum(null_sim_p >= true_sim_p, 2)) / (1 + n_perms_pow);
    cons_p   = find((p_vals_p < alpha_cons_pow) & (true_sim_p >= min_sim_pow))';
    if isempty(cons_p), cons_p = 1; end

    fprintf('\n[%s] Conserved directions: %s (sim = %s, p = %s)\n', ...
        upper(b_name), mat2str(cons_p), mat2str(round(true_sim_p', 3)), mat2str(round(p_vals_p', 4)));

    % 4. Split-half resampling: PURE channel-channel covariance (sustained dropped)
    G_sp_p    = nan(length(cfg.all_conds), cfg.nRep, num_sub);
    logr_sp_p = nan(length(cfg.all_conds), cfg.m, cfg.nRep, num_sub);

    for subj = valid_retained_subjs
        Xi_stable = Xi_al_p(:, :, subj);

        for rep = 1:cfg.nRep
            rng(cfg.seed + rep + subj * 1000);
            halfA_p = struct(); halfB_p = struct();
            X_cat_A = [];

            for c_p = 1:length(cfg.all_conds)
                cond_p   = cfg.all_conds{c_p};
                raw_cp   = cur_data.(cond_p){subj};
                valid_cp = find(~isnan(squeeze(raw_cp(1, 1, :))));
                perm_cp  = valid_cp(randperm(length(valid_cp)));
                n_sub    = min(n_sub_half, floor(length(valid_cp) / 2));

                halfA_p.(cond_p) = perm_cp(1:n_sub);
                halfB_p.(cond_p) = perm_cp(n_sub + (1:n_sub));

                pow_A   = mean(raw_cp(:, :, halfA_p.(cond_p)), 3, 'omitnan');
                X_cpA   = pow_A(:, iWin);
                X_cat_A = [X_cat_A, X_cpA - mean(X_cpA, 2, 'omitnan')]; %#ok<AGROW>
            end

            C_rep = covCentered(X_cat_A, zeros(cfg.num_ch, 1));
            [V, D] = eig(C_rep, 'vector');
            [~, o] = sort(real(D), 'descend');
            Xi_r0  = real(V(:, o(1:cfg.m)));

            pr = matchpairs(1 - abs(Xi_stable' * Xi_r0), 10);
            [~, po] = sort(pr(:, 1), 'ascend');
            Xi_rep  = Xi_r0(:, pr(po, 2)');
            for k = 1:cfg.m
                if dot(Xi_rep(:, k), Xi_stable(:, k)) < 0
                    Xi_rep(:, k) = -Xi_rep(:, k);
                end
            end

            % Held-out Half B of Cued (P1) — centered over iWin (no sustained component)
            pow_B  = mean(cur_data.(cfg.ref_cond){subj}(:, :, halfB_p.(cfg.ref_cond)), 3, 'omitnan');
            XB_d   = pow_B(:, iWin) - mean(pow_B(:, iWin), 2, 'omitnan');
            v_ceil = sum((Xi_rep' * XB_d).^2, 2) / T_win;
            V_ceil = sum(v_ceil(cons_p));

            for c = 1:length(cfg.all_conds)
                cond   = cfg.all_conds{c};
                pow_k  = mean(cur_data.(cond){subj}(:, :, halfB_p.(cond)), 3, 'omitnan');
                Xk_d   = pow_k(:, iWin) - mean(pow_k(:, iWin), 2, 'omitnan');

                v_k    = sum((Xi_rep' * Xk_d).^2, 2) / T_win;
                V_k    = sum(v_k(cons_p));
                G_sp_p(c, rep, subj)       = V_k / (V_ceil + eps);
                logr_sp_p(c, :, rep, subj) = log((v_k + eps) ./ (v_ceil + eps));
            end
        end
    end

    % Geometric mean across 50 split-half reps eliminates Jensen's ratio bias
    % so Gain (G) is mathematically consistent with log(r_1)
    G_subj_p    = exp(squeeze(mean(log(G_sp_p(:, :, valid_retained_subjs) + eps), 2, 'omitnan'))); % [5 x n_ret]
    logr_subj_p = squeeze(mean(logr_sp_p(:, :, :, valid_retained_subjs), 3, 'omitnan'));           % [5 x m x n_ret]

    pow_results.(b_name).G_subj     = G_subj_p;
    pow_results.(b_name).logr_subj  = logr_subj_p;
    pow_results.(b_name).cons_dirs  = cons_p;
    pow_results.(b_name).p_vals     = p_vals_p;
    pow_results.(b_name).true_sim   = true_sim_p;
    pow_results.(b_name).Xi_aligned = Xi_al_p;
    pow_results.(b_name).Xi_bar     = Xi_bar_p;

    % Print concise Command Window summary
    m_show = min(3, cfg.m);
    fprintf('  Condition    | Gain (G +/- SEM)          | log(r_1..%d) [min 2-tail p, BH q]\n', m_show);
    fprintf('  -------------------------------------------------------------------------------\n');
    for c_i = 1:length(cfg.all_conds)
        g_v = G_subj_p(c_i, :);
        p_g = 1.0;
        if c_i > 1, p_g = signrank(g_v, G_subj_p(1, :), 'tail', 'both'); end
        p_lr = ones(1, m_show); m_lr = zeros(1, m_show);
        for k = 1:m_show
            dv = squeeze(logr_subj_p(c_i, k, :));
            m_lr(k) = mean(dv, 'omitnan');
            if c_i > 1, p_lr(k) = signrank(dv, 0, 'tail', 'both'); end
        end
        q_lr = local_bh_fdr_vec(p_lr);
        [mp, bi] = min(p_lr);
        fprintf('  %-12s | %.2f +/- %.2f (p=%.3f)    | [%+.2f, %+.2f] (min p=%.3f @ Xi_%d, q=%.3f)\n', ...
            clean_name(cfg.all_conds{c_i}), mean(g_v,'omitnan'), std(g_v,0,'omitnan')/sqrt(n_ret_pow), ...
            p_g, min(m_lr), max(m_lr), mp, bi, q_lr(bi));
    end
end

save(fullfile(output_path, 'SingleTrialPower_25ms_Results.mat'), 'pow_results', 'valid_retained_subjs');


%% SAVE CONSOLIDATED FIGURE WORKSPACE & CALL MODULAR FIGURE SCRIPTS
%% =========================================================================
fig_data = struct();
fig_data.cfg                    = cfg;
fig_data.output_path            = output_path;
fig_data.time_s                 = time_s;
fig_data.t_centers              = t_centers;
fig_data.chan_c3                = chan_c3;
fig_data.chanlocs               = EEG.chanlocs;
fig_data.valid_retained_subjs   = valid_retained_subjs;
fig_data.subj_group_names       = subj_group_names;
fig_data.fig_tags               = fig_tags;
fig_data.bands_to_process       = bands_to_process;
fig_data.conserved_dirs_by_band = conserved_dirs_by_band;
fig_data.raw_conserved_dirs     = raw_conserved_dirs;
fig_data.raw_num_sig            = raw_num_sig;
fig_data.num_sig                = num_sig;
fig_data.alpha_cons             = alpha_cons;
fig_data.min_sim_cons           = min_sim_cons;
fig_data.aggregate_spectra      = aggregate_spectra;
fig_data.aggregate_log_r        = aggregate_log_r;
fig_data.aggregate_G            = aggregate_G;
fig_data.aggregate_lat          = aggregate_lat;
fig_data.aggregate_sust         = aggregate_sust;
fig_data.data_all_conds         = data_all_conds;
fig_data.pow_results            = pow_results;

fig_data_file = fullfile(output_path, 'manuscript_figure_data.mat');
save(fig_data_file, 'fig_data', '-v7.3');
fprintf('\nSaved consolidated figure workspace to: %s\n', fig_data_file);

if run_manuscript_figures
    fprintf('\n======================================================\n');
    fprintf(' GENERATING ALL MANUSCRIPT & SUPPLEMENTAL FIGURES\n');
    fprintf('======================================================\n');
    plot_figure_1(fig_data);
    plot_figure_2(fig_data);
    plot_figure_3(fig_data);
    plot_figure_4(fig_data);
    plot_supp_figure_2(fig_data);
    plot_figure_5(fig_data);
    fprintf('\nAll manuscript figures generated successfully.\n');
end


%% =========================================================================
%% LOCAL HELPER FUNCTIONS FOR FIGURE 1B WILCOXON BARS
%% =========================================================================
function ratio_erp = local_compute_evoked_ratio(erp_a, erp_b, smooth_win)
% Safely computes the smoothed Hilbert envelope ratio [nc x nt] without NaN propagation
erp_a_clean = double(erp_a);
erp_b_clean = double(erp_b);
erp_a_clean(~isfinite(erp_a_clean)) = 0;
erp_b_clean(~isfinite(erp_b_clean)) = 0;

% Hilbert transform operates down columns (time = dim 1 after transpose)
env_a = abs(hilbert(erp_a_clean')); % [nt x nc]
env_b = abs(hilbert(erp_b_clean')); % [nt x nc]

% Zero-phase moving-average smoothing (NaN-safe)
env_a_sm = movmean(env_a, smooth_win, 1, 'omitnan');
env_b_sm = movmean(env_b, smooth_win, 1, 'omitnan');

% Robust floor to prevent 0/0 = NaN or Inf spikes
denom_floor = max(eps, 1e-6 * median(env_a_sm(:), 'omitnan'));
ratio_erp   = (env_b_sm ./ (env_a_sm + denom_floor))'; % Back to [nc x nt]
end


function [num_factors, map_values] = local_velicer_map(data)
% LOCAL_VELICER_MAP Determines the number of factors to retain using Velicer's (1976) MAP test.
%   data: [n_observations x p_channels] matrix

data = double(data);
data = data(all(isfinite(data), 2), :); % Drop any rows with NaN/Inf

R = corrcoef(data);
R = (R + R') / 2; % Enforce exact symmetry
p = size(R, 1);

[V, D] = eig(R);
[evals, idx] = sort(real(diag(D)), 'descend');
V = real(V(:, idx));
evals = max(evals, 0);

% Principal component loading matrix A = V * sqrt(D)
A = V * diag(sqrt(evals));

map_values = nan(p, 1);

% Step 0: Average squared off-diagonal correlation (0 factors partialled out)
R0 = R - diag(diag(R));
map_values(1) = sum(R0(:).^2) / (p * (p - 1));

% Steps 1 to p-1: Partial out m components
for m = 1:(p - 1)
    A_m = A(:, 1:m);
    C_star = R - (A_m * A_m');
    d = real(diag(C_star));

    % Stop if residual variance hits machine precision (e.g., rank-31 average-referenced EEG)
    if any(d <= 1e-8)
        break;
    end

    inv_sqrt_d = diag(1 ./ sqrt(d));
    R_star = inv_sqrt_d * C_star * inv_sqrt_d;
    R_star = R_star - diag(diag(R_star)); % Zero out diagonal
    map_values(m + 1) = sum(R_star(:).^2) / (p * (p - 1));
end

[~, min_idx] = min(map_values, [], 'omitnan');
num_factors = max(1, min_idx - 1); % Convert 1-based index back to 0-based factor count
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

function ratio_2D = local_compute_trial_ratio_2d(X_alpha_2D, X_beta_2D, smooth_win)
% Computes the per-trial smoothed Hilbert envelope ratio Beta/Alpha.
% Inputs: X_alpha_2D, X_beta_2D of size [nt x (nc * ntr)] (finite doubles).
env_a = abs(hilbert(double(X_alpha_2D)));
env_b = abs(hilbert(double(X_beta_2D)));

% Zero-phase moving-average smoothing along time (dim 1)
env_a_sm = movmean(env_a, smooth_win, 1, 'omitnan');
env_b_sm = movmean(env_b, smooth_win, 1, 'omitnan');

% Stronger floor (1e-3 of median) prevents single-trial alpha dips from creating huge ratio spikes
denom_floor = max(eps, 1e-3 * median(env_a_sm(:), 'omitnan'));
ratio_2D    = env_b_sm ./ (env_a_sm + denom_floor);
end
