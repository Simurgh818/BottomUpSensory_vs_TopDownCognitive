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
smooth_win_pow = max(1, round(0.025 * fs));   % 25 ms smoothing kernel for single-trial Alpha/Beta power
smoothing_kernel = ones(smooth_win, 1) / smooth_win;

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

        % Restore NaN mask after filtering / Hilbert transform
        X_alpha_2D(nan_mask) = NaN;
        X_beta_2D(nan_mask)  = NaN;
        ratio_2D(nan_mask)   = NaN;

        data_all_conds.Alpha.(c_name){s}          = permute(reshape(X_alpha_2D, nt, nc, ntr), [2, 1, 3]);
        data_all_conds.Beta.(c_name){s}           = permute(reshape(X_beta_2D,  nt, nc, ntr), [2, 1, 3]);
        data_all_conds.BetaAlphaRatio.(c_name){s} = permute(reshape(ratio_2D,   nt, nc, ntr), [2, 1, 3]);
    end
end
disp('Zero-phase Alpha and Beta filtering complete (Beta/Alpha Ratio will be computed from trial-averaged ERPs).');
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
active_conds = {'P2_500', 'P3_500'};
dx_offset    = [-0.18, +0.18]; % Horizontal offset for Unpred. 500 (left) and Rand. 500 (right)
violin_hw    = 0.14;           % Half-width of each individual violin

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
    % Axes ticks increased by +15 pt (18 -> 33 pt)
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
            pts_12 = pts_12(~isnan(pts_12));
            if isempty(pts_12), continue; end

            % Draw Smooth Symmetric Violin Envelope
            if length(pts_12) > 2 && std(pts_12) > 0
                y_min_v = max(-148, min(pts_12) - 10);
                y_max_v = min( 148, max(pts_12) + 10);
                y_grid  = linspace(y_min_v, y_max_v, 100);
                [f_dens, y_eval_v] = ksdensity(pts_12, y_grid);
                if max(f_dens) > 0
                    f_norm = (f_dens / max(f_dens)) * violin_hw;
                    h_patch = fill(ax, [x_pos - f_norm, fliplr(x_pos + f_norm)], ...
                        [y_eval_v, fliplr(y_eval_v)], col_c, ...
                        'FaceAlpha', 0.28, 'EdgeColor', col_c, 'LineWidth', 1.4, ...
                        'DisplayName', clean_name(c_key));
                    if k == 1, h_cond_lgd(i) = h_patch; else, h_patch.HandleVisibility = 'off'; end
                end
            end

            % Overlay 12 Subject Points Inside the Violin
            rng(100 * b + 10 * k + i);
            x_jit = x_pos + (rand(size(pts_12)) - 0.5) * (violin_hw * 0.85);
            h_sc = scatter(ax, x_jit, pts_12, 38, col_c, 'filled', ...
                'MarkerFaceAlpha', 0.78, 'MarkerEdgeColor', 'k', 'LineWidth', 0.5, ...
                'DisplayName', clean_name(c_key));
            if k == 1 && ~isgraphics(h_cond_lgd(i))
                h_cond_lgd(i) = h_sc;
            else
                h_sc.HandleVisibility = 'off';
            end

            % Mean & SEM Bars
            m_val  = mean(pts_12, 'omitnan');
            se_val = std(pts_12, 0, 'omitnan') / sqrt(length(pts_12));
            plot(ax, [x_pos - violin_hw*0.75, x_pos + violin_hw*0.75], [m_val, m_val], ...
                'k-', 'LineWidth', 2.8, 'HandleVisibility', 'off');
            errorbar(ax, x_pos, m_val, se_val, 'k', 'LineStyle', 'none', ...
                'LineWidth', 1.8, 'CapSize', 4, 'HandleVisibility', 'off');

            % Two-tailed Wilcoxon Signed-Rank Test vs. 0 ms
            p_val = signrank(pts_12, 0, 'tail', 'both');

            if p_val < 0.05
                star = '*'; if p_val < 0.01, star = '**'; end; if p_val < 0.001, star = '***'; end
                by_base  = 120 + (i - 1) * 11;
                by_tick  = by_base - 8;
                bx_left  = x_pos - violin_hw * 0.95;
                bx_right = x_pos + violin_hw * 0.95;

                plot(ax, [bx_left, bx_left, bx_right, bx_right], ...
                    [by_tick, by_base, by_base, by_tick], ...
                    'k-', 'LineWidth', 2.5, 'HandleVisibility', 'off');
                text(ax, x_pos, by_base + 1, star, 'FontSize', 41, 'FontWeight', 'bold', ...
                    'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Color', 'k');
            end
        end
    end

    xlim(ax, [0.4, raw_num_sig + 0.6]); ylim(ax, [-150, 150]);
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
        % Dock to tiledlayout east so Panel 4 stays the same width as Panels 1-3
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

%% =========================================================================
%% MANUSCRIPT FIGURE 4A: UNIFIED SUBSPACE REDISTRIBUTION GEOMETRY log(r)
%% (3x2 GRID: RAW [ROW 1], ALPHA [ROW 2], BETA [ROW 3] | m = 3 DIRECTIONS)
%% =========================================================================
fprintf('\nGenerating Unified Manuscript Figure 4A: log(r) Subspace Redistribution (Raw, Alpha, Beta)...\n');

bands_4a       = {'Raw', 'Alpha', 'Beta'};
band_titles_4a = {'Broadband Raw', 'Alpha (8–12 Hz)', 'Beta (15–30 Hz)'};

% --- 1. COMPUTE SYNCHRONIZED Y-LIMITS ACROSS ALL THREE BANDS ---
all_y_4a = [];
for g_chk = 1:length(subj_group_names)
    for b_chk = bands_4a
        b_name = b_chk{1};
        if isfield(aggregate_log_r, b_name) && length(aggregate_log_r.(b_name).cohort) >= g_chk
            m_val  = aggregate_log_r.(b_name).cohort(g_chk).mean(:, 1:raw_num_sig);
            se_val = aggregate_log_r.(b_name).cohort(g_chk).se(:, 1:raw_num_sig);
            all_y_4a = [all_y_4a; m_val(:) + se_val(:); m_val(:) - se_val(:)];
        end
    end
end
if isempty(all_y_4a) || all(isnan(all_y_4a(:))), all_y_4a = [-1.5, 1.5]; end
global_4a_ymin = min(-0.6, floor(min(all_y_4a(:), [], 'omitnan') * 1.15 * 2) / 2);
global_4a_ymax = max( 0.6, ceil(max(all_y_4a(:),  [], 'omitnan') * 1.15 * 2) / 2);
star_offset = (global_4a_ymax - global_4a_ymin) * 0.035;

for g = 1:length(subj_group_names)
    cohort_str = strrep(subj_group_names{g}, '_', ' ');

    % Canvas sized for 3 rows x 2 columns (1650 px wide x 1400 px tall)
    fig4A_comb = figure('Position', [100, 40, 1650, 1400], ...
        'Name', sprintf('Figure 4A: Unified Subspace Redistribution — %s', cohort_str), ...
        'Color', 'w', 'Visible', 'off');
    tiledlayout(3, 2, 'TileSpacing', 'compact', 'Padding', 'normal');

    for r_idx = 1:3
        b_name  = bands_4a{r_idx};
        b_title = band_titles_4a{r_idx};

        has_band_data = isfield(aggregate_log_r, b_name) && length(aggregate_log_r.(b_name).cohort) >= g;
        if has_band_data
            grp_m  = aggregate_log_r.(b_name).cohort(g).mean;
            grp_se = aggregate_log_r.(b_name).cohort(g).se;
        end

        % =================================================================
        % COLUMN 1: STIMULUS DELIVERED (Unpred. 500 vs. Rand. 500)
        % =================================================================
        ax_del = nexttile; hold(ax_del, 'on');
        set(ax_del, 'FontSize', 20, 'FontWeight', 'bold', 'LineWidth', 1.5, 'TickDir', 'out', 'Color', 'w');
        yline(ax_del, 0, 'k-', 'LineWidth', 2, 'HandleVisibility', 'off');

        if has_band_data
            for i = 1:length(cfg.group_A)
                c_key = cfg.group_A{i};
                c_idx = find(strcmp(cfg.all_conds, c_key));
                if isempty(c_idx), continue; end

                x_jitter = (1:raw_num_sig) + (i - 1.5) * 0.12;
                col_c    = cond_colors(c_key);

                errorbar(ax_del, x_jitter, grp_m(c_idx, 1:raw_num_sig), grp_se(c_idx, 1:raw_num_sig), ...
                    'LineStyle', '-', 'Marker', 'o', 'Color', col_c, 'LineWidth', 2.8, ...
                    'MarkerSize', 10, 'MarkerFaceColor', col_c, 'DisplayName', clean_name(c_key));

                % Subject-level TWO-TAILED Wilcoxon Signed-Rank Test vs. 0 (Cued baseline)
                if isfield(aggregate_log_r.(b_name).cohort(g), 'subj_data')
                    s_data = aggregate_log_r.(b_name).cohort(g).subj_data;
                    p_dirs = ones(1, num_sig);
                    for k = 1:num_sig
                        dist = squeeze(s_data(c_idx, k, :));
                        dist = dist(~isnan(dist));
                        if length(dist) > 1
                            p_dirs(k) = signrank(dist, 0, 'tail', 'both');
                        end
                    end

                    % Benjamini-Hochberg FDR across the num_sig = 3 directions
                    [p_sort, sort_idx] = sort(p_dirs);
                    q_sort = p_sort .* (num_sig ./ (1:num_sig));
                    for k = (num_sig - 1):-1:1
                        q_sort(k) = min(q_sort(k), q_sort(k + 1));
                    end
                    q_dirs = ones(1, num_sig);
                    q_dirs(sort_idx) = min(1, q_sort);

                    % Choose p_dirs(k) for uncorrected stars, or q_dirs(k) for FDR-corrected stars:
                    for k = 1:num_sig
                        stat_val = p_dirs(k); % <--- Change to q_dirs(k) if you want FDR-corrected asterisks
                        if stat_val < 0.05
                            star = '*'; if stat_val < 0.01, star = '**'; end; if stat_val < 0.001, star = '***'; end
                            y_pos = grp_m(c_idx, k) + sign(grp_m(c_idx, k) + eps) * (grp_se(c_idx, k) + star_offset);
                            v_align = 'bottom'; if grp_m(c_idx, k) < 0, v_align = 'top'; end
                            text(ax_del, x_jitter(k), y_pos, star, 'Color', 'k', 'FontSize', 22, ...
                                'FontWeight', 'bold', 'HorizontalAlignment', 'center', 'VerticalAlignment', v_align);
                        end
                    end
                end
            end
        end

        grid(ax_del, 'on'); xlim(ax_del, [0.5, raw_num_sig + 0.5]); xticks(ax_del, 1:raw_num_sig);
        ylim(ax_del, [global_4a_ymin, global_4a_ymax]);
        ylabel(ax_del, 'log(r_i) \pm SEM', 'FontSize', 22, 'FontWeight', 'bold');
        title(ax_del, sprintf('%s — Delivered', b_title), 'FontSize', 21, 'FontWeight', 'bold');

        if r_idx == 1
            legend(ax_del, 'Location', 'best', 'Box', 'on', 'FontSize', 15);
        end
        if r_idx < 3
            xticklabels(ax_del, {});
        else
            xticklabels(ax_del, arrayfun(@(d) sprintf('\\xi_%d', d), 1:raw_num_sig, 'UniformOutput', false));
            xlabel(ax_del, 'Spatial Direction', 'FontSize', 22, 'FontWeight', 'bold');
        end

        % =================================================================
        % COLUMN 2: STIMULUS OMITTED / DELAYED (Unpred. 2000 vs. Rand. Null)
        % =================================================================
        ax_om = nexttile; hold(ax_om, 'on');
        set(ax_om, 'FontSize', 20, 'FontWeight', 'bold', 'LineWidth', 1.5, 'TickDir', 'out', 'Color', 'w');
        yline(ax_om, 0, 'k-', 'LineWidth', 2, 'HandleVisibility', 'off');

        if has_band_data
            for i = 1:length(cfg.group_B)
                c_key = cfg.group_B{i};
                c_idx = find(strcmp(cfg.all_conds, c_key));
                if isempty(c_idx), continue; end

                x_jitter = (1:raw_num_sig) + (i - 1.5) * 0.12;
                col_c    = cond_colors(c_key);

                errorbar(ax_om, x_jitter, grp_m(c_idx, 1:raw_num_sig), grp_se(c_idx, 1:raw_num_sig), ...
                    'LineStyle', '-', 'Marker', 's', 'Color', col_c, 'LineWidth', 2.8, ...
                    'MarkerSize', 10, 'MarkerFaceColor', col_c, 'DisplayName', clean_name(c_key));

                % Subject-level TWO-TAILED Wilcoxon Signed-Rank Test vs. 0 (Cued baseline)
                if isfield(aggregate_log_r.(b_name).cohort(g), 'subj_data')
                    s_data = aggregate_log_r.(b_name).cohort(g).subj_data;
                    p_dirs = ones(1, num_sig);
                    for k = 1:num_sig
                        dist = squeeze(s_data(c_idx, k, :));
                        dist = dist(~isnan(dist));
                        if length(dist) > 1
                            p_dirs(k) = signrank(dist, 0, 'tail', 'both');
                        end
                    end

                    % Benjamini-Hochberg FDR across the num_sig = 3 directions
                    [p_sort, sort_idx] = sort(p_dirs);
                    q_sort = p_sort .* (num_sig ./ (1:num_sig));
                    for k = (num_sig - 1):-1:1
                        q_sort(k) = min(q_sort(k), q_sort(k + 1));
                    end
                    q_dirs = ones(1, num_sig);
                    q_dirs(sort_idx) = min(1, q_sort);

                    % Choose p_dirs(k) for uncorrected stars, or q_dirs(k) for FDR-corrected stars:
                    for k = 1:num_sig
                        stat_val = p_dirs(k); % <--- Change to q_dirs(k) if you want FDR-corrected asterisks
                        if stat_val < 0.05
                            star = '*'; if stat_val < 0.01, star = '**'; end; if stat_val < 0.001, star = '***'; end
                            y_pos = grp_m(c_idx, k) + sign(grp_m(c_idx, k) + eps) * (grp_se(c_idx, k) + star_offset);
                            v_align = 'bottom'; if grp_m(c_idx, k) < 0, v_align = 'top'; end
                            text(ax_om, x_jitter(k), y_pos, star, 'Color', 'k', 'FontSize', 22, ...
                                'FontWeight', 'bold', 'HorizontalAlignment', 'center', 'VerticalAlignment', v_align);
                        end
                    end
                end
            end
        end

        grid(ax_om, 'on'); xlim(ax_om, [0.5, raw_num_sig + 0.5]); xticks(ax_om, 1:raw_num_sig);
        ylim(ax_om, [global_4a_ymin, global_4a_ymax]);
        title(ax_om, sprintf('%s — Omitted / Delayed', b_title), 'FontSize', 21, 'FontWeight', 'bold');

        if r_idx == 1
            legend(ax_om, 'Location', 'best', 'Box', 'on', 'FontSize', 15);
        end
        if r_idx < 3
            xticklabels(ax_om, {});
        else
            xticklabels(ax_om, arrayfun(@(d) sprintf('\\xi_%d', d), 1:raw_num_sig, 'UniformOutput', false));
            xlabel(ax_om, 'Spatial Direction', 'FontSize', 22, 'FontWeight', 'bold');
        end
    end

    set(fig4A_comb, 'Color', 'w', 'InvertHardcopy', 'off');

    save_file_4a = fullfile(output_path, sprintf('Figure_4A_Unified_LogR_%s', fig_tags{g}));
    try
        exportgraphics(fig4A_comb, [save_file_4a, '.png'], 'Resolution', 600, 'BackgroundColor', 'white');
        saveas(fig4A_comb, [save_file_4a, '.svg']);
        fprintf('  -> Successfully saved Unified Figure 4A: %s\n', [save_file_4a, '.png']);
    catch
        saveas(fig4A_comb, [save_file_4a, '.png']);
    end
    close(fig4A_comb);
end

%% =========================================================================
%% MANUSCRIPT FIGURE 4A: UNIFIED SUBSPACE REDISTRIBUTION GEOMETRY log(r) VIOLINS
%% (3x2 GRID: RAW [ROW 1], ALPHA [ROW 2], BETA [ROW 3] | TOP BRACKETS + STARS)
%% =========================================================================
fprintf('\nGenerating Unified Manuscript Figure 4A: log(r) Subspace Redistribution Violins (Top Brackets)...\n');

bands_4a       = {'Raw', 'Alpha', 'Beta'};
band_titles_4a = {'Broadband Raw', 'Alpha (8–12 Hz)', 'Beta (15–30 Hz)'};
if ~exist('raw_num_sig', 'var') || isempty(raw_num_sig), raw_num_sig = 3; end
num_sig = raw_num_sig;

% --- 1. COMPUTE SYNCHRONIZED Y-LIMITS WITH HEADROOM FOR TOP BRACKETS ---
all_y_4a = [];
for g_chk = 1:length(subj_group_names)
    for b_chk = bands_4a
        b_name = b_chk{1};
        if isfield(aggregate_log_r, b_name) && length(aggregate_log_r.(b_name).cohort) >= g_chk
            if isfield(aggregate_log_r.(b_name).cohort(g_chk), 'subj_data')
                s_mat = aggregate_log_r.(b_name).cohort(g_chk).subj_data(:, 1:raw_num_sig, :);
                all_y_4a = [all_y_4a; s_mat(:)]; %#ok<AGROW>
            else
                m_val  = aggregate_log_r.(b_name).cohort(g_chk).mean(:, 1:raw_num_sig);
                se_val = aggregate_log_r.(b_name).cohort(g_chk).se(:, 1:raw_num_sig);
                all_y_4a = [all_y_4a; m_val(:) + se_val(:); m_val(:) - se_val(:)]; %#ok<AGROW>
            end
        end
    end
end
all_y_4a = all_y_4a(isfinite(all_y_4a));
if isempty(all_y_4a), all_y_4a = [-1.0, 1.0]; end
global_4a_ymin = min(-2.1, floor(min(all_y_4a) * 1.15 * 2) / 2);
global_4a_ymax = max( 1.45, ceil(max(all_y_4a) * 1.25 * 2) / 2); % Headroom up to 1.45 for top brackets

dx_offset_4a = [-0.18, +0.18]; % Horizontal offsets for condition 1 (left) and condition 2 (right)
violin_hw_4a = 0.14;           % Half-width of each individual violin

for g = 1:length(subj_group_names)
    cohort_str = strrep(subj_group_names{g}, '_', ' ');

    % Canvas sized for 3 rows x 2 columns (1650 px wide x 1400 px tall)
    fig4A_comb = figure('Position', [100, 40, 1750, 1400], ...
        'Name', sprintf('Figure 4A: Unified Subspace Redistribution Violins — %s', cohort_str), ...
        'Color', 'w', 'Visible', 'off');
    tiledlayout(3, 2, 'TileSpacing', 'compact', 'Padding', 'normal');

    for r_idx = 1:3
        b_name  = bands_4a{r_idx};
        b_title = band_titles_4a{r_idx};
        has_band_data = isfield(aggregate_log_r, b_name) && ...
            length(aggregate_log_r.(b_name).cohort) >= g && ...
            isfield(aggregate_log_r.(b_name).cohort(g), 'subj_data');
        if has_band_data
            s_data = aggregate_log_r.(b_name).cohort(g).subj_data; % [nConds x m x nSubjs]
        end

        for col_idx = 1:2
            if col_idx == 1
                cond_group  = cfg.group_A; % {'P2_500', 'P3_500'}
                panel_label = sprintf('%s — Delivered', b_title);
            else
                cond_group  = cfg.group_B; % {'P2_2000', 'P3_missing'}
                panel_label = sprintf('%s — Omitted / Delayed', b_title);
            end

            ax_curr = nexttile; hold(ax_curr, 'on');
            set(ax_curr, 'FontSize', 20, 'FontWeight', 'bold', 'LineWidth', 1.5, 'TickDir', 'out', 'Color', 'w');

            % Cued reference line (log(r) = 0)
            h_base_4a = yline(ax_curr, 0, 'k--', 'LineWidth', 2.0, 'DisplayName', 'Cued Baseline (0)');

            % Subtle vertical dividers between spatial directions
            for k_div = 1:(raw_num_sig - 1)
                xline(ax_curr, k_div + 0.5, ':', 'Color', [0.82 0.82 0.82], 'LineWidth', 1.2, 'HandleVisibility', 'off');
            end

            h_lgd_4a = gobjects(1, length(cond_group));

            if has_band_data
                for i = 1:length(cond_group)
                    c_key = cond_group{i};
                    c_idx = find(strcmp(cfg.all_conds, c_key));
                    if isempty(c_idx), continue; end
                    col_c = cond_colors(c_key);

                    p_dirs   = ones(1, raw_num_sig);
                    y_top_k  = zeros(1, raw_num_sig);

                    for k = 1:raw_num_sig
                        x_pos = k + dx_offset_4a(i);
                        pts   = squeeze(s_data(c_idx, k, :));
                        pts   = pts(isfinite(pts));
                        if isempty(pts), continue; end

                        m_val  = mean(pts, 'omitnan');
                        se_val = std(pts, 0, 'omitnan') / sqrt(length(pts));
                        y_top_k(k) = max(pts);

                        % 1. Draw Smooth Symmetric Violin Envelope
                        if length(pts) > 2 && std(pts) > 1e-4
                            [f_dens, y_eval_v] = ksdensity(pts);
                            % Keep violin top below bracket zone (1.15)
                            valid_v  = (y_eval_v >= global_4a_ymin * 0.96) & (y_eval_v <= 1.12);
                            f_dens   = f_dens(valid_v);
                            y_eval_v = y_eval_v(valid_v);

                            if ~isempty(f_dens) && max(f_dens) > 0
                                f_norm = (f_dens / max(f_dens)) * violin_hw_4a;
                                h_patch = fill(ax_curr, [x_pos - f_norm, fliplr(x_pos + f_norm)], ...
                                    [y_eval_v, fliplr(y_eval_v)], col_c, ...
                                    'FaceAlpha', 0.28, 'EdgeColor', col_c, 'LineWidth', 1.4, ...
                                    'DisplayName', clean_name(c_key));
                                vis_env = y_eval_v(f_norm > 0.05 * violin_hw_4a);
                                if ~isempty(vis_env)
                                    y_top_k(k) = max(y_top_k(k), max(vis_env));
                                end
                                if k == 1
                                    h_lgd_4a(i) = h_patch;
                                else
                                    h_patch.HandleVisibility = 'off';
                                end
                            end
                        end

                        % 2. Overlay 12 Individual Participant Dots Inside the Violin
                        rng(700 * r_idx + 100 * col_idx + 10 * k + i);
                        x_jit = x_pos + (rand(size(pts)) - 0.5) * (violin_hw_4a * 0.80);
                        h_sc = scatter(ax_curr, x_jit, pts, 38, col_c, 'filled', ...
                            'MarkerFaceAlpha', 0.80, 'MarkerEdgeColor', 'k', 'LineWidth', 0.5, ...
                            'DisplayName', clean_name(c_key));
                        if k == 1 && ~isgraphics(h_lgd_4a(i))
                            h_lgd_4a(i) = h_sc;
                        else
                            h_sc.HandleVisibility = 'off';
                        end

                        % 3. Horizontal Mean Bar & Vertical SEM Error Bar
                        plot(ax_curr, [x_pos - violin_hw_4a*0.75, x_pos + violin_hw_4a*0.75], ...
                            [m_val, m_val], 'k-', 'LineWidth', 2.8, 'HandleVisibility', 'off');
                        errorbar(ax_curr, x_pos, m_val, se_val, 'k', ...
                            'LineStyle', 'none', 'LineWidth', 1.8, 'CapSize', 4, 'HandleVisibility', 'off');

                        % 4. Two-Tailed Wilcoxon Signed-Rank Test vs. 0
                        if length(pts) > 1
                            p_dirs(k) = signrank(pts, 0, 'tail', 'both');
                        end
                    end

                    % Benjamini-Hochberg FDR across the raw_num_sig = 3 directions
                    [p_sort, sort_idx] = sort(p_dirs);
                    q_sort = p_sort .* (raw_num_sig ./ (1:raw_num_sig));
                    for k = (raw_num_sig - 1):-1:1
                        q_sort(k) = min(q_sort(k), q_sort(k + 1));
                    end
                    q_dirs = ones(1, raw_num_sig);
                    q_dirs(sort_idx) = min(1, q_sort);

                    % 5. Draw Prominent Black Bracket + Large Asterisks on TOP of Each Significant Violin
                    for k = 1:raw_num_sig
                        stat_val = p_dirs(k); % Change to q_dirs(k) if you want FDR-corrected stars
                        if stat_val < 0.05
                            x_pos    = k + dx_offset_4a(i);
                            star     = '*'; if stat_val < 0.01, star = '**'; end; if stat_val < 0.001, star = '***'; end

                            % Place bracket cleanly right above the top of the violin
                            by_base  = max(y_top_k(k) + 0.08, 0.90);
                            by_tick  = by_base - 0.05;
                            bx_left  = x_pos - violin_hw_4a * 0.95;
                            bx_right = x_pos + violin_hw_4a * 0.95;

                            plot(ax_curr, [bx_left, bx_left, bx_right, bx_right], ...
                                [by_tick, by_base, by_base, by_tick], ...
                                'k-', 'LineWidth', 2.5, 'HandleVisibility', 'off');
                            text(ax_curr, x_pos, by_base + 0.01, star, 'FontSize', 26, 'FontWeight', 'bold', ...
                                'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Color', 'k');
                        end
                    end
                end
            end

            grid(ax_curr, 'on'); box(ax_curr, 'off');
            xlim(ax_curr, [0.4, raw_num_sig + 0.6]); xticks(ax_curr, 1:raw_num_sig);
            ylim(ax_curr, [global_4a_ymin, global_4a_ymax]);
            title(ax_curr, panel_label, 'FontSize', 21, 'FontWeight', 'bold');

            if col_idx == 1
                ylabel(ax_curr, 'log(r_i)', 'FontSize', 22, 'FontWeight', 'bold');
            end
            if r_idx == 1
                valid_h = [h_lgd_4a(isgraphics(h_lgd_4a)), h_base_4a];
                legend(ax_curr, valid_h, 'Location', 'southwest', 'Box', 'on', 'FontSize', 14);
            end
            if r_idx < 3
                xticklabels(ax_curr, {});
            else
                xticklabels(ax_curr, arrayfun(@(d) sprintf('\\xi_%d', d), 1:raw_num_sig, 'UniformOutput', false));
                xlabel(ax_curr, 'Spatial Direction', 'FontSize', 22, 'FontWeight', 'bold');
            end
        end
    end

    set(fig4A_comb, 'Color', 'w', 'InvertHardcopy', 'off');

    save_file_4a = fullfile(output_path, sprintf('Figure_4A_Unified_LogR_%s', fig_tags{g}));
    try
        exportgraphics(fig4A_comb, [save_file_4a, '.png'], 'Resolution', 600, 'BackgroundColor', 'white');
        saveas(fig4A_comb, [save_file_4a, '.svg']);
        fprintf('  -> Successfully saved Unified Figure 4A Violin Plot: %s\n', [save_file_4a, '.png']);
    catch
        saveas(fig4A_comb, [save_file_4a, '.png']);
    end
    close(fig4A_comb);
end
%% =========================================================================
%% MANUSCRIPT FIGURE 4B: GLOBAL SUBSPACE GAIN (G) VIOLIN PLOTS
%% (TWO-TAILED WILCOXON SIGNED-RANK TESTS VS. CUED BASELINE = 1.0)
%% =========================================================================
disp('Generating Manuscript Figure 4B: Global Subspace Gain Violin Plots (Two-Tailed Wilcoxon)...');

plot_bands  = {'Raw', 'Alpha', 'Beta', 'BetaAlphaRatio'};
band_labels = {'Raw', 'Alpha', 'Beta', sprintf('Beta/Alpha\nRatio')};

conds_plot_A = [{'P1'}, cfg.group_A];
conds_plot_B = [{'P1'}, intersect(cfg.group_B, cfg.all_conds, 'stable')];
idx_P1       = find(strcmp(cfg.all_conds, 'P1'));

% --- 1. COMPUTE SYNCHRONIZED Y-LIMIT ACROSS SUBJECT DATA ---
global_max_gain = 0;
for b = 1:length(plot_bands)
    b_name = plot_bands{b};
    if isfield(aggregate_G, b_name) && ~isempty(aggregate_G.(b_name).cohort)
        s_mat = aggregate_G.(b_name).cohort(1).subj_data;
        global_max_gain = max(global_max_gain, max(s_mat(:), [], 'omitnan'));
    end
end
if isempty(global_max_gain) || ~isfinite(global_max_gain) || global_max_gain <= 0
    global_max_gain = 2.0;
end
% Extra headroom so top-left ('northwest') legend never collides with Raw violins
global_y_lim_4b = max(global_max_gain * 1.30, 2.6);

fig4B_gain = figure('Position', [80, 80, 1900, 820], ...
    'Name', 'Figure 4B: Global Subspace Gain Violins', 'Color', 'w', 'Visible', 'off');
tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'normal');

for panel_idx = 1:2
    if panel_idx == 1
        conds_panel = conds_plot_A; % {'P1', 'P2_500', 'P3_500'}
    else
        conds_panel = conds_plot_B; % {'P1', 'P2_2000', 'P3_missing'}
    end
    nC = length(conds_panel);

    ax_g = nexttile; hold(ax_g, 'on');
    set(ax_g, 'FontSize', 20, 'FontWeight', 'bold', 'LineWidth', 1.5, 'TickDir', 'out', 'Color', 'w');

    % Subtle vertical dividers between the 4 signal tiers
    for b_div = 1:(length(plot_bands) - 1)
        xline(ax_g, b_div + 0.5, ':', 'Color', [0.82 0.82 0.82], 'LineWidth', 1.3, 'HandleVisibility', 'off');
    end

    % Cued reference baseline (G = 1.0)
    h_base_line = yline(ax_g, 1.0, 'k--', 'LineWidth', 2.0, 'DisplayName', 'Cued Baseline (1.0)');

    groupwidth = min(0.80, nC / (nC + 1.5));
    get_x_pos  = @(b, i) b - groupwidth/2 + (2*i - 1) * groupwidth / (2*nC);
    violin_hw  = (groupwidth / (2 * nC)) * 0.82; % Half-width of each violin

    Y_mean_p = zeros(length(plot_bands), nC);
    Y_se_p   = zeros(length(plot_bands), nC);
    Y_top_p  = zeros(length(plot_bands), nC); % Tracks top of violin/points for bracket placement
    h_lgd_p  = gobjects(1, nC);

    for b = 1:length(plot_bands)
        b_name = plot_bands{b};
        if ~isfield(aggregate_G, b_name) || isempty(aggregate_G.(b_name).cohort), continue; end
        G_data = aggregate_G.(b_name).cohort(1).subj_data; % [5 conds x 12 subjs]

        for i = 1:nC
            c_key = conds_panel{i};
            c_idx = find(strcmp(cfg.all_conds, c_key));
            col_c = cond_colors(c_key);
            x_pos = get_x_pos(b, i);

            pts = G_data(c_idx, :);
            pts = pts(isfinite(pts));
            if isempty(pts), continue; end

            Y_mean_p(b, i) = mean(pts, 'omitnan');
            Y_se_p(b, i)   = std(pts, 0, 'omitnan') / sqrt(length(pts));
            Y_top_p(b, i)  = max(pts);

            % 1. Draw Smooth Symmetric Violin Envelope (tapers cleanly to 0 at tails)
            if length(pts) > 2 && std(pts) > 1e-4
                [f_dens, y_eval_v] = ksdensity(pts);
                % Clip any negative density evaluation below 0
                valid_v  = y_eval_v >= 0;
                f_dens   = f_dens(valid_v);
                y_eval_v = y_eval_v(valid_v);

                if max(f_dens) > 0
                    f_norm = (f_dens / max(f_dens)) * violin_hw;
                    h_patch = fill(ax_g, [x_pos - f_norm, fliplr(x_pos + f_norm)], ...
                        [y_eval_v, fliplr(y_eval_v)], col_c, ...
                        'FaceAlpha', 0.28, 'EdgeColor', col_c, 'LineWidth', 1.4, ...
                        'DisplayName', clean_name(c_key));
                    Y_top_p(b, i) = max(Y_top_p(b, i), max(y_eval_v(f_norm > 0.05 * violin_hw)));
                    if b == 1
                        h_lgd_p(i) = h_patch;
                    else
                        h_patch.HandleVisibility = 'off';
                    end
                end
            end

            % 2. Overlay 12 Individual Participant Dots Inside the Violin
            rng(300 * panel_idx + 50 * b + i);
            x_jit = x_pos + (rand(size(pts)) - 0.5) * (violin_hw * 0.80);
            h_sc = scatter(ax_g, x_jit, pts, 40, col_c, 'filled', ...
                'MarkerFaceAlpha', 0.80, 'MarkerEdgeColor', 'k', 'LineWidth', 0.5, ...
                'DisplayName', clean_name(c_key));
            if b == 1 && ~isgraphics(h_lgd_p(i))
                h_lgd_p(i) = h_sc;
            else
                h_sc.HandleVisibility = 'off';
            end

            % 3. Horizontal Mean Bar & Vertical SEM Error Bar
            plot(ax_g, [x_pos - violin_hw*0.75, x_pos + violin_hw*0.75], ...
                [Y_mean_p(b, i), Y_mean_p(b, i)], 'k-', 'LineWidth', 2.8, 'HandleVisibility', 'off');
            errorbar(ax_g, x_pos, Y_mean_p(b, i), Y_se_p(b, i), 'k', ...
                'LineStyle', 'none', 'LineWidth', 1.8, 'CapSize', 4, 'HandleVisibility', 'off');
        end

        % --- 4. TWO-TAILED WILCOXON SIGNED-RANK TESTS VS. P1 (G = 1.0) ---
        if size(G_data, 2) > 1
            band_top = max(Y_top_p(b, :));
            y_curr   = band_top + global_y_lim_4b * 0.035;

            for i = 2:nC
                c_idx = find(strcmp(cfg.all_conds, conds_panel{i}));
                if isempty(c_idx) || isempty(idx_P1), continue; end

                vec_cond   = G_data(c_idx, :);
                vec_ref    = G_data(idx_P1, :);
                valid_pair = isfinite(vec_cond) & isfinite(vec_ref);
                if sum(valid_pair) < 2, continue; end

                p_val = signrank(vec_cond(valid_pair), vec_ref(valid_pair), 'tail', 'both');

                if p_val < 0.05
                    x1 = get_x_pos(b, 1); x2 = get_x_pos(b, i);
                    h_bar = global_y_lim_4b * 0.018;
                    plot(ax_g, [x1, x1, x2, x2], [y_curr, y_curr + h_bar, y_curr + h_bar, y_curr], ...
                        'k-', 'LineWidth', 1.5, 'HandleVisibility', 'off');
                    star = '*'; if p_val < 0.01, star = '**'; end; if p_val < 0.001, star = '***'; end
                    text(ax_g, mean([x1, x2]), y_curr + h_bar * 1.4, star, ...
                        'FontSize', 20, 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
                    y_curr = y_curr + global_y_lim_4b * 0.075;
                end
            end
        end
    end

    xlim(ax_g, [0.4, length(plot_bands) + 0.6]);
    xticks(ax_g, 1:length(plot_bands)); xticklabels(ax_g, band_labels); xtickangle(ax_g, 0);
    if panel_idx == 1
        ylabel(ax_g, 'Global Subspace Gain (G)', 'FontSize', 22, 'FontWeight', 'bold');
    end
    ylim(ax_g, [0, global_y_lim_4b]); grid(ax_g, 'on'); box(ax_g, 'off');

    % Legend positioned at top-left ('northwest')
    valid_handles = [h_lgd_p(isgraphics(h_lgd_p)), h_base_line];
    lgd = legend(ax_g, valid_handles, 'Location', 'northwest', 'Box', 'on');
    lgd.FontSize = 14;
end

set(fig4B_gain, 'Color', 'w', 'InvertHardcopy', 'off');

save_file_4b = fullfile(output_path, 'Figure_4B_MultiBand_Sustained_All_Subject');
try
    exportgraphics(fig4B_gain, [save_file_4b, '.png'], 'Resolution', 600, 'BackgroundColor', 'white');
    saveas(fig4B_gain, [save_file_4b, '.svg']);
    fprintf('  -> Successfully saved Figure 4B Violin Plot: %s\n', [save_file_4b, '.png']);
catch
end
close(fig4B_gain);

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

%% =========================================================================
%% FIGURE 5: SINGLE-TRIAL ALPHA & BETA POWER — PANEL A: GAIN | PANEL B: GEOMETRY
%% (3x2 LAYOUT, OUTSIDE LEGENDS, EXTRA HEIGHT FOR BRACKETS & ROW 2 TITLES)
%% =========================================================================
fprintf('\nGenerating Figure 5: Single-Trial Power Gain (Panel A) & Geometry (Panel B, BH-FDR)...\n');

m_plot_5       = min(3, cfg.m);
pow_tick_lbls  = {'Alpha Power\newline(8–12 Hz)', 'Beta Power\newline(15–30 Hz)'};

% Shared Y-limits for Panel A (Gain) with generous headroom for significance brackets
all_g_5 = [pow_results.AlphaPower.G_subj(:); pow_results.BetaPower.G_subj(:)];
all_g_5 = all_g_5(isfinite(all_g_5));
ymax_5g = 7.8;

% Shared Y-limits for Panel B (Geometry log r_i) with headroom for top brackets
all_lr_5 = [reshape(pow_results.AlphaPower.logr_subj(:, 1:m_plot_5, :), [], 1); ...
            reshape(pow_results.BetaPower.logr_subj(:,  1:m_plot_5, :), [], 1)];
all_lr_5 = all_lr_5(isfinite(all_lr_5));
ymin_5lr = min(-1.5, floor(min(all_lr_5) * 1.15 * 2) / 2);
ymax_5lr = max( 1.65, ceil(max(all_lr_5) * 1.35 * 2) / 2);

fig5 = figure('Units', 'pixels', 'Position', [40, 20, 1950, 1750], ...
    'Name', 'Figure 5: Single-Trial Power Gain & Geometry', 'Color', 'w', 'Visible', 'off', ...
    'PaperUnits', 'inches', 'PaperSize', [19.5, 17.5], ...
    'PaperPosition', [0, 0, 19.5, 17.5], 'PaperPositionMode', 'manual');
t5 = tiledlayout(3, 2, 'TileSpacing', 'loose', 'Padding', 'normal');

% =========================================================================
% ROW 1 — PANEL A: GLOBAL SUBSPACE GAIN (G)
% =========================================================================
conds_5A_del = [{'P1'}, cfg.group_A];
conds_5A_om  = [{'P1'}, cfg.group_B];
idx_P1_5     = find(strcmp(cfg.all_conds, 'P1'));

for col_idx = 1:2
    if col_idx == 1
        conds_p  = conds_5A_del;
        ttl_gain = 'A. Global Gain (G) — Delivered';
    else
        conds_p  = conds_5A_om;
        ttl_gain = 'Global Gain (G) — Omitted / Delayed';
    end
    nC = length(conds_p);

    ax_g = nexttile(t5); hold(ax_g, 'on');
    set(ax_g, 'FontSize', 18, 'FontWeight', 'bold', 'LineWidth', 1.5, 'TickDir', 'out', 'Color', 'w');
    xline(ax_g, 1.5, ':', 'Color', [0.82 0.82 0.82], 'LineWidth', 1.3, 'HandleVisibility', 'off');
    h_ref_g = yline(ax_g, 1.0, 'k--', 'LineWidth', 2.0, 'DisplayName', 'Cued Baseline (1.0)');

    gw      = min(0.75, nC / (nC + 1.5));
    get_xg  = @(b, i) b - gw/2 + (2*i - 1) * gw / (2*nC);
    vhw_g   = (gw / (2 * nC)) * 0.80;
    h_lgd_g = gobjects(1, nC);

    for b = 1:2
        G_mat = pow_results.(pow_bands{b}).G_subj;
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

        % Two-tailed Wilcoxon signed-rank tests vs. Cued (P1)
        y_curr = min(max(Y_top) + ymax_5g * 0.04, ymax_5g * 0.86);
        for i = 2:nC
            c_idx = find(strcmp(cfg.all_conds, conds_p{i}));
            p_val = signrank(G_mat(c_idx, :), G_mat(idx_P1_5, :), 'tail', 'both');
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

% =========================================================================
% ROWS 2 & 3 — PANEL B: SUBSPACE GEOMETRY log(r_i) (BH-FDR q_dirs STARS)
% =========================================================================
dx_5b  = [-0.18, +0.18];
vhw_5b = 0.14;

for b = 1:2
    b_name  = pow_bands{b};
    b_title = pow_titles{b};
    s_data  = pow_results.(b_name).logr_subj; % [5 x m x n_ret]

    for col_idx = 1:2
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

        ax_lr = nexttile(t5); hold(ax_lr, 'on');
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

            % BH-FDR corrected significance stars (q_dirs)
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
end

set(fig5, 'Color', 'w', 'InvertHardcopy', 'off');
save_fig5 = fullfile(output_path, 'Figure_5_SingleTrialPower_Gain_Geometry');
exportgraphics(fig5, [save_fig5, '_600ppi.png'], 'Resolution', 600, 'BackgroundColor', 'white');
exportgraphics(fig5, [save_fig5, '.svg'], 'ContentType', 'vector');
fprintf('  -> Successfully saved Figure 5: %s\n', [save_fig5, '_600ppi.png']);
close(fig5);

%% =========================================================================
%% FIGURE 5 COMPANION: ALPHA & BETA POWER SPATIAL MODE TOPOPLOTS (Xi_1..Xi_3)
%% =========================================================================
fprintf('\nGenerating Figure 5 Companion: Alpha & Beta Single-Trial Power Topoplots...\n');
orig_warn_5t = warning('off', 'all');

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

    % Load evoked spatial modes (if available) to quantify Power vs. Evoked mode similarity
    ev_file   = fullfile(output_path, 'group', ev_name, 'Universal_5D', 'subj_subj_similarity.mat');
    has_ev_xi = false;
    if exist(ev_file, 'file')
        ev_tmp = load(ev_file, 'Xi_aligned');
        if isfield(ev_tmp, 'Xi_aligned')
            Xi_ev_bar = mean(ev_tmp.Xi_aligned(:, :, valid_retained_subjs), 3, 'omitnan');
            Xi_ev_bar = Xi_ev_bar ./ (vecnorm(Xi_ev_bar) + eps);
            has_ev_xi = true;
        end
    end

    y_pos = bot_5t + (2 - b) * (row_h_5t + gapy_5t);

    for k = 1:m_plot_5
        x_pos = left_5t + (k - 1) * (col_w_5t + gapx_5t);
        ax_t  = axes('Parent', fig5_topo, 'Position', [x_pos, y_pos, col_w_5t, row_h_5t], 'Color', 'w');

        xi_k = Xi_bar_p(:, k);
        topoplot(xi_k, EEG.chanlocs, 'maplimits', clim_5t, ...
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

% Shared colorbar on the right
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

function sig_mask = apply_bh_fdr(p_vals, alpha_lvl, do_fdr)
p_vals = p_vals(:)';
if ~do_fdr
    sig_mask = (p_vals < alpha_lvl);
    return;
end
valid = ~isnan(p_vals);
p_sub = p_vals(valid);
m     = length(p_sub);
[p_sorted, ~] = sort(p_sub);
thresh_vec    = (1:m) * (alpha_lvl / m);
below_idx     = find(p_sorted <= thresh_vec, 1, 'last');
if isempty(below_idx)
    sig_mask = false(size(p_vals));
else
    p_crit   = p_sorted(below_idx);
    sig_mask = (p_vals <= p_crit);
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