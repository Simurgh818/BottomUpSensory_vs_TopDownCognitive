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

output_path = fullfile(base_output_path, 'ch-ch_cov','Run3_trial_effect_DynamicCov');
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
        ratio_2D = compute_trial_ratio_2d(X_alpha_2D, X_beta_2D, smooth_win);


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
%% SECTION 1: SYSTEM CONFIGURATION (MIDDLE-10 BASIS, 100 ms / 50 ms STEP)
%% =========================================================================
cfg = struct();
cfg.num_ch          = 32;
cfg.fs              = fs;
cfg.tStart          = -1.000;
cfg.win             = [0.000, 1.000];
cfg.base            = [-1.000, -0.500];  % 500 ms pre-cue baseline window [-1.0, -0.5 s]
cfg.lat_win         = [0.150, 0.550];    % Tactile peak latency search window
cfg.nTrialMatch     = 20;                % Matched clean trial subsampling floor
cfg.nBasisTrials    = 10;                % Middle 10 chronological clean trials for fixed basis
cfg.nTrialEffect    = 10;                % 1st 10 vs. Last 10 clean trials for trial-effect test
cfg.nRep            = 1;                 % Single deterministic Middle-10 basis (no 50x random draws)
cfg.basis_split_mode = 'middle10';
cfg.m               = 5;                 % Candidate rank (updated by MP/MAP below)
cfg.seed            = 20260910;
cfg.slide_win       = 0.100;             % 100 ms sliding trajectory window
cfg.slide_step      = 1/cfg.fs;             % 50 ms step size (50% overlap)
cfg.basis_mode      = 'universal';       % Concatenated Universal Basis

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
%% SECTION 2. Time Axis Alignment & Stepped Sliding Window (100 ms / 50 ms step)
%% =========================================================================

nPnts = size(data_all_conds.Raw.P1{1}, 2);
time_s = cfg.tStart + (0:(nPnts - 1)) / cfg.fs;
time_s = time_s(:)';

iWin   = time_s >= cfg.win(1)  & time_s < cfg.win(2);
iBase  = time_s >= cfg.base(1) & time_s < cfg.base(2);
T_win  = nnz(iWin);
t_eval = time_s(iWin);

win_pts     = max(1, round(cfg.slide_win * cfg.fs)); % 100 ms window in samples
t_centers   = time_s;                                % Native sample-level resolution (~2 ms)
num_windows = length(t_centers);

iLatSlide   = (t_centers >= cfg.lat_win(1)) & (t_centers <= cfg.lat_win(2));
t_lat_slide = t_centers(iLatSlide);

%% 3. Helper Functions (Unregularized Empirical Covariance & Stepped Trajectory)
covCentered = @(X, b) (( (X - b) - mean(X - b, 2) ) * ( (X - b) - mean(X - b, 2) )') / size(X, 2);

% Stepped 100 ms window projected variance helper: [m x nPnts] -> [m x num_windows]
compute_stepped_traj = @(Xi_mat, X_bc) movmean((Xi_mat' * X_bc).^2, win_pts, 2);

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
aggregate_log_s   = struct();
trial_effect_results = struct();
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

n_sub_half = cfg.nBasisTrials; % Middle 10 clean trials for fixed basis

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
    [map_per_subj(s_i), ~] = velicer_map(X_concat_dim');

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
Xi_static_by_band      = struct();
Xi_tmpl_by_band        = struct();
trial_splits_by_band   = struct();
raw_conserved_dirs     = [];
raw_num_sig            = [];

for band_idx = 1:length(bands_to_process)
    band_name       = bands_to_process{band_idx};
    is_evoked_ratio = false; % BetaAlphaRatio is pre-computed per trial and averaged across trials
    current_data    = data_all_conds.(band_name);
    num_subjects    = length(current_data.(cfg.ref_cond));

    for dest = dest_list
        fprintf(dest, '\n\n==================================================================================\n');
        fprintf(dest, '   BAND: %s | MIDDLE-10 UNIVERSAL BASIS (m = %d DIRECTIONS, 100ms/50ms STEP)\n', upper(band_name), cfg.m);
        fprintf(dest, '==================================================================================\n');
    end

    group_dir = fullfile(output_path, 'group', band_name, 'Universal_5D');
    if ~exist(group_dir, 'dir'), mkdir(group_dir); end

    Xi_all_subjs = nan(cfg.num_ch, cfg.m, num_subjects);
    C_all_subjs  = nan(cfg.num_ch, cfg.num_ch, num_subjects);
    lam_frac_all = nan(cfg.m, num_subjects);
    gap_all      = nan(cfg.m - 1, num_subjects);
    lam_full_all = nan(cfg.num_ch, num_subjects);
    lam_raw_all  = cell(num_subjects, 1);

    % Store deterministic chronological trial partitions (Middle-10 basis, Held-out test, 1st 10, Last 10)
    trial_splits_band = struct();

    for s = valid_retained_subjs
        % 1. Concatenate baseline-corrected MIDDLE-10 ERPs across all 5 conditions (deterministic)
        X_concat_A = [];
        for c_p = 1:length(cfg.all_conds)
            c_pname = cfg.all_conds{c_p};
            if ~isfield(current_data, c_pname), continue; end
            raw_c   = current_data.(c_pname){s};
            valid_c = find(~isnan(squeeze(raw_c(1, 1, :))));
            n_val   = length(valid_c);

            % Middle 10 chronological clean trials for basis
            n_mid     = min(cfg.nBasisTrials, n_val);
            mid_start = floor((n_val - n_mid) / 2) + 1;
            mid_idx   = valid_c(mid_start : (mid_start + n_mid - 1));

            % Strictly non-overlapping held-out trials (balanced early+late edges across conditions)
            rem_idx   = setdiff(valid_c, mid_idx, 'stable');
            n_edge_t  = min(7, floor(length(rem_idx) / 2));
            if n_edge_t >= 1
                test_idx = [rem_idx(1:n_edge_t); rem_idx(end - n_edge_t + 1 : end)];
            else
                test_idx = rem_idx;
            end

            % Trial Effect partitions: 1st 10 vs. Last 10 chronological clean trials
            n_te      = min(cfg.nTrialEffect, floor(n_val / 2));
            early_idx = valid_c(1:n_te);
            late_idx  = valid_c((n_val - n_te + 1):n_val);

            trial_splits_band(s).(c_pname).mid_idx   = mid_idx;
            trial_splits_band(s).(c_pname).test_idx  = test_idx;
            trial_splits_band(s).(c_pname).early_idx = early_idx;
            trial_splits_band(s).(c_pname).late_idx  = late_idx;

            erp_cA  = mean(raw_c(:, :, mid_idx), 3, 'omitnan');
            b_cA    = mean(erp_cA(:, iBase), 2, 'omitnan');
            X_cA_bc = erp_cA(:, iWin) - b_cA;
            X_concat_A = [X_concat_A, X_cA_bc]; %#ok<AGROW>
        end

        % 2. Centered dynamic covariance across the concatenated Middle-10 matrix
        C_A_cent = covCentered(X_concat_A, zeros(cfg.num_ch, 1));
        C_all_subjs(:, :, s) = C_A_cent / (trace(C_A_cent) + eps); % Trace-normalized for group template

        [V, D] = eig(C_A_cent, 'vector');
        [lam, ord] = sort(real(D), 'descend');
        V = real(V(:, ord));

        Xi_all_subjs(:, :, s) = V(:, 1:cfg.m);
        lam_frac_all(:, s)    = lam(1:cfg.m) / sum(lam);
        gap_all(:, s)         = (lam(1:cfg.m-1) - lam(2:cfg.m)) ./ lam(1:cfg.m-1);
        lam_full_all(:, s)    = lam / sum(lam);
        lam_raw_all{s}        = lam;
    end

    aggregate_spectra.(band_name) = mean(cumsum(lam_full_all(:, valid_retained_subjs), 1), 2, 'omitnan') * 100;

    % Preserve raw eigenvalue-ordered eigenvectors for "Before" heatmap diagnostic
    Xi_unaligned = Xi_all_subjs;

    % --- HUNGARIAN (MATCHPAIRS) ALIGNMENT AGAINST GROUP COVARIANCE TEMPLATE ---
    C_group_mean = mean(C_all_subjs(:, :, valid_retained_subjs), 3, 'omitnan');
    [V_tmpl, D_tmpl] = eig(C_group_mean, 'vector');
    [~, ord_tmpl]    = sort(real(D_tmpl), 'descend');
    Xi_template      = real(V_tmpl(:, ord_tmpl(1:cfg.m)));

    ref_align_subj = valid_retained_subjs(1);
    for k = 1:cfg.m
        if dot(Xi_template(:, k), Xi_unaligned(:, k, ref_align_subj)) < 0
            Xi_template(:, k) = -Xi_template(:, k);
        end
    end

    Xi_aligned       = nan(size(Xi_all_subjs));
    match_order_log  = nan(num_subjects, cfg.m);

    fprintf('\n--- Hungarian (matchpairs) Component Alignment [%s | Middle-10 Basis] ---\n', upper(band_name));
    for s = valid_retained_subjs
        Xi_s = Xi_unaligned(:, :, s);

        sim_mat  = abs(Xi_template' * Xi_s);
        cost_mat = 1 - sim_mat;
        pairs    = matchpairs(cost_mat, 10);

        [~, p_ord]  = sort(pairs(:, 1), 'ascend');
        perm_s      = pairs(p_ord, 2)';
        match_order_log(s, :) = perm_s;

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
        'valid_retained_subjs', 'Xi_template', 'match_order_log', 'trial_splits_band');

    % ------------------------------------------------------------------
    % CROSS-SUBJECT SIMILARITY & HUNGARIAN-ALIGNED PERMUTATION NULL
    % ------------------------------------------------------------------
    n_ret     = length(valid_retained_subjs);
    num_pairs = (n_ret * (n_ret - 1)) / 2;
    n_perms   = 5000;
    triu_mask = triu(true(n_ret), 1);

    % STAGE 1: BEFORE ALIGNMENT
    subj_subj_sim_before = nan(n_ret, n_ret, cfg.m);
    true_mean_sim_before = zeros(cfg.m, 1);
    for k = 1:cfg.m
        Uk = squeeze(Xi_unaligned(:, k, valid_retained_subjs));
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
                        off_diag_sims(end+1, 1) = abs(dot(v1, v2)) / (norm(v1) * norm(v2) + eps); %#ok<AGROW>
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

    % STAGE 2: AFTER HUNGARIAN ALIGNMENT
    subj_subj_sim = nan(n_ret, n_ret, cfg.m);
    true_mean_sim = zeros(cfg.m, 1);
    for k = 1:cfg.m
        Uk = squeeze(Xi_aligned(:, k, valid_retained_subjs));
        Sk = abs(Uk' * Uk);
        subj_subj_sim(:, :, k) = Sk;
        true_mean_sim(k)       = mean(Sk(triu_mask));
    end

    null_mean_sim = zeros(cfg.m, n_perms);
    p_vals        = zeros(cfg.m, 1);
    thresh_95     = zeros(cfg.m, 1);

    Xi_ret_raw = Xi_unaligned(:, :, valid_retained_subjs);
    C_ret_raw  = C_all_subjs(:, :, valid_retained_subjs);

    rng(cfg.seed + 999);
    for p_idx = 1:n_perms
        Xi_null_raw = zeros(cfg.num_ch, cfg.m, n_ret);
        C_null_sum  = zeros(cfg.num_ch, cfg.num_ch);

        for idx_s = 1:n_ret
            ch_perm = randperm(cfg.num_ch);
            Xi_null_raw(:, :, idx_s) = Xi_ret_raw(ch_perm, :, idx_s);
            C_null_sum = C_null_sum + C_ret_raw(ch_perm, ch_perm, idx_s);
        end

        C_null_mean = C_null_sum / n_ret;
        C_null_mean = (C_null_mean + C_null_mean') / 2;
        [V_null_t, D_null_t] = eig(C_null_mean, 'vector');
        [~, ord_null_t]      = sort(real(D_null_t), 'descend');
        Xi_tmpl_null         = real(V_null_t(:, ord_null_t(1:cfg.m)));

        Xi_null_matched = zeros(cfg.num_ch, cfg.m, n_ret);
        for idx_s = 1:n_ret
            Xi_s_null = Xi_null_raw(:, :, idx_s);
            cost_null = 1 - abs(Xi_tmpl_null' * Xi_s_null);
            pairs_n   = matchpairs(cost_null, 10);
            [~, p_o]  = sort(pairs_n(:, 1), 'ascend');
            perm_n    = pairs_n(p_o, 2)';
            Xi_null_matched(:, :, idx_s) = Xi_s_null(:, perm_n);
        end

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

    save(fullfile(group_dir, 'subj_subj_similarity.mat'), ...
        'subj_subj_sim', 'valid_retained_subjs', 'Xi_aligned', 'Xi_unaligned', ...
        'true_mean_sim', 'null_mean_sim', 'p_vals', 'thresh_95', ...
        'subj_subj_sim_before', 'true_mean_sim_before', 'null_mean_sim_before', ...
        'p_vals_before', 'thresh_95_before');

    % Determine order-conserved directions per signal tier
    alpha_cons   = 0.001;
    min_sim_cons = 0.40;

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
    Xi_static_by_band.(band_name)      = Xi_aligned;
    Xi_tmpl_by_band.(band_name)        = Xi_template;
    trial_splits_by_band.(band_name)   = trial_splits_band;

    if strcmp(band_name, 'Raw')
        raw_conserved_dirs = conserved_dirs;
        raw_num_sig        = m_cons;
    end

    fprintf('  -> [%s] Using %d order-conserved direction(s): %s\n', ...
        upper(band_name), m_cons, mat2str(conserved_dirs));

    % ------------------------------------------------------------------
    % FIXED MIDDLE-10 BASIS PROJECTIONS (NO 50x RESAMPLING) +
    % TRIAL EFFECT ANALYSIS (1ST 10 vs. LAST 10 CLEAN TRIALS)
    % ------------------------------------------------------------------
    n_conds      = length(cfg.all_conds);
    G_splits     = nan(n_conds, cfg.nRep, num_subjects);
    s_splits     = nan(n_conds, m_cons, cfg.nRep, num_subjects);
    log_s_splits = nan(n_conds, m_cons, cfg.nRep, num_subjects);
    log_r_splits = nan(n_conds, cfg.m, cfg.nRep, num_subjects);
    lat_splits   = nan(n_conds, cfg.m, cfg.nRep, num_subjects);
    sust_splits  = nan(n_conds, cfg.m, cfg.nRep, num_subjects);
    traj_splits  = nan(n_conds, cfg.m, num_windows, cfg.nRep, num_subjects);

    % Trial Effect storage: Early (1st 10) vs. Late (Last 10) projected on Middle-10 basis
    te_V_early        = nan(n_conds, num_subjects);
    te_V_late         = nan(n_conds, num_subjects);
    te_G_late_early   = nan(n_conds, num_subjects);
    te_logG_le        = nan(n_conds, num_subjects);
    te_G_early_vs_P1  = nan(n_conds, num_subjects);
    te_G_late_vs_P1   = nan(n_conds, num_subjects);
    te_logr_le        = nan(n_conds, cfg.m, num_subjects);
    te_logs_le        = nan(n_conds, m_cons, num_subjects);
    te_dlat_le        = nan(n_conds, cfg.m, num_subjects);
    te_sust_early     = nan(n_conds, cfg.m, num_subjects);
    te_sust_late      = nan(n_conds, cfg.m, num_subjects);
    te_traj_early     = nan(n_conds, cfg.m, num_windows, num_subjects);
    te_traj_late      = nan(n_conds, cfg.m, num_windows, num_subjects);

    for subj = valid_retained_subjs
        subj_dir = fullfile(output_path, sprintf('subj%02d', subj), band_name, 'Universal_5D');
        if ~exist(subj_dir, 'dir'), mkdir(subj_dir); end
        save(fullfile(subj_dir, 'cfg.mat'), 'cfg');

        % Single fixed Hungarian-aligned Middle-10 basis (no 50x re-averaging)
        Xi_rep = Xi_aligned(:, :, subj);
        rep    = 1;

        basis_vars = struct('Xi', Xi_rep, 'lam', lam_raw_all{subj}, ...
            'lam_frac', lam_frac_all(:, subj), 'gap', gap_all(:, subj));

        % Held-out non-basis projection of Cued (P1) reference ceiling
        raw_ref = current_data.(cfg.ref_cond){subj};
        iA      = trial_splits_band(subj).(cfg.ref_cond).mid_idx;
        iB      = trial_splits_band(subj).(cfg.ref_cond).test_idx;
        erpB    = mean(raw_ref(:, :, iB), 3, 'omitnan');
        bB      = mean(erpB(:, iBase), 2, 'omitnan');
        XB      = erpB(:, iWin) - bB;

        v_ceil  = sum((Xi_rep' * XB).^2, 2) / T_win;
        V_ceil  = sum(v_ceil(conserved_dirs));
        s_ceil  = v_ceil(conserved_dirs) / (V_ceil + eps);

        % 100 ms window, 50 ms step projected variance for Cued (P1)
        traj_B         = compute_stepped_traj(Xi_rep, erpB - bB);
        [~, max_idx_B] = max(traj_B(:, iLatSlide), [], 2);
        t_lat_ceil     = t_lat_slide(max_idx_B);

        % Early & Late reference ceilings (P1) for Early-vs-Late condition gain comparison
        erp_ref_early = mean(raw_ref(:, :, trial_splits_band(subj).(cfg.ref_cond).early_idx), 3, 'omitnan');
        XB_early      = erp_ref_early(:, iWin) - mean(erp_ref_early(:, iBase), 2, 'omitnan');
        V_ref_early   = sum(sum((Xi_rep' * XB_early).^2, 2) / T_win .* ismember((1:cfg.m)', conserved_dirs));

        erp_ref_late  = mean(raw_ref(:, :, trial_splits_band(subj).(cfg.ref_cond).late_idx), 3, 'omitnan');
        XB_late       = erp_ref_late(:, iWin) - mean(erp_ref_late(:, iBase), 2, 'omitnan');
        V_ref_late    = sum(sum((Xi_rep' * XB_late).^2, 2) / T_win .* ismember((1:cfg.m)', conserved_dirs));

        split_vars = struct('iA', iA, 'iB', iB);
        proj_vars  = struct('v_ceil', v_ceil);

        for c = 1:n_conds
            cond = cfg.all_conds{c};
            if ~isfield(current_data, cond), continue; end

            raw_cond = current_data.(cond){subj};
            idx_k    = trial_splits_band(subj).(cond).test_idx;
            erp_k    = mean(raw_cond(:, :, idx_k), 3, 'omitnan');
            bk       = mean(erp_k(:, iBase), 2, 'omitnan');
            Xk       = erp_k(:, iWin) - bk;

            split_vars.(cond) = idx_k;

            % --- A. Overall held-out condition projection ---
            v_k           = sum((Xi_rep' * Xk).^2, 2) / T_win;
            V_k           = sum(v_k(conserved_dirs));
            G_k           = V_k / (V_ceil + eps);
            s_k           = v_k(conserved_dirs) / (V_k + eps);
            r_k           = (v_k + eps) ./ (v_ceil + eps);
            log_r_k       = log(r_k);
            log_s_ratio_k = log((s_k + eps) ./ (s_ceil + eps));

            proj_vars.(cond) = struct('v_k', v_k, 'V_k_conserved', V_k, ...
                'conserved_dirs', conserved_dirs, 'G', G_k, ...
                's_k', s_k, 'r', r_k, 'log_r', log_r_k, 'log_s_ratio', log_s_ratio_k);

            G_splits(c, rep, subj)        = G_k;
            s_splits(c, :, rep, subj)     = s_k;
            log_s_splits(c, :, rep, subj) = log_s_ratio_k;
            log_r_splits(c, :, rep, subj) = log_r_k;

            % 100 ms window, 50 ms step projected variance trajectory
            traj_k = compute_stepped_traj(Xi_rep, erp_k - bk);
            traj_splits(c, :, :, rep, subj) = traj_k;

            [~, max_idx_k] = max(traj_k(:, iLatSlide), [], 2);
            lat_splits(c, :, rep, subj) = (t_lat_slide(max_idx_k) - t_lat_ceil) * 1000;

            xbar = mean(Xk, 2); Xd = Xk - xbar;
            v_sust = (Xi_rep' * xbar).^2;
            v_dyn  = sum((Xi_rep' * Xd).^2, 2) / T_win;
            sust_splits(c, :, rep, subj) = v_sust ./ (v_sust + v_dyn + eps);

            % --- B. Trial Effect: 1st 10 (Early) vs. Last 10 (Late) on Middle-10 basis ---
            idx_early = trial_splits_band(subj).(cond).early_idx;
            idx_late  = trial_splits_band(subj).(cond).late_idx;

            erp_early = mean(raw_cond(:, :, idx_early), 3, 'omitnan');
            b_early   = mean(erp_early(:, iBase), 2, 'omitnan');
            Xk_early  = erp_early(:, iWin) - b_early;

            erp_late  = mean(raw_cond(:, :, idx_late), 3, 'omitnan');
            b_late    = mean(erp_late(:, iBase), 2, 'omitnan');
            Xk_late   = erp_late(:, iWin) - b_late;

            v_e = sum((Xi_rep' * Xk_early).^2, 2) / T_win;
            v_l = sum((Xi_rep' * Xk_late).^2,  2) / T_win;
            V_e = sum(v_e(conserved_dirs));
            V_l = sum(v_l(conserved_dirs));
            s_e = v_e(conserved_dirs) / (V_e + eps);
            s_l = v_l(conserved_dirs) / (V_l + eps);

            te_V_early(c, subj)       = V_e;
            te_V_late(c, subj)        = V_l;
            te_G_late_early(c, subj)  = V_l / (V_e + eps);
            te_logG_le(c, subj)       = log((V_l + eps) / (V_e + eps));
            te_G_early_vs_P1(c, subj) = V_e / (V_ref_early + eps);
            te_G_late_vs_P1(c, subj)  = V_l / (V_ref_late  + eps);
            te_logr_le(c, :, subj)    = log((v_l + eps) ./ (v_e + eps));
            te_logs_le(c, :, subj)    = log((s_l + eps) ./ (s_e + eps));

            % Stepped 100 ms / 50 ms Early vs. Late trajectories & peak latency shift
            tr_e = compute_stepped_traj(Xi_rep, erp_early - b_early);
            tr_l = compute_stepped_traj(Xi_rep, erp_late  - b_late);
            te_traj_early(c, :, :, subj) = tr_e;
            te_traj_late(c,  :, :, subj) = tr_l;

            [~, mi_e] = max(tr_e(:, iLatSlide), [], 2);
            [~, mi_l] = max(tr_l(:, iLatSlide), [], 2);
            te_dlat_le(c, :, subj) = (t_lat_slide(mi_l) - t_lat_slide(mi_e)) * 1000;

            % Sustained share (%) for Early vs. Late
            xb_e = mean(Xk_early, 2); Xd_e = Xk_early - xb_e;
            vs_e = (Xi_rep' * xb_e).^2; vd_e = sum((Xi_rep' * Xd_e).^2, 2) / T_win;
            te_sust_early(c, :, subj) = 100 * vs_e ./ (vs_e + vd_e + eps);

            xb_l = mean(Xk_late, 2); Xd_l = Xk_late - xb_l;
            vs_l = (Xi_rep' * xb_l).^2; vd_l = sum((Xi_rep' * Xd_l).^2, 2) / T_win;
            te_sust_late(c, :, subj) = 100 * vs_l ./ (vs_l + vd_l + eps);
        end

        save(fullfile(subj_dir, 'split_rep01.mat'), '-struct', 'split_vars');
        save(fullfile(subj_dir, 'basis_rep01.mat'), '-struct', 'basis_vars');
        save(fullfile(subj_dir, 'proj_rep01.mat'),  '-struct', 'proj_vars');
    end

    % Store band-level Trial Effect (1st 10 vs. Last 10) struct
    trial_effect_results.(band_name).V_early        = te_V_early(:, valid_retained_subjs);
    trial_effect_results.(band_name).V_late         = te_V_late(:, valid_retained_subjs);
    trial_effect_results.(band_name).G_late_early   = te_G_late_early(:, valid_retained_subjs);
    trial_effect_results.(band_name).logG_le        = te_logG_le(:, valid_retained_subjs);
    trial_effect_results.(band_name).G_early_vs_P1  = te_G_early_vs_P1(:, valid_retained_subjs);
    trial_effect_results.(band_name).G_late_vs_P1   = te_G_late_vs_P1(:, valid_retained_subjs);
    trial_effect_results.(band_name).logr_le        = te_logr_le(:, :, valid_retained_subjs);
    trial_effect_results.(band_name).logs_le        = te_logs_le(:, :, valid_retained_subjs);
    trial_effect_results.(band_name).dlat_le        = te_dlat_le(:, :, valid_retained_subjs);
    trial_effect_results.(band_name).sust_early     = te_sust_early(:, :, valid_retained_subjs);
    trial_effect_results.(band_name).sust_late      = te_sust_late(:, :, valid_retained_subjs);
    trial_effect_results.(band_name).traj_early     = te_traj_early(:, :, :, valid_retained_subjs);
    trial_effect_results.(band_name).traj_late      = te_traj_late(:, :, :, valid_retained_subjs);
    trial_effect_results.(band_name).conserved_dirs = conserved_dirs;

    save(fullfile(group_dir, 'results.mat'), 'G_splits', 's_splits', 'log_s_splits', 'conserved_dirs', ...
        'm_cons', 'log_r_splits', 'lat_splits', 'sust_splits', 'traj_splits', ...
        'valid_retained_subjs', 'trial_splits_band');

    % ------------------------------------------------------------------
    % CHECKPOINT 2, 3a & 3b: ALL RETAINED SUBJECTS TABLES & FIGURES
    % ------------------------------------------------------------------
    subj_mean_log_r = reshape(mean(log_r_splits, 3, 'omitnan'), [n_conds, cfg.m, num_subjects]);
    subj_mean_log_s = reshape(mean(log_s_splits, 3, 'omitnan'), [n_conds, m_cons, num_subjects]);
    subj_mean_traj  = reshape(mean(traj_splits,  4, 'omitnan'), [n_conds, cfg.m, num_windows, num_subjects]);

    all_subjs    = valid_retained_subjs;
    subj_groups  = {all_subjs};
    cohort_Vital = {sprintf('Average over %d retained subjects (ex. S3, S14) [Middle-10 Basis]', length(all_subjs))};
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
            for c_idx = 1:n_conds
                cond    = cfg.all_conds{c_idx};
                erp_grp = mean(cat(3, current_data.(cond){grp_s}), 3, 'omitnan');
                max_c   = max(max_c, max(abs(Xi_grp_c(:, k)' * erp_grp)) * 0.5);
                if k == 1
                    g_lr_m = mean(subj_mean_log_r(c_idx, :, grp_s), 3, 'omitnan');
                    g_lr_s = std(subj_mean_log_r(c_idx, :, grp_s), 0, 3, 'omitnan') ./ sqrt(length(grp_s));
                    all_log_r = [all_log_r; g_lr_m(:) + g_lr_s(:); g_lr_m(:) - g_lr_s(:)]; %#ok<AGROW>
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
        curr_subjs  = subj_groups{g};
        curr_n      = length(curr_subjs);
        g_name      = subj_group_names{g};
        cohort_disp = strrep(g_name, '_', ' ');
        if curr_n == 0, continue; end

        grp_mean_log_r = mean(subj_mean_log_r(:, :, curr_subjs), 3, 'omitnan');
        grp_se_log_r   = std(subj_mean_log_r(:, :, curr_subjs), 0, 3, 'omitnan') ./ sqrt(curr_n);

        aggregate_log_r.(band_name).cohort(g).mean      = grp_mean_log_r;
        aggregate_log_r.(band_name).cohort(g).se        = grp_se_log_r;
        aggregate_log_r.(band_name).cohort(g).subj_data = subj_mean_log_r(:, :, curr_subjs);

        aggregate_log_s.(band_name).cohort(g).mean      = mean(subj_mean_log_s(:, :, curr_subjs), 3, 'omitnan');
        aggregate_log_s.(band_name).cohort(g).se        = std(subj_mean_log_s(:, :, curr_subjs), 0, 3, 'omitnan') ./ sqrt(curr_n);
        aggregate_log_s.(band_name).cohort(g).subj_data = subj_mean_log_s(:, :, curr_subjs);

        subj_mean_logG = reshape(mean(log(G_splits(:, :, curr_subjs) + eps), 2, 'omitnan'), [n_conds, curr_n]);
        subj_mean_G    = exp(subj_mean_logG);
        grp_mean_G     = mean(subj_mean_G, 2, 'omitnan');

        aggregate_G.(band_name).cohort(g).mean          = grp_mean_G;
        aggregate_G.(band_name).cohort(g).se            = std(subj_mean_G, 0, 2, 'omitnan') ./ sqrt(curr_n);
        aggregate_G.(band_name).cohort(g).subj_data     = subj_mean_G;
        aggregate_G.(band_name).cohort(g).subj_log_data = subj_mean_logG;

        lat_dir_mean     = reshape(mean(lat_splits(:, :, :, curr_subjs), 3, 'omitnan'), [n_conds, cfg.m, curr_n]);
        subj_mean_lat    = reshape(mean(lat_dir_mean, 2, 'omitnan'), [n_conds, curr_n]);
        grp_mean_lat_dir = mean(lat_dir_mean, 3, 'omitnan');

        aggregate_lat.(band_name).cohort(g).mean          = grp_mean_lat_dir;
        aggregate_lat.(band_name).cohort(g).se            = std(lat_dir_mean, 0, 3, 'omitnan') ./ sqrt(curr_n);
        aggregate_lat.(band_name).cohort(g).subj_data     = subj_mean_lat;
        aggregate_lat.(band_name).cohort(g).subj_dir_data = lat_dir_mean;

        sust_dir_mean     = reshape(mean(sust_splits(:, :, :, curr_subjs), 3, 'omitnan'), [n_conds, cfg.m, curr_n]) * 100;
        subj_mean_sust    = reshape(mean(sust_dir_mean, 2, 'omitnan'), [n_conds, curr_n]);
        grp_mean_sust_dir = mean(sust_dir_mean, 3, 'omitnan');

        aggregate_sust.(band_name).cohort(g).mean          = mean(subj_mean_sust, 2, 'omitnan');
        aggregate_sust.(band_name).cohort(g).se            = std(subj_mean_sust, 0, 2, 'omitnan') ./ sqrt(curr_n);
        aggregate_sust.(band_name).cohort(g).subj_data     = subj_mean_sust;
        aggregate_sust.(band_name).cohort(g).subj_dir_data = sust_dir_mean;

        sig_components = conserved_dirs;
        num_sig        = m_cons;

        if exist('fid_sum', 'var') && ~isempty(fid_sum) && fid_sum > 2
            [~, open_mode] = fopen(fid_sum);
            if isempty(open_mode), dest_list = 1; else, dest_list = [1, fid_sum]; end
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
                for c_idx = 1:n_conds
                    c_str = cfg.all_conds{c_idx};
                    fprintf(dest, '%-10s | %6.3f   | %+6.3f   | %+6.1f ms              | %6.2f%%\n', ...
                        c_str, grp_mean_G(c_idx), grp_mean_log_r(c_idx, k), ...
                        grp_mean_lat_dir(c_idx, k), grp_mean_sust_dir(c_idx, k));
                end
            end
        end

        % CHECKPOINT 2: SUBSPACE REDISTRIBUTION PER BAND
        figChk2 = figure('Position', [100, 100, 1400, 600], 'Visible', 'off');
        tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'normal');

        nexttile; hold on; set(gca, 'FontSize', 18);
        yline(0, 'k--', 'LineWidth', 1.8, 'DisplayName', sprintf('Ceiling (%s Test)', cfg.ref_cond));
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
        yline(0, 'k--', 'LineWidth', 1.8, 'DisplayName', sprintf('Ceiling (%s Test)', cfg.ref_cond));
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
        sgtitle(sprintf('Subspace Redistribution (Middle-10 Basis): %s %s', band_name, cfg.ref_cond), 'FontSize', 24, 'FontWeight', 'bold');

        save_base_chk2 = fullfile(group_dir, sprintf('Checkpoint2_Redistribution_%s', g_name));
        try saveas(figChk2, [save_base_chk2, '.svg']); saveas(figChk2, [save_base_chk2, '.png']); catch, end
        close(figChk2);

        % HOMOSCEDASTICITY TEST & REPEATED-MEASURES ANOVA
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
            fprintf(fid_stat, ' FIGURE 3 STATISTICAL REPORT: %s BAND (ACTIVE WINDOW: 0.0 to 1.0 s, 100ms/50ms STEP)\n', upper(band_name));
            fprintf(fid_stat, '=========================================================================================================\n\n');
        end

        for k = 1:cfg.m
            stat_dir_names{k} = sprintf('Xi_%d', k);
            Y_rm = squeeze(mean(subj_mean_traj(:, k, iWin_traj, curr_subjs), 3, 'omitnan'))';
            p_homo = vartestn(Y_rm, 'TestType', 'Bartlett', 'Display', 'off');
            stat_bartlett_p(k) = p_homo;

            if p_homo > 0.05, stat_homo_pass{k} = 'Pass'; else, stat_homo_pass{k} = 'Violated'; end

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
dest_list = 1;
fprintf('\nAll Summary Tables printed and saved to: %s\n', summary_log_file);

if isempty(raw_num_sig)
    raw_num_sig = cfg.m;
end
num_sig = raw_num_sig;

%% =========================================================================
%% TRIAL EFFECT SUMMARY & EXPORT: 1ST 10 (EARLY) vs. LAST 10 (LATE) TRIALS
%% (PROJECTED ONTO FIXED MIDDLE-10 BASIS; TWO-TAILED WILCOXON + BH-FDR)
%% =========================================================================
fprintf('\n========================================================================================================================================\n');
fprintf(' TRIAL EFFECT ANALYSIS: LAST 10 vs. FIRST 10 CLEAN TRIALS (PROJECTED ON MIDDLE-10 BASIS, n = %d)\n', length(valid_retained_subjs));
fprintf('========================================================================================================================================\n');

te_tbl_band = {}; te_tbl_cond = {}; te_tbl_logG = {}; te_tbl_G = {};
te_tbl_pG   = []; te_tbl_geom = {}; te_tbl_lat  = {}; te_tbl_sust = {};

for b_i = 1:length(bands_to_process)
    b_name = bands_to_process{b_i};
    te_b   = trial_effect_results.(b_name);
    b_dirs = te_b.conserved_dirs;
    n_bd   = length(b_dirs);
    n_s_te = length(valid_retained_subjs);

    for c_i = 1:length(cfg.all_conds)
        c_str  = cfg.all_conds{c_i};
        c_disp = clean_name(c_str);

        % 1. Global Gain Late/Early: test log(V_late / V_early) vs. 0
        lg_vec = te_b.logG_le(c_i, :);
        lg_vec = lg_vec(isfinite(lg_vec));
        g_vec  = te_b.G_late_early(c_i, :);
        g_vec  = g_vec(isfinite(g_vec));
        p_g    = 1.0;
        if length(lg_vec) > 1
            p_g = signrank(lg_vec, 0, 'tail', 'both');
        end
        logG_str = sprintf('%+.3f +/- %.3f', mean(lg_vec), std(lg_vec)/sqrt(length(lg_vec)));
        G_str    = sprintf('%.2f +/- %.2f (p=%.3f)', mean(g_vec), std(g_vec)/sqrt(length(g_vec)), p_g);

        % 2. Per-direction log(v_late / v_early) across conserved modes
        lr_m = nan(n_bd, 1); p_lr = ones(n_bd, 1);
        for k_i = 1:n_bd
            kd = b_dirs(k_i);
            dv = squeeze(te_b.logr_le(c_i, kd, :));
            dv = dv(isfinite(dv));
            lr_m(k_i) = mean(dv);
            if length(dv) > 1, p_lr(k_i) = signrank(dv, 0, 'tail', 'both'); end
        end
        q_lr = bh_fdr_vec(p_lr);
        [mp_lr, bi_lr] = min(p_lr);
        geom_str = sprintf('[%+.2f, %+.2f] (min p=%.3f @ Xi_%d, q=%.3f)', ...
            min(lr_m), max(lr_m), mp_lr, b_dirs(bi_lr), q_lr(bi_lr));

        % 3. Peak Latency Shift (Late - Early, ms) for delivered conditions
        if ismember(c_str, {'P1', 'P2_500', 'P3_500'})
            dl_m = nan(n_bd, 1); p_dl = ones(n_bd, 1);
            for k_i = 1:n_bd
                kd = b_dirs(k_i);
                dv = squeeze(te_b.dlat_le(c_i, kd, :));
                dv = dv(isfinite(dv));
                dl_m(k_i) = mean(dv);
                if length(dv) > 1, p_dl(k_i) = signrank(dv, 0, 'tail', 'both'); end
            end
            q_dl = bh_fdr_vec(p_dl);
            [mp_dl, bi_dl] = min(p_dl);
            lat_str = sprintf('[%+.1f, %+.1f] ms (min p=%.3f @ Xi_%d, q=%.3f)', ...
                min(dl_m), max(dl_m), mp_dl, b_dirs(bi_dl), q_dl(bi_dl));
        else
            lat_str = 'N/A (Withheld)';
        end

        % 4. Sustained Share Shift (Late - Early, %)
        ds_m = nan(n_bd, 1); p_ds = ones(n_bd, 1);
        for k_i = 1:n_bd
            kd = b_dirs(k_i);
            dv = squeeze(te_b.sust_late(c_i, kd, :) - te_b.sust_early(c_i, kd, :));
            dv = dv(isfinite(dv));
            ds_m(k_i) = mean(dv);
            if length(dv) > 1, p_ds(k_i) = signrank(dv, 0, 'tail', 'both'); end
        end
        q_ds = bh_fdr_vec(p_ds);
        [mp_ds, bi_ds] = min(p_ds);
        sust_str = sprintf('[%+.2f, %+.2f]%% (min p=%.3f @ Xi_%d, q=%.3f)', ...
            min(ds_m), max(ds_m), mp_ds, b_dirs(bi_ds), q_ds(bi_ds));

        te_tbl_band{end+1, 1} = b_name; %#ok<AGROW>
        te_tbl_cond{end+1, 1} = c_disp; %#ok<AGROW>
        te_tbl_logG{end+1, 1} = logG_str; %#ok<AGROW>
        te_tbl_G{end+1, 1}    = G_str; %#ok<AGROW>
        te_tbl_pG(end+1, 1)   = round(p_g, 4); %#ok<AGROW>
        te_tbl_geom{end+1, 1} = geom_str; %#ok<AGROW>
        te_tbl_lat{end+1, 1}  = lat_str; %#ok<AGROW>
        te_tbl_sust{end+1, 1} = sust_str; %#ok<AGROW>

        fprintf('%-15s | %-12s | logG(L/E): %-16s | G(L/E): %-22s | logR: %-42s | dLat: %s\n', ...
            b_name, c_disp, logG_str, G_str, geom_str, lat_str);
    end
end

Table_TrialEffect = table(te_tbl_band, te_tbl_cond, te_tbl_logG, te_tbl_G, te_tbl_pG, ...
    te_tbl_geom, te_tbl_lat, te_tbl_sust, ...
    'VariableNames', {'Band', 'Condition', 'LogG_Late_vs_Early', 'Gain_Late_vs_Early', ...
    'p_Wilcoxon_LogG', 'LogR_Late_vs_Early_Range', 'DeltaLatency_LateMinusEarly_ms', 'DeltaSustained_LateMinusEarly_Pct'});
writetable(Table_TrialEffect, fullfile(output_path, 'Trial_Effect_First10_vs_Last10.csv'));
save(fullfile(output_path, 'Trial_Effect_First10_vs_Last10.mat'), 'trial_effect_results', 'Table_TrialEffect', 'valid_retained_subjs', '-v7.3');
fprintf('  -> Saved Trial Effect table & results to: %s\n', fullfile(output_path, 'Trial_Effect_First10_vs_Last10.csv'));

%% =========================================================================
%% SINGLE-TRIAL POWER COVARIANCE (FIXED MIDDLE-10 BASIS, BASELINE-REFERENCED)
%% =========================================================================
fprintf('\n==================================================================================\n');
fprintf(' RUNNING SINGLE-TRIAL POWER COVARIANCE ANALYSIS (25 ms SMOOTHING, MIDDLE-10 BASIS)\n');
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

    Xi_raw_p   = nan(cfg.num_ch, cfg.m, num_sub);
    C_sub_p    = nan(cfg.num_ch, cfg.num_ch, num_sub);
    pow_splits = struct();

    % 1. Middle-10 concatenated baseline-referenced channel-channel covariance per subject
    for s = valid_retained_subjs
        X_concat_A = [];
        for c_p = 1:length(cfg.all_conds)
            c_pname = cfg.all_conds{c_p};
            raw_c   = cur_data.(c_pname){s};
            valid_c = find(~isnan(squeeze(raw_c(1, 1, :))));
            n_val   = length(valid_c);

            n_mid     = min(cfg.nBasisTrials, n_val);
            mid_start = floor((n_val - n_mid) / 2) + 1;
            mid_idx   = valid_c(mid_start : (mid_start + n_mid - 1));

            rem_idx   = setdiff(valid_c, mid_idx, 'stable');
            n_edge_t  = min(7, floor(length(rem_idx) / 2));
            if n_edge_t >= 1
                test_idx = [rem_idx(1:n_edge_t); rem_idx(end - n_edge_t + 1 : end)];
            else
                test_idx = rem_idx;
            end

            pow_splits(s).(c_pname).mid_idx  = mid_idx;
            pow_splits(s).(c_pname).test_idx = test_idx;

            pow_avg_A  = mean(raw_c(:, :, mid_idx), 3, 'omitnan');
            b_pow_A    = mean(pow_avg_A(:, iBase), 2, 'omitnan');
            X_cA_bc    = pow_avg_A(:, iWin) - b_pow_A;
            X_concat_A = [X_concat_A, X_cA_bc]; %#ok<AGROW>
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

    % 4. Held-out non-basis projection onto fixed Middle-10 basis (no 50x re-averaging)
    n_c_p     = length(cfg.all_conds);
    G_sp_p    = nan(n_c_p, cfg.nRep, num_sub);
    logr_sp_p = nan(n_c_p, cfg.m, cfg.nRep, num_sub);
    logs_sp_p = nan(n_c_p, length(cons_p), cfg.nRep, num_sub);

    for subj = valid_retained_subjs
        Xi_rep = Xi_al_p(:, :, subj);
        rep    = 1;

        pow_B  = mean(cur_data.(cfg.ref_cond){subj}(:, :, pow_splits(subj).(cfg.ref_cond).test_idx), 3, 'omitnan');
        b_B    = mean(pow_B(:, iBase), 2, 'omitnan');
        XB_bc  = pow_B(:, iWin) - b_B;
        v_ceil = sum((Xi_rep' * XB_bc).^2, 2) / T_win;
        V_ceil = sum(v_ceil(cons_p));
        s_ceil = v_ceil(cons_p) / (V_ceil + eps);

        for c = 1:n_c_p
            cond   = cfg.all_conds{c};
            pow_k  = mean(cur_data.(cond){subj}(:, :, pow_splits(subj).(cond).test_idx), 3, 'omitnan');
            b_k    = mean(pow_k(:, iBase), 2, 'omitnan');
            Xk_bc  = pow_k(:, iWin) - b_k;

            v_k    = sum((Xi_rep' * Xk_bc).^2, 2) / T_win;
            V_k    = sum(v_k(cons_p));
            s_k    = v_k(cons_p) / (V_k + eps);

            G_sp_p(c, rep, subj)        = V_k / (V_ceil + eps);
            logr_sp_p(c, :, rep, subj)  = log((v_k + eps) ./ (v_ceil + eps));
            logs_sp_p(c, :, rep, subj)  = log((s_k + eps) ./ (s_ceil + eps));
        end
    end

    logG_subj_p = reshape(mean(log(G_sp_p(:, :, valid_retained_subjs) + eps), 2, 'omitnan'), [n_c_p, n_ret_pow]);
    G_subj_p    = exp(logG_subj_p);
    logr_subj_p = reshape(mean(logr_sp_p(:, :, :, valid_retained_subjs), 3, 'omitnan'), [n_c_p, cfg.m, n_ret_pow]);
    logs_subj_p = reshape(mean(logs_sp_p(:, :, :, valid_retained_subjs), 3, 'omitnan'), [n_c_p, length(cons_p), n_ret_pow]);

    pow_results.(b_name).G_subj     = G_subj_p;
    pow_results.(b_name).logG_subj  = logG_subj_p;
    pow_results.(b_name).logr_subj  = logr_subj_p;
    pow_results.(b_name).logs_subj  = logs_subj_p;
    pow_results.(b_name).cons_dirs  = cons_p;
    pow_results.(b_name).p_vals     = p_vals_p;
    pow_results.(b_name).true_sim   = true_sim_p;
    pow_results.(b_name).Xi_aligned = Xi_al_p;
    pow_results.(b_name).Xi_bar     = Xi_bar_p;

    m_show = min(3, cfg.m);
    fprintf('  Condition    | Gain (G +/- SEM)          | log(r_1..%d) [min 2-tail p, BH q]\n', m_show);
    fprintf('  -------------------------------------------------------------------------------\n');
    for c_i = 1:n_c_p
        g_v    = G_subj_p(c_i, :);
        logg_v = logG_subj_p(c_i, :);
        p_g    = 1.0;
        if c_i > 1, p_g = signrank(logg_v, 0, 'tail', 'both'); end
        p_lr = ones(1, m_show); m_lr = zeros(1, m_show);
        for k = 1:m_show
            dv = squeeze(logr_subj_p(c_i, k, :));
            m_lr(k) = mean(dv, 'omitnan');
            if c_i > 1, p_lr(k) = signrank(dv, 0, 'tail', 'both'); end
        end
        q_lr = bh_fdr_vec(p_lr);
        [mp, bi] = min(p_lr);
        fprintf('  %-12s | %.2f +/- %.2f (p=%.3f)    | [%+.2f, %+.2f] (min p=%.3f @ Xi_%d, q=%.3f)\n', ...
            clean_name(cfg.all_conds{c_i}), mean(g_v,'omitnan'), std(g_v,0,'omitnan')/sqrt(n_ret_pow), ...
            p_g, min(m_lr), max(m_lr), mp, bi, q_lr(bi));
    end
end

save(fullfile(output_path, 'SingleTrialPower_25ms_Results.mat'), 'pow_results', 'valid_retained_subjs');

%% =========================================================================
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
fig_data.aggregate_log_s        = aggregate_log_s;
fig_data.aggregate_G            = aggregate_G;
fig_data.aggregate_lat          = aggregate_lat;
fig_data.aggregate_sust         = aggregate_sust;
fig_data.data_all_conds         = data_all_conds;
fig_data.pow_results            = pow_results;
fig_data.trial_effect           = trial_effect_results;
fig_data.Xi_static_by_band      = Xi_static_by_band;
fig_data.Xi_tmpl_by_band        = Xi_tmpl_by_band;
fig_data.trial_splits_by_band   = trial_splits_by_band;

% Run time-resolved dynamic covariance (100 ms window, 50 ms step) with Hungarian matching
dyn_results          = run_dynamic_subspace_cov(fig_data);
fig_data.dyn_results = dyn_results;

fig_data_file = fullfile(output_path, 'manuscript_figure_data.mat');
save(fig_data_file, 'fig_data', '-v7.3');
tables_out = generate_manuscript_tables(fig_data);
fprintf('\nSaved consolidated figure workspace to: %s\n', fig_data_file);

if run_manuscript_figures
    fprintf('\n======================================================\n');
    fprintf(' GENERATING ALL MANUSCRIPT & SUPPLEMENTAL FIGURES\n');
    fprintf('======================================================\n');
    plot_figure_1(fig_data);
    plot_figure_2(fig_data);
    plot_figure_3(fig_data);
    plot_figure_4(fig_data);
    plot_figure_4C_redistribution(fig_data);
    plot_supp_figure_2(fig_data);
    plot_figure_5(fig_data);
    plot_trial_effect(fig_data);
    plot_dynamic_subspace_cov(fig_data, dyn_results);
    fprintf('\nAll manuscript figures generated successfully.\n');
end

