function dyn_results = run_dynamic_subspace_cov(fig_data)
% RUN_DYNAMIC_SUBSPACE_COV Performs time-resolved (dynamic) channel-by-channel
% covariance eigendecomposition on a sliding 100 ms window with a 50 ms step,
% applying Hungarian (matchpairs) component matching + sign alignment across
% consecutive windows and across subjects, then projecting held-out non-basis
% trials onto each window's dynamic spatial basis.
%
%   Usage:
%     dyn_results = run_dynamic_subspace_cov(fig_data)  % called from main script
%     dyn_results = run_dynamic_subspace_cov()          % standalone from saved workspace

if nargin < 1 || isempty(fig_data)
    fig_data = local_load_dyn_fig_data();
end

cfg              = fig_data.cfg;
output_path      = fig_data.output_path;
time_s           = fig_data.time_s;
valid_subjs      = fig_data.valid_retained_subjs;
bands_to_process = fig_data.bands_to_process;
data_all_conds   = fig_data.data_all_conds;
conserved_by_bd  = fig_data.conserved_dirs_by_band;

% --- Dynamic Covariance Window Configuration (defaults: 100 ms win, 50 ms step) ---
if ~isfield(cfg, 'dyn_win')        || isempty(cfg.dyn_win),        cfg.dyn_win        = 0.100; end
if ~isfield(cfg, 'dyn_step')       || isempty(cfg.dyn_step),       cfg.dyn_step       = 0.050; end
if ~isfield(cfg, 'dyn_range')      || isempty(cfg.dyn_range),      cfg.dyn_range      = [-0.200, 1.000]; end
if ~isfield(cfg, 'dyn_match_mode') || isempty(cfg.dyn_match_mode), cfg.dyn_match_mode = 'sequential'; end
if ~isfield(cfg, 'nBasisTrials')   || isempty(cfg.nBasisTrials),   cfg.nBasisTrials   = 10; end

win_pts_d  = max(1, round(cfg.dyn_win  * cfg.fs));
step_pts_d = max(1, round(cfg.dyn_step * cfg.fs));

idx_start  = find(time_s >= cfg.dyn_range(1), 1, 'first');
idx_end    = find(time_s <= cfg.dyn_range(2), 1, 'last');
w_starts   = idx_start : step_pts_d : (idx_end - win_pts_d + 1);
n_win      = length(w_starts);
t_centers  = time_s(w_starts + floor(win_pts_d / 2));
t_edges    = [time_s(w_starts)', time_s(w_starts + win_pts_d - 1)'];

iBase      = (time_s >= cfg.base(1)) & (time_s < cfg.base(2));
n_ret      = length(valid_subjs);
n_conds    = length(cfg.all_conds);
ref_c_idx  = find(strcmp(cfg.all_conds, cfg.ref_cond), 1);
triu_mask  = triu(true(n_ret), 1);

covCentered = @(X) ((X - mean(X, 2)) * (X - mean(X, 2))') / size(X, 2);

fprintf('\n==================================================================================\n');
fprintf(' RUNNING DYNAMIC COVARIANCE SUBSPACE ANALYSIS (%.0f ms WIN, %.0f ms STEP, %d WINDOWS)\n', ...
    cfg.dyn_win * 1000, cfg.dyn_step * 1000, n_win);
fprintf(' Temporal Matching Mode: %s (Hungarian matchpairs on |cos sim|)\n', upper(cfg.dyn_match_mode));
fprintf('==================================================================================\n');

dyn_results = struct();
dyn_results.cfg           = cfg;
dyn_results.t_centers     = t_centers;
dyn_results.t_edges       = t_edges;
dyn_results.w_starts      = w_starts;
dyn_results.win_pts       = win_pts_d;
dyn_results.step_pts      = step_pts_d;
dyn_results.valid_subjs   = valid_subjs;

summary_rows = {};

for b_idx = 1:length(bands_to_process)
    band_name    = bands_to_process{b_idx};
    current_data = data_all_conds.(band_name);
    group_dir    = fullfile(output_path, 'group', band_name, 'Universal_5D');

    if isfield(conserved_by_bd, band_name) && ~isempty(conserved_by_bd.(band_name))
        cons_dirs = conserved_by_bd.(band_name);
    else
        cons_dirs = 1:min(3, cfg.m);
    end
    m_cons = length(cons_dirs);

    % Load static template & aligned subject bases as anchor reference
    Xi_static_tmpl  = [];
    Xi_static_subjs = [];
    if isfield(fig_data, 'Xi_tmpl_by_band') && isfield(fig_data.Xi_tmpl_by_band, band_name)
        Xi_static_tmpl = fig_data.Xi_tmpl_by_band.(band_name);
    elseif exist(fullfile(group_dir, 'spectra.mat'), 'file')
        S_sp = load(fullfile(group_dir, 'spectra.mat'), 'Xi_template');
        if isfield(S_sp, 'Xi_template'), Xi_static_tmpl = S_sp.Xi_template; end
    end

    if isfield(fig_data, 'Xi_static_by_band') && isfield(fig_data.Xi_static_by_band, band_name)
        Xi_static_subjs = fig_data.Xi_static_by_band.(band_name);
    elseif exist(fullfile(group_dir, 'subj_subj_similarity.mat'), 'file')
        S_sim = load(fullfile(group_dir, 'subj_subj_similarity.mat'), 'Xi_aligned');
        if isfield(S_sim, 'Xi_aligned'), Xi_static_subjs = S_sim.Xi_aligned; end
    end

    % Load or reconstruct deterministic Middle-10 basis & held-out test trial splits
    trial_splits_band = [];
    if isfield(fig_data, 'trial_splits_by_band') && isfield(fig_data.trial_splits_by_band, band_name)
        trial_splits_band = fig_data.trial_splits_by_band.(band_name);
    elseif exist(fullfile(group_dir, 'spectra.mat'), 'file')
        S_sp2 = load(fullfile(group_dir, 'spectra.mat'), 'trial_splits_band');
        if isfield(S_sp2, 'trial_splits_band'), trial_splits_band = S_sp2.trial_splits_band; end
    end

    % Precompute baseline-corrected Middle-10 ERPs and Held-Out Test ERPs per subject/condition
    erp_mid  = cell(n_conds, n_ret);
    erp_test = cell(n_conds, n_ret);

    for s_i = 1:n_ret
        s = valid_subjs(s_i);
        for c = 1:n_conds
            c_name = cfg.all_conds{c};
            raw_c  = current_data.(c_name){s};

            if ~isempty(trial_splits_band) && length(trial_splits_band) >= s && isfield(trial_splits_band(s), c_name)
                mid_idx  = trial_splits_band(s).(c_name).mid_idx;
                test_idx = trial_splits_band(s).(c_name).test_idx;
            else
                valid_c   = find(~isnan(squeeze(raw_c(1, 1, :))));
                n_val     = length(valid_c);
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
            end

            e_m = mean(raw_c(:, :, mid_idx), 3, 'omitnan');
            e_t = mean(raw_c(:, :, test_idx), 3, 'omitnan');
            erp_mid{c, s_i}  = e_m - mean(e_m(:, iBase), 2, 'omitnan');
            erp_test{c, s_i} = e_t - mean(e_t(:, iBase), 2, 'omitnan');
        end
    end

    % Preallocate dynamic outputs for this band
    Xi_tmpl_dyn          = nan(cfg.num_ch, cfg.m, n_win);
    Xi_dyn               = nan(cfg.num_ch, cfg.m, n_win, n_ret);
    lam_frac_dyn         = nan(cfg.m, n_win, n_ret);
    tmpl_perm_log        = nan(n_win, cfg.m);
    subj_perm_log        = nan(n_ret, cfg.m, n_win);

    tmpl_cos_prev        = nan(cfg.m, n_win);
    tmpl_cos_static      = nan(cfg.m, n_win);
    subj_cos_prev        = nan(cfg.m, n_win, n_ret);
    subj_cos_static      = nan(cfg.m, n_win, n_ret);
    cross_subj_sim_dyn   = nan(cfg.m, n_win);
    subspace_ang_prev    = nan(1, n_win);
    subspace_ang_static  = nan(1, n_win);

    v_dyn                = nan(n_conds, cfg.m, n_win, n_ret);
    G_dyn                = nan(n_conds, n_win, n_ret);
    logG_dyn             = nan(n_conds, n_win, n_ret);
    logr_dyn             = nan(n_conds, cfg.m, n_win, n_ret);
    logs_dyn             = nan(n_conds, m_cons, n_win, n_ret);

    % =====================================================================
    % SLIDING-WINDOW DYNAMIC COVARIANCE & HUNGARIAN MATCHING LOOP
    % =====================================================================
    for w = 1:n_win
        idx_w = w_starts(w) : (w_starts(w) + win_pts_d - 1);

        Xi_raw_w   = nan(cfg.num_ch, cfg.m, n_ret);
        C_norm_w   = nan(cfg.num_ch, cfg.num_ch, n_ret);
        lam_frac_w = nan(cfg.m, n_ret);

        % 1. Per-subject dynamic covariance & eigendecomposition in window w
        for s_i = 1:n_ret
            X_cat_w = [];
            for c = 1:n_conds
                X_cat_w = [X_cat_w, erp_mid{c, s_i}(:, idx_w)]; %#ok<AGROW>
            end
            C_w = covCentered(X_cat_w);
            C_w = (C_w + C_w') / 2;
            C_norm_w(:, :, s_i) = C_w / (trace(C_w) + eps);

            [V_w, D_w] = eig(C_w, 'vector');
            [lam_w, ord_w] = sort(real(D_w), 'descend');
            V_w = real(V_w(:, ord_w));

            Xi_raw_w(:, :, s_i) = V_w(:, 1:cfg.m);
            lam_frac_w(:, s_i)  = lam_w(1:cfg.m) / (sum(max(lam_w, 0)) + eps);
        end

        % 2. Group covariance template for window w
        C_grp_w = mean(C_norm_w, 3, 'omitnan');
        C_grp_w = (C_grp_w + C_grp_w') / 2;
        [Vt, Dt]    = eig(C_grp_w, 'vector');
        [~, ord_t]  = sort(real(Dt), 'descend');
        Xi_tmpl_raw = real(Vt(:, ord_t(1:cfg.m)));

        % 3. Temporal Hungarian matching for the window-w group template
        if w == 1
            if ~isempty(Xi_static_tmpl)
                Xi_ref_t = Xi_static_tmpl;
            else
                Xi_ref_t = Xi_tmpl_raw;
            end
        else
            if strcmpi(cfg.dyn_match_mode, 'static_anchor') && ~isempty(Xi_static_tmpl)
                Xi_ref_t = Xi_static_tmpl;
            else
                % Default 'sequential': match window w to window w-1
                Xi_ref_t = Xi_tmpl_dyn(:, :, w - 1);
            end
        end

        cost_t   = 1 - abs(Xi_ref_t' * Xi_tmpl_raw);
        pairs_t  = matchpairs(cost_t, 10);
        [~, pot] = sort(pairs_t(:, 1), 'ascend');
        perm_t   = pairs_t(pot, 2)';
        tmpl_perm_log(w, :) = perm_t;

        Xi_tmpl_w = Xi_tmpl_raw(:, perm_t);
        for k = 1:cfg.m
            if dot(Xi_tmpl_w(:, k), Xi_ref_t(:, k)) < 0
                Xi_tmpl_w(:, k) = -Xi_tmpl_w(:, k);
            end
        end
        Xi_tmpl_dyn(:, :, w) = Xi_tmpl_w;

        % Template temporal stability metrics
        if ~isempty(Xi_static_tmpl)
            for k = 1:cfg.m
                tmpl_cos_static(k, w) = abs(dot(Xi_tmpl_w(:, k), Xi_static_tmpl(:, k)));
            end
            subspace_ang_static(w) = rad2deg(subspace(Xi_tmpl_w(:, cons_dirs), Xi_static_tmpl(:, cons_dirs)));
        end
        if w > 1
            for k = 1:cfg.m
                tmpl_cos_prev(k, w) = abs(dot(Xi_tmpl_w(:, k), Xi_tmpl_dyn(:, k, w - 1)));
            end
            subspace_ang_prev(w) = rad2deg(subspace(Xi_tmpl_w(:, cons_dirs), Xi_tmpl_dyn(:, cons_dirs, w - 1)));
        end

        % 4. Cross-subject Hungarian matching within window w against Xi_tmpl_w
        for s_i = 1:n_ret
            s    = valid_subjs(s_i);
            Xi_s = Xi_raw_w(:, :, s_i);

            cost_s   = 1 - abs(Xi_tmpl_w' * Xi_s);
            pairs_s  = matchpairs(cost_s, 10);
            [~, pos] = sort(pairs_s(:, 1), 'ascend');
            perm_s   = pairs_s(pos, 2)';
            subj_perm_log(s_i, :, w) = perm_s;

            Xi_m = Xi_s(:, perm_s);
            for k = 1:cfg.m
                if dot(Xi_m(:, k), Xi_tmpl_w(:, k)) < 0
                    Xi_m(:, k) = -Xi_m(:, k);
                end
            end

            Xi_dyn(:, :, w, s_i)     = Xi_m;
            lam_frac_dyn(:, w, s_i)  = lam_frac_w(perm_s, s_i);

            if w > 1
                for k = 1:cfg.m
                    subj_cos_prev(k, w, s_i) = abs(dot(Xi_m(:, k), Xi_dyn(:, k, w - 1, s_i)));
                end
            end
            if ~isempty(Xi_static_subjs)
                for k = 1:cfg.m
                    subj_cos_static(k, w, s_i) = abs(dot(Xi_m(:, k), Xi_static_subjs(:, k, s)));
                end
            end
        end

        % Cross-subject pairwise |cosine similarity| at window w
        for k = 1:cfg.m
            Uk = squeeze(Xi_dyn(:, k, w, :)); % [32 x n_ret]
            Sk = abs(Uk' * Uk);
            cross_subj_sim_dyn(k, w) = mean(Sk(triu_mask));
        end

        % 5. Held-out non-basis projections onto window w's dynamic basis
        for s_i = 1:n_ret
            Xi_w   = Xi_dyn(:, :, w, s_i);
            XB_w   = erp_test{ref_c_idx, s_i}(:, idx_w);
            v_ceil = mean((Xi_w' * XB_w).^2, 2, 'omitnan');
            V_ceil = sum(v_ceil(cons_dirs));
            s_ceil = v_ceil(cons_dirs) / (V_ceil + eps);

            for c = 1:n_conds
                Xk_w = erp_test{c, s_i}(:, idx_w);
                v_k  = mean((Xi_w' * Xk_w).^2, 2, 'omitnan');
                V_k  = sum(v_k(cons_dirs));
                s_k  = v_k(cons_dirs) / (V_k + eps);

                v_dyn(c, :, w, s_i)    = v_k;
                G_dyn(c, w, s_i)       = V_k / (V_ceil + eps);
                logG_dyn(c, w, s_i)    = log((V_k + eps) / (V_ceil + eps));
                logr_dyn(c, :, w, s_i) = log((v_k + eps) ./ (v_ceil + eps));
                logs_dyn(c, :, w, s_i) = log((s_k + eps) ./ (s_ceil + eps));
            end
        end
    end

    % Store band results
    B = struct();
    B.cons_dirs            = cons_dirs;
    B.Xi_tmpl_dyn          = Xi_tmpl_dyn;
    B.Xi_dyn               = Xi_dyn;
    B.lam_frac_dyn         = lam_frac_dyn;
    B.tmpl_perm_log        = tmpl_perm_log;
    B.subj_perm_log        = subj_perm_log;
    B.tmpl_cos_prev        = tmpl_cos_prev;
    B.tmpl_cos_static      = tmpl_cos_static;
    B.subj_cos_prev        = subj_cos_prev;
    B.subj_cos_static      = subj_cos_static;
    B.cross_subj_sim_dyn   = cross_subj_sim_dyn;
    B.subspace_ang_prev    = subspace_ang_prev;
    B.subspace_ang_static  = subspace_ang_static;
    B.v_dyn                = v_dyn;
    B.G_dyn                = G_dyn;
    B.logG_dyn             = logG_dyn;
    B.logr_dyn             = logr_dyn;
    B.logs_dyn             = logs_dyn;
    dyn_results.(band_name) = B;

    % Print concise Command Window summary over active [0, 1 s] windows
    iAct = (t_centers >= 0.0) & (t_centers <= 1.0);
    fprintf('\n[%s] Dynamic Covariance Summary (0.0–1.0 s active windows, n_win = %d):\n', ...
        upper(band_name), nnz(iAct));
    for k_i = 1:length(cons_dirs)
        k = cons_dirs(k_i);
        m_csim  = mean(cross_subj_sim_dyn(k, iAct), 'omitnan');
        m_prev  = mean(tmpl_cos_prev(k, iAct), 'omitnan');
        m_stat  = mean(tmpl_cos_static(k, iAct), 'omitnan');
        m_var   = mean(mean(lam_frac_dyn(k, iAct, :), 3, 'omitnan'), 'omitnan') * 100;
        fprintf('  Xi_%d | Cross-Subj |cos| = %.2f | Step-to-Step |cos| = %.2f | vs Static |cos| = %.2f | Mean Var = %.1f%%\n', ...
            k, m_csim, m_prev, m_stat, m_var);
        summary_rows(end+1, :) = {band_name, sprintf('Xi_%d', k), round(m_csim, 3), ...
            round(m_prev, 3), round(m_stat, 3), round(m_var, 2), ...
            round(mean(subspace_ang_prev(iAct), 'omitnan'), 1), ...
            round(mean(subspace_ang_static(iAct), 'omitnan'), 1)}; %#ok<AGROW>
    end
end

% Save results MAT and CSV summary table
out_mat = fullfile(output_path, 'Dynamic_Cov_100ms_50ms_Results.mat');
save(out_mat, 'dyn_results', '-v7.3');
fprintf('\n  -> Saved Dynamic Covariance results to: %s\n', out_mat);

if ~isempty(summary_rows)
    T_dyn = cell2table(summary_rows, 'VariableNames', { ...
        'Band', 'Direction', 'Mean_CrossSubj_CosSim', 'Mean_StepToStep_CosSim', ...
        'Mean_vsStatic_CosSim', 'Mean_VarExplained_Pct', ...
        'Mean_SubspaceAngle_Prev_Deg', 'Mean_SubspaceAngle_Static_Deg'});
    out_csv = fullfile(output_path, 'Dynamic_Cov_100ms_50ms_Summary.csv');
    writetable(T_dyn, out_csv);
    fprintf('  -> Saved Dynamic Covariance summary CSV to: %s\n', out_csv);
end
end

function fig_data = local_load_dyn_fig_data()
if exist('I:\', 'dir') || exist('H:\', 'dir')
    base_out = 'C:\Users\sinad\OneDrive - Georgia Institute of Technology\Dr. Sederberg MaTRIX Lab\Research Paper\';
elseif exist('G:\', 'dir')
    base_out = 'C:\Users\sdabiri\OneDrive - Georgia Institute of Technology\Dr. Sederberg MaTRIX Lab\Research Paper\';
else
    error('run_dynamic_subspace_cov:NoData', 'Pass fig_data or run condition_subspace_cov_v3_3 first.');
end
cand_paths = { ...
    fullfile(base_out, 'ch-ch_cov', 'Run4_dynamic_cov_100ms_50ms', 'manuscript_figure_data.mat'), ...
    fullfile(base_out, 'ch-ch_cov', 'Run3_trial_effect_2ms', 'manuscript_figure_data.mat'), ...
    fullfile(base_out, 'ch-ch_cov', 'manuscript_figure_data.mat')};
for p = 1:length(cand_paths)
    if exist(cand_paths{p}, 'file')
        fprintf('Loading saved figure workspace from: %s\n', cand_paths{p});
        S = load(cand_paths{p}, 'fig_data');
        fig_data = S.fig_data;
        return;
    end
end
error('run_dynamic_subspace_cov:MissingWorkspace', 'Could not locate manuscript_figure_data.mat.');
end
