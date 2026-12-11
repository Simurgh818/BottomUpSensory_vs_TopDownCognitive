function tables_out = generate_manuscript_tables(fig_data)
% GENERATE_MANUSCRIPT_TABLES Generates and exports PNAS Table 1, Supplemental
% Table 2 (per-direction log(r_i) two-tailed Wilcoxon + BH-FDR), and
% Supplemental Table 3 (per-condition Beta gain Bayes factors BF01).
% Can be called from `condition_subspace_cov_v2_4.m` or run standalone.

if nargin < 1 || isempty(fig_data)
    fig_data = local_load_table_fig_data();
end

cfg              = fig_data.cfg;
output_path      = fig_data.output_path;
aggregate_G      = fig_data.aggregate_G;
aggregate_log_r  = fig_data.aggregate_log_r;
aggregate_lat    = fig_data.aggregate_lat;
aggregate_sust   = fig_data.aggregate_sust;
conserved_by_bd  = fig_data.conserved_dirs_by_band;

if isfield(fig_data, 'raw_num_sig') && ~isempty(fig_data.raw_num_sig)
    raw_num_sig = fig_data.raw_num_sig;
else
    raw_num_sig = cfg.m;
end

clean_name = @(c) strrep(strrep(strrep(strrep(strrep(strrep(strrep(c, ...
    'BLT',        'Tactile-only'), ...
    'BLA',        'Auditory-only'), ...
    'P1',         'Cued'), ...
    'P2_500',     'Unpred. 500'), ...
    'P2_2000',    'Unpred. 2000'), ...
    'P3_500',     'Rand. 500'), ...
    'P3_missing', 'Rand. Null');

clean_band = @(b) strrep(strrep(b, 'BetaAlphaRatio', 'Beta/Alpha Ratio'), 'Broadband', 'Raw');
plot_bands = {'Raw', 'Alpha', 'Beta', 'BetaAlphaRatio'};

%% =========================================================================
%% PNAS TABLE 1: SUMMARY OF GAIN, GEOMETRY, TIMING & SUSTAINED SHARE
%% =========================================================================
fprintf('\n========================================================================================================================================\n');
fprintf(' PNAS TABLE 1: FREQUENCY-SPECIFIC DIVISION OF LABOR (PER-DIRECTION TWO-TAILED WILCOXON + BH-FDR ACROSS %d DIRECTIONS)\n', raw_num_sig);
fprintf('========================================================================================================================================\n');

t1_band = {}; t1_cond = {}; t1_gain = {}; t1_geom = {}; t1_lat = {}; t1_sust = {};

for b = 1:length(plot_bands)
    b_name = plot_bands{b};
    b_disp = clean_band(b_name);

    if isfield(conserved_by_bd, b_name)
        b_dirs = conserved_by_bd.(b_name);
    else
        b_dirs = 1:raw_num_sig;
    end
    n_b_dirs = length(b_dirs);

    G_mat = aggregate_G.(b_name).cohort(1).subj_data;
    if isfield(aggregate_G.(b_name).cohort(1), 'subj_log_data')
        logG_mat = aggregate_G.(b_name).cohort(1).subj_log_data;
    else
        logG_mat = log(G_mat + eps);
    end
    LR_mat = aggregate_log_r.(b_name).cohort(1).subj_data;
    LT_mat = aggregate_lat.(b_name).cohort(1).subj_dir_data;
    SU_mat = aggregate_sust.(b_name).cohort(1).subj_dir_data;

    for c_i = 1:length(cfg.all_conds)
        c_str  = cfg.all_conds{c_i};
        c_disp = clean_name(c_str);

        % 1. Global Gain (display geometric-mean G +/- SEM; test log(G) vs. 0)
        g_vals    = G_mat(c_i, :);
        logg_vals = logG_mat(c_i, :);
        p_g       = 1.000;
        if c_i > 1
            vg = isfinite(logg_vals);
            if sum(vg) > 1
                p_g = signrank(logg_vals(vg), 0, 'tail', 'both');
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
m_dirs     = raw_num_sig;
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
    if isfield(conserved_by_bd, b_name)
        b_dirs = conserved_by_bd.(b_name);
    else
        b_dirs = 1:m_dirs;
    end

    LR_mat = aggregate_log_r.(b_name).cohort(1).subj_data;

    for c_i = 1:length(supp_conds)
        c_key = supp_conds{c_i};
        c_idx = find(strcmp(cfg.all_conds, c_key), 1);
        if isempty(c_idx), continue; end

        means_k = nan(1, m_dirs);
        sems_k  = nan(1, m_dirs);
        p_dirs  = ones(1, m_dirs);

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

        q_dirs = bh_fdr_vec(p_dirs);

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
%% SUPPLEMENTAL TABLE 3: PER-CONDITION BAYES FACTORS (BF01) FOR BETA GAIN
%% =========================================================================
fprintf('\n--- BAYES FACTOR (BF_01, Evidence for Null Stability) IN BETA BAND (ON log G) ---\n');
G_beta_subjs = aggregate_G.Beta.cohort(1).subj_data;
if isfield(aggregate_G.Beta.cohort(1), 'subj_log_data')
    logG_beta_subjs = aggregate_G.Beta.cohort(1).subj_log_data;
else
    logG_beta_subjs = log(G_beta_subjs + eps);
end
n_s = size(G_beta_subjs, 2);
for c_i = 2:length(cfg.all_conds)
    lg_vec = logG_beta_subjs(c_i, :);
    [~, ~, ~, stats_t] = ttest(lg_vec, 0);
    p_sr_2t = signrank(lg_vec, 0, 'tail', 'both');
    bf01_G  = sqrt(n_s) * (1 + (stats_t.tstat^2) / (n_s - 1))^(-n_s / 2);
    fprintf('Beta Gain %-12s vs P1: Mean G = %.3f (mean logG = %+.3f) | 2-tailed signrank p = %.3f | t = %+.2f | BF_01 = %.2f\n', ...
        cfg.all_conds{c_i}, mean(G_beta_subjs(c_i, :)), mean(lg_vec), p_sr_2t, stats_t.tstat, bf01_G);
end

fprintf('\n=========================================================================================================\n');
fprintf(' SUPPLEMENTAL TABLE 3: PER-CONDITION BAYES FACTORS (BF_01) FOR BETA GAIN STABILITY (TWO-TAILED WILCOXON)\n');
fprintf('=========================================================================================================\n');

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

    diff_G = G_beta_subjs(c_i, :) - G_beta_subjs(1, :); % For reporting Delta Gain (G - 1.0)
    lg_vec = logG_beta_subjs(c_i, :);                   % Scale-symmetric log(G) for inference
    [~, ~, ~, stats_t] = ttest(lg_vec, 0);
    p_sr_2t  = signrank(lg_vec, 0, 'tail', 'both');
    bf01_val = sqrt(n_s) * (1 + (stats_t.tstat^2) / (n_s - 1))^(-n_s / 2);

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

tables_out = struct();
tables_out.Table1_PNAS    = Table1_PNAS;
tables_out.SuppTable_LogR = SuppTable_LogR;
tables_out.Supp_Table_3   = Supp_Table_3;
end

function fig_data = local_load_table_fig_data()
if exist('I:\', 'dir')
    base_out = 'C:\Users\sinad\OneDrive - Georgia Institute of Technology\Dr. Sederberg MaTRIX Lab\Research Paper\';
elseif exist('H:\', 'dir')
    base_out = 'C:\Users\sinad\OneDrive - Georgia Institute of Technology\Dr. Sederberg MaTRIX Lab\Research Paper\';
elseif exist('G:\', 'dir')
    base_out = 'C:\Users\sdabiri\OneDrive - Georgia Institute of Technology\Dr. Sederberg MaTRIX Lab\Research Paper\';
else
    error('generate_manuscript_tables:NoData', 'Pass fig_data or run condition_subspace_cov_v2_4 first.');
end
ws_f = fullfile(base_out, 'ch-ch_cov', 'manuscript_figure_data.mat');
if exist(ws_f, 'file')
    S = load(ws_f, 'fig_data');
    fig_data = S.fig_data;
else
    error('generate_manuscript_tables:MissingWorkspace', 'Could not find %s.', ws_f);
end
end
