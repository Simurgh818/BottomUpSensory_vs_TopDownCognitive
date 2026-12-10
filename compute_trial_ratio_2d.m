function ratio_2D = compute_trial_ratio_2d(X_alpha_2D, X_beta_2D, smooth_win)
% COMPUTE_TRIAL_RATIO_2D Computes the per-trial smoothed Hilbert envelope
% ratio Beta/Alpha for 2D matrices of size [nt x (nc * ntr)].

env_a = abs(hilbert(double(X_alpha_2D)));
env_b = abs(hilbert(double(X_beta_2D)));

% Zero-phase moving-average smoothing along time (dim 1)
env_a_sm = movmean(env_a, smooth_win, 1, 'omitnan');
env_b_sm = movmean(env_b, smooth_win, 1, 'omitnan');

% Floor (1e-3 of median) prevents single-trial alpha dips from creating ratio spikes
denom_floor = max(eps, 1e-3 * median(env_a_sm(:), 'omitnan'));
ratio_2D    = env_b_sm ./ (env_a_sm + denom_floor);
end
