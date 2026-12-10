function ratio_erp = compute_evoked_ratio(erp_a, erp_b, smooth_win)
% COMPUTE_EVOKED_RATIO Computes the smoothed Hilbert envelope ratio [nc x nt]
% safely without NaN propagation.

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
