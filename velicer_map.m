function [num_factors, map_values] = velicer_map(data)
% VELICER_MAP Determines the number of factors to retain using Velicer's (1976) MAP test.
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
