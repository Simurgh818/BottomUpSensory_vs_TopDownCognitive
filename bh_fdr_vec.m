function q_vec = bh_fdr_vec(p_vec)
% BH_FDR_VEC Benjamini-Hochberg false discovery rate adjustment for a p-value vector.

m = length(p_vec);
[p_sort, sort_idx] = sort(p_vec(:));
q_sort = p_sort .* (m ./ (1:m)');
for k_d = (m - 1):-1:1
    q_sort(k_d) = min(q_sort(k_d), q_sort(k_d + 1));
end
q_vec = ones(size(p_vec));
q_vec(sort_idx) = min(1, q_sort);
end
