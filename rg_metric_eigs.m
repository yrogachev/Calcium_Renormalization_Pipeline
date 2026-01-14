function lambda_mean = rg_metric_eigs(members, X0)

num_clusters = numel(members);
K = numel(members{1});

% matrix for eigenvalues
eig_mat = zeros(K, num_clusters);




% loop over each cluster to compute internal covariance
for j = 1:num_clusters

    idx = members{j};
    
    % extract original signals for these members
    Y = X0(:, idx);
    
    % demean (ignore nans)
    Yc = Y - mean(Y, 1, 'omitnan');
    
    % covariance matrix
    C = (Yc' * Yc) / size(Yc, 1);
    
    % clean non finite values
    C(~isfinite(C)) = 0;
    
    % eigenvalues
    ev = eig(C);
    
    % sort descending
    ev = sort(ev, 'descend');
    
    % ensure positive for log plots
    ev = max(ev, eps);
    
    eig_mat(:, j) = ev;
end





% average spectra across all clusters
lambda_mean = mean(eig_mat, 2);

end