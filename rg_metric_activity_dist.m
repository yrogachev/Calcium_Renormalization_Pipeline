function h = rg_metric_activity_dist(X, phi_bins)

% filter for only positive values (non zero activity)
phi_vals = X(X > 0);

% counts 
counts = histcounts(phi_vals, phi_bins);

% get bin widths for normalization (probability must be 1 under whole curve)
bin_widths = diff(phi_bins);


h = counts ./ (sum(counts) .* bin_widths); % this probability density of nonzero activity for distribution plot

end