function p = rg_metric_silence(X)

% identify zero entries
silent = X == 0;

% calculate fraction of total entries that are zero
p = sum(silent(:)) / numel(X); % this is the probability of silence for given signal matrix

end