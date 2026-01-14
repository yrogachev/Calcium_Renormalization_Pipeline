function results = rg_coarse_grain(X, X_raw, X_chunks, X0, num_steps, num_signals)





% analysis parameters
num_bins = 1000;
phi_bins = linspace(0, 8, num_bins + 1);
target_Ks_time = 2.^(0:num_steps); 

% calculate max lag for autocorrelation
chunk_lengths = cellfun(@(x) size(x, 1), X_chunks);
min_chunk_len = min(chunk_lengths(chunk_lengths > 0));
max_lag = min(300, min_chunk_len - 1);

% initial state (step 0, K=1)
members = num2cell(1:num_signals);
results.K_vals(1) = 1;







%% 
results.K_vals = zeros(num_steps + 1, 1);
results.Psilence = zeros(num_steps + 1, 1);
results.phi_hist = zeros(num_steps + 1, num_bins);
results.lambda_mean = cell(num_steps + 1, 1);
results.Ccurves = containers.Map('KeyType','double','ValueType','any');
results.taus = containers.Map('KeyType','double','ValueType','double');
results.phi_bins = phi_bins;
results.phi_centers = 0.5 * (phi_bins(1:end-1) + phi_bins(2:end));
results.target_Ks = target_Ks_time;





%% analysis pre coarse grained data
results.Psilence(1) = rg_metric_silence(X_raw);
results.phi_hist(1, :) = rg_metric_activity_dist(X, phi_bins);
results.lambda_mean{1} = rg_metric_eigs(members, X0);

if ismember(1, target_Ks_time)
    C1 = rg_metric_autocorr(X_chunks, max_lag);
    results.Ccurves(1) = C1;
    results.taus(1) = rg_get_tau(C1, 1/exp(1));
end









%% coarse graining loop


for step = 1:num_steps;

    % current cluster size
    K_curr = 2^step;
    results.K_vals(step + 1) = K_curr;
    
    % subtract mean from each signal for correlation
    X_centered = X - mean(X, 1);
    
    % correlation matrix (remove diagonal since ofcourse most correlated pairs are signals with themselves which is trivial)
    C = corrcoef(X_centered);
    Ncurr = size(C, 1);
    C = C - eye(Ncurr);
    
    
    % get upper triangle indices (since matrix is symmetric)
    [ii, jj] = find(triu(ones(Ncurr), 1));
    corr_vals = C(sub2ind([Ncurr Ncurr], ii, jj));
    
    % sort pairs by correlation in descending order
    [~, order] = sort(corr_vals, 'descend');
    



    % greedy pairing
    used = false(1, Ncurr);
    nPairs = floor(Ncurr / 2);
    pairs = zeros(nPairs, 2);
    pcount = 0;
    
    for idx = 1:numel(order)
        a = ii(order(idx));
        b = jj(order(idx));
        if ~used(a) && ~used(b)
            pcount = pcount + 1;
            pairs(pcount, :) = [a b];
            used(a) = true;
            used(b) = true;
            if pcount == nPairs
                break
            end
        end
    end
    





    % truncate to found pairs
    pairs = pairs(1:pcount, :);
    nPairs = pcount;
    
    % update membership
    members_new = cell(1, nPairs);
    for k = 1:nPairs

        members_new{k} = [members{pairs(k,1)} members{pairs(k,2)}];
    end
    members = members_new;
    
    % sum pairs
    sum_norm_all = X(:, pairs(:, 1)) + X(:, pairs(:, 2));
    sum_raw_all = X_raw(:, pairs(:, 1)) + X_raw(:, pairs(:, 2));
    
    X_new = sum_norm_all;
    X_raw_new = sum_raw_all;
    
    % calculate renormalization factors 
    mask_nonzero = X_new ~= 0; 
    X_clean = X_new;
    X_clean(~mask_nonzero) = 0;
    
    sum_vals = sum(X_clean, 1);
    count_vals = sum(mask_nonzero, 1);
    avg_vals = sum_vals ./ count_vals;
    







    % deal with division by zero for silent clusters
    avg_vals(avg_vals == 0 | ~isfinite(avg_vals)) = 1; 
    
    % apply renormalization 
    X = X_new ./ avg_vals;
    X_raw = X_raw_new;
    




    % update time chunks
    X_chunks = cellfun(@(x) (x(:, pairs(:,1)) + x(:, pairs(:,2))) ./ avg_vals, ...
                       X_chunks, 'UniformOutput', false);
               



%% process and compute values for analysis

    results.Psilence(step + 1) = rg_metric_silence(X_raw);
    results.phi_hist(step + 1, :) = rg_metric_activity_dist(X, phi_bins);
    results.lambda_mean{step + 1} = rg_metric_eigs(members, X0);
    
    if ismember(K_curr, target_Ks_time)
        CK = rg_metric_autocorr(X_chunks, max_lag);
        results.Ccurves(K_curr) = CK;
        results.taus(K_curr) = rg_get_tau(CK, 1/exp(1));
    end









end
end


























