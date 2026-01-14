function C = rg_metric_autocorr(X_chunks, max_lag)


C = zeros(max_lag + 1, 1);




% loop over time lags
for lag = 0:max_lag
    total_sum = 0;
    total_count = 0;
    




    % loop over every data chunk
    for m = 1:numel(X_chunks)
        X = X_chunks{m};
        
        % skip empty chunks
        if isempty(X)
            continue
        end
        
        T = size(X, 1);
        
        % skip if chunk is shorter than lag
        if T <= lag
            continue
        end
        
        % subtract mean from signals ignoring nans
        Xc = X - mean(X, 1, 'omitnan');
        
        % define time shifted windows
        A = Xc(1:T-lag, :);
        B = Xc(1+lag:T, :);
        
        P = A .* B;
        
        % keep only valid finite entries
        good = isfinite(P);
        total_sum = total_sum + sum(P(good));
        total_count = total_count + sum(good(:));
    end
    



    % average if data exists
    if total_count > 0
        C(lag + 1) = total_sum / total_count;
    else
        C(lag + 1) = NaN;
    end
end





end