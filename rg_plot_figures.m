function rg_plot_figures(results)






K_vals = results.K_vals;
Psilence = results.Psilence;
phi_hist = results.phi_hist;
phi_centers = results.phi_centers;
lambda_mean_all = results.lambda_mean;
Ccurves = results.Ccurves;
taus = results.taus;
target_Ks = results.target_Ks; 







%% Figure 1: Probability of Silence Scaling

valid_idx = find(K_vals > 0);
K_plot = K_vals(valid_idx);
yvals = -log(Psilence(valid_idx)); 

figure('Name', 'RG Figure 1: Silence Scaling');
loglog(K_plot, yvals, 'o', 'MarkerFaceColor', 'k');
hold on;



x_all = log10(K_plot);
y_all = log10(yvals);
mask_fit = isfinite(x_all) & isfinite(y_all);
if sum(mask_fit) > 1
    b = robustfit(x_all(mask_fit), y_all(mask_fit));
    intercept = b(1);
    beta = b(2);
    
    K_line = linspace(min(K_plot), max(K_plot), 100)';
    y_line = 10.^(beta * log10(K_line) + intercept);
    loglog(K_line, y_line, 'k-');
    
    text(K_line(round(end/3)), y_line(round(end/3)), sprintf('\\beta = %.3f', beta), ...
        'Interpreter', 'tex', 'VerticalAlignment', 'bottom', 'FontSize', 12);
end




set(gca, 'YScale', 'log', 'XScale', 'log');
ylim([0.01 1.5]); 
yticks([0.01 0.1 1]);
yticklabels({'10^{-2}', '10^{-1}', '10^0'});
xlabel('cluster size K');
ylabel('-ln P_0(K)');
title('probability of silence scaling');
grid on;
hold off;










%% Figure 2: Activity Distribution


figure('Name', 'RG Figure 2: Activity Distribution');
hold on;
leg_dist = {};
target_Ks_dist = [1, 4, 16, 64, 256];



for s = 1:numel(K_vals)
    K_curr = K_vals(s);
    if ismember(K_curr, target_Ks_dist)
        semilogy(phi_centers, phi_hist(s, :), 'LineWidth', 1.5);
        leg_dist{end+1} = ['K = ' num2str(K_curr)];
    end
end




xlabel('normalized activity');
ylabel('probability density');
title('distribution of nonzero activity');
legend(leg_dist, 'Location', 'best');
grid on;
set(gca, 'YScale', 'log');
hold off;














%% Figure 3: Eigenvalue Spectra



figure('Name', 'RG Figure 3: Eigenvalue Spectra');
hold on;
leg_eig = {};

for s = 1:numel(lambda_mean_all)
    lambda_mean = lambda_mean_all{s};
    K_curr = numel(lambda_mean);
    
    % only plot for sufficiently large clusters to see scaling
    if K_curr >= 16
        r = (1:K_curr)' ./ K_curr; % rank over K
        loglog(r, lambda_mean, '.-', 'LineWidth', 1);
        leg_eig{end+1} = ['K = ' num2str(K_curr)];
    end
end



xlabel('rank / K');
ylabel('eigenvalue');
title('eigenvalue spectra in clusters');
legend(leg_eig, 'Location', 'best');
grid on;
set(gca, 'XScale', 'log', 'YScale', 'log');
hold off;














%% Figure 4: Dynamic Scaling
figure('Name', 'RG Figure 4: Dynamic Scaling');

% plot left, 
subplot(1, 2, 1);
hold on;
leg_time = {};


target_Ks_collapse = [1, 4, 16, 64, 128]; 





% Determine max time vector based on K=1 (base curve)
if isKey(Ccurves, 1)
    base_curve = Ccurves(1);
    tvec = (0:(numel(base_curve)-1))';
else
    tvec = [];
end

if ~isempty(tvec)
    for kidx = 1:numel(target_Ks_collapse)
        Kc = target_Ks_collapse(kidx);
        
        % Check if this specific K exists in results
        if isKey(Ccurves, Kc) && isKey(taus, Kc)
            CK = Ccurves(Kc);
            tauK = taus(Kc);
            CK0 = CK(1);
            
            if CK0 > 0 && isfinite(tauK) && tauK > 0
                y = CK / CK0;
                x = tvec / tauK;
                
                
                plot(x, y, 'LineWidth', 1.5);
                
                leg_time{end+1} = ['K = ' num2str(Kc)];
            end
        end
    end
end




xlabel('t / \tau_c(K)');
ylabel('C_K(t) / C_K(0)');
title('autocorrelation collapse');
legend(leg_time, 'Location', 'best');
grid on;
xlim([0 10]); 
hold off;












% plot right,
subplot(1, 2, 2);
K_tau = [];
tau_tau = [];






keys_tau = cell2mat(keys(taus));
for k = keys_tau
    K_tau(end+1,1) = k;
    tau_tau(end+1,1) = taus(k);
end

loglog(K_tau, tau_tau, 'o', 'MarkerFaceColor', 'k');
hold on;

% fit scaling exponent z for intermediate range
mask_fit = (K_tau >= 4) & (K_tau <= 256);
xfit = log10(K_tau(mask_fit));
yfit = log10(tau_tau(mask_fit));

if numel(xfit) >= 2
    b = robustfit(xfit, yfit);
    intercept = b(1);
    ztilde = b(2);
    
    K_line = linspace(min(K_tau), max(K_tau), 100)';
    tau_line = 10.^(ztilde * log10(K_line) + intercept);
    loglog(K_line, tau_line, 'k-');
    
    eq_str = sprintf('\\tilde{z} = %.3f', ztilde);
    text(K_line(round(end/2)), tau_line(round(end/2)), eq_str, 'Interpreter', 'tex', 'VerticalAlignment', 'bottom');
end





xlabel('cluster size K');
ylabel('\tau_c(K) (frames)');
title('correlation time scaling');
grid on;
hold off;

end










