function [X, X_raw, X_chunks, X0, num_signals] = rg_load_data(base_dir, recid)

% build file path to recording
deconv_root = fullfile(base_dir, 'deconvolved_calcium');
rec_folder = fullfile(deconv_root, ['recid=' num2str(recid)]);
data_file = fullfile(rec_folder, 'deconved.mat');

% load data
load(data_file, 'cc');



%% Get spikes


% take derivative 
spikes_cell = cellfun(@(x) diff(x, 1, 1), cc, 'UniformOutput', false);

% remove negative decay values (remove indicator decay)
spikes_cell = cellfun(@(x) max(x, 0), spikes_cell, 'UniformOutput', false);

% Remove empty chunks to prevent dimension errors during division
spikes_cell = spikes_cell(~cellfun('isempty', spikes_cell));

% combine all chunks into one long matrix
chunk = vertcat(spikes_cell{:});

num_signals = size(chunk, 2);




%% normalization

mask_nonzero = chunk ~= 0 & ~isnan(chunk);
chunk_clean = chunk;
chunk_clean(~mask_nonzero) = 0;


sum_vals = sum(chunk_clean, 1);
count_vals = sum(mask_nonzero, 1);
avg_vals = sum_vals ./ count_vals;

% set any NaN or zero signals to 1 so we dont rescale them
avg_vals(~isfinite(avg_vals) | avg_vals == 0) = 1;




% normalize the combined matrix
chunk_norm = chunk ./ avg_vals;

% normalize individual chunks for time scaling analysis
chunk_norm_cell = cellfun(@(x) x ./ avg_vals, spikes_cell, 'UniformOutput', false);





%%

% output signals
X = chunk_norm;             % data to apply coarse graining and plot ativity probability density
X_raw = chunk;              % data for probability of silence plot
X_chunks = chunk_norm_cell; % data for analysing dynamics of recording
X0 = chunk_norm;            % data to preserve the original data for eigen values plot







end