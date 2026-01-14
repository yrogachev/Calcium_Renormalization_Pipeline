% run_rg_pipeline.m is my translation of the meshulam renormalization group analysis described in the PRL paper into code and applied to my data set of calcium wide-field imaging recordings.
clc;
clear all;

% Data parameters
recid = 1; %this is he recording you want to analyze (ensure it is ordered as (time x signals)
num_steps = 9; %this is the number of coarse graining steps 
base_dir = '..../RG_analysis';

% load and preprocess data
disp('loading data...');
[X, X_raw, X_chunks, X0, num_signals] = rg_load_data(base_dir, recid);

% coarse graining analysis
disp('running coarse graining...');
results = rg_coarse_grain(X, X_raw, X_chunks, X0, num_steps, num_signals);

%plot figures
disp('plotting figures...');
rg_plot_figures(results);

%save results
disp('saving results...');
save(['results_recid' num2str(recid) '.mat'], 'results');








