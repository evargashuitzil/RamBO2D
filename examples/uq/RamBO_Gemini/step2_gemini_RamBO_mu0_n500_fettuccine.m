% Generates vertical resistivity profile ensembles ("fettuccine" plots), RMS 
% misfit distributions, and response data fits for the Gemini prospect 
% marine MT field data (Line A, TM mode) using Randomized Blocky Occam (RamBO).
%
% Workflow:
%   1. Loads the 500 RamBO realizations generated at fixed regularization 
%      strength log10(mu) = 0, alongside the deterministic blocky Occam 
%      , smooth Occam , and ensemble mean models.
%   2. Filters out unstable samples with RMS > 3.0.
%      and extracts vertical resistivity profiles at x = 15.764 km 
%      (center of the salt body; Figure 10a-b) and x = 20.0 km using 100 
%      randomly selected ensemble members.
%   3. Plots and saves the vertical profile figures, the ensemble RMS misfit 
%      histogram (Figure C2, bottom-right panel), and summary RMS statistics.
%   4. Computes and saves forward model response curves (apparent resistivity 
%      and phase) across all 16 MT stations for the same 100 random realizations 
%      (supporting Figures C1 and C2).
%
% Inputs:
%   - RamBO_gemini_mu0_500_samples/SAMPLE*.iter            : RamBO model realizations
%   - RamBO_gemini_mu0_500_samples/BL_ITER21.iter          : Blocky Occam solution
%   - RamBO_gemini_mu0_500_samples/OCC_ITER17.iter         : Smooth Occam solution
%   - RamBO_gemini_mu0_500_samples/Gemini_mean_resistivity_2Dmap.iter : Ensemble mean model
%   - RamBO_gemini_mu0_500_samples/SAMPLE*.resp            : Forward responses per sample
%   - RamBO_gemini_mu0_500_samples/gemini_data.dat         : Observed Gemini MT data
%
% Outputs:
%   - gemini_mu0_selected.mat        : Struct of filtered RMS, roughness, random 
%                                      sample indices, and summary statistics
%   - saved_figures/*.fig            : Vertical profile figures (RamBO & Occam)
%
% Reference:
%   Vargas Huitzil, E., Morzfeld, M., & Constable, S. (2026). Randomized 
%   blocky Occam for two-dimensional electromagnetic inversion and uncertainty 
%   quantification.

clear; close all; clc;

%% 1. Configure Model Paths and Sampling Parameters

dataDir = 'RamBO_gemini_mu0_n500_samples';

all_samples       = fullfile(dataDir, 'SAMPLE*.iter');                          % purple
blocky_model      = fullfile(dataDir, 'BL_ITER21.iter');                        % pink
occam_model       = fullfile(dataDir, 'OCC_ITER17.iter');                       % green
sample_mean       = fullfile(dataDir, 'Gemini_mean_resistivity_2Dmap.iter');    % brown
all_reponse_files = fullfile(dataDir, 'SAMPLE*.resp');
data_file         = fullfile(dataDir, 'gemini_data.dat');

% Profile slice locations along Line A (km): 15.764 km cuts through the salt body (Fig. 10)
y_position          = [15.764 20];
rms_threshold       = 3.0;   % Discard non-convergent samples with RMS > 3.0 
number_randomModels = 100;   % Subsample size plotted in fettuccine & data-fit plots

%% 2. Extract Vertical Resistivity Profiles ("Fettuccine" Plots)

[rms_all, roughness_all, figConf, randinds_iteration_nums, models_structure] = ...
    plot_ensemble_profiles(all_samples, blocky_model, occam_model, ...
                           sample_mean, y_position, rms_threshold, number_randomModels, 'RamBO');

% Save raw MATLAB figure handles before applying publication formatting
figDir = 'saved_figures';
if ~exist(figDir, 'dir'), mkdir(figDir); end

for pos = 1:numel(y_position)
    savefig(figConf.plotRamBO{pos}, ...
        fullfile(figDir, sprintf('RamBO_pos%d_y%.3fkm.fig', pos, y_position(pos))));
    savefig(figConf.plotOccamModels{pos}, ...
        fullfile(figDir, sprintf('OccamModels_pos%d_y%.3fkm.fig', pos, y_position(pos))));
end

fprintf('Saved %d RamBO figure(s) and %d Occam figure(s) to %s/\n', ...
    numel(y_position), numel(y_position), figDir);

%% 3. Format Vertical Profile Figures for Publication (Figure 10)
% RamBO fettuccine plot at x = 15.764 km (Figure 10b)
figure(figConf.plotRamBO{1})
set(gca, 'YDir', 'reverse');
xlabel('log10 (ohm-m)'); 
ylabel('Depth (km)'); 
set(gcf, 'color', 'w');
set(gcf, 'Position', [123 191 354 565])
set(gca, 'FontSize', 24)
xlim([-1.5 1])
ylim([0 8.5])   
box off

% RamBO fettuccine plot at x = 20.0 km (off-salt flank comparison)
figure(figConf.plotRamBO{2})
set(gca, 'YDir', 'reverse');
xlabel('log10 (ohm-m)'); 
ylabel('Depth (km)'); 
set(gcf, 'color', 'w')
set(gcf, 'Position', [123 191 354 565])
set(gca, 'FontSize', 24)
xlim([-1 1])
ylim([0 8.5])   
box off

% Deterministic blocky vs. smooth Occam comparison at x = 15.764 km (Figure 10a)
figure(figConf.plotOccamModels{1})
set(gca, 'YDir', 'reverse'); 
xlabel('log10 (ohm-m)');
ylabel('Depth (km)'); 
set(gcf, 'color', 'w');
set(gcf, 'Position', [123 191 354 565])
set(gca, 'FontSize', 24)
xlim([-1.5 1])
ylim([0 8.5])
box off

% Deterministic blocky vs. smooth Occam comparison at x = 20.0 km
figure(figConf.plotOccamModels{2})
set(gca, 'YDir', 'reverse'); 
xlabel('log10 (ohm-m)');
ylabel('Depth (km)'); 
set(gcf, 'color', 'w')
set(gcf, 'Position', [123 191 354 565])
set(gca, 'FontSize', 24)
xlim([-1 1])
ylim([0 8.5])
box off


%% 4. Plot Ensemble RMS Histogram & Export Summary Metrics (Figure C2)
% Normalized PDF of RMS misfit across all the retained RamBO realizations
figure;
histogram(rms_all, 20, 'normalization', 'pdf', 'FaceColor', [.2 .2 .2], 'FaceAlpha', .2);
xlabel('RMS'); ylabel('Probability');
set(gcf, 'color', 'w')
set(gca, 'FontSize', 24)
box off

% Compute and display ensemble misfit statistics
mean_rms   = mean(rms_all);
median_rms = median(rms_all); 
stdDev_rms = std(rms_all);

fprintf('\n');
fprintf('===== RMS Summary Statistics =====\n');
fprintf('  Mean RMS      : %8.4f\n', mean_rms);
fprintf('  Median RMS    : %8.4f\n', median_rms);
fprintf('  Std Dev RMS   : %8.4f\n', stdDev_rms);
fprintf('===================================\n\n');

% Save filtered ensemble metrics and random sample indices for downstream plotting
save_name = 'gemini_mu0_selected'; 
results = struct();
results.rms_all                 = rms_all;                 % RMS misfit per retained model
results.roughness_all           = roughness_all;           % TV norm / model roughness
results.randinds_iteration_nums = randinds_iteration_nums; % Indices of 100 plotted samples
results.models_structure        = models_structure;        % Resistivity models per sample
results.mean_rms                = mean_rms;
results.median_rms              = median_rms;
results.stdDev_rms              = stdDev_rms;

save([save_name '.mat'], 'results');

%% 5. Generate & Save Forward Data Fits Across MT Stations (Figures C1 & C2)
disp('====================')
disp('Processing the response files!')
disp('====================')

plot_ensemble_response(all_reponse_files, data_file, randinds_iteration_nums, inf, 7, true, 'RamBO');


