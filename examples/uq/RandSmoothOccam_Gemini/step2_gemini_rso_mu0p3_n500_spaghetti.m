% Generates vertical resistivity profile ensembles ("spaghetti" plots), RMS 
% misfit distributions, and response data fits for the Gemini prospect 
% marine MT field data (Line A, TM mode) using Randomized Smooth Occam (RSO).
%
% Workflow:
%   1. Loads the 500 RamBO realizations generated at fixed regularization 
%      strength log10(mu) = 0, alongside the deterministic blocky Occam, 
%      smooth Occam, and ensemble mean models.
%   2. Filters out unstable samples with RMS > 3.0.
%      and extracts vertical resistivity profiles at x = 15.764 km 
%      (center of the salt body; Figure 10a-b) and x = 20.0 km using 100 
%      randomly selected ensemble members.
%   3. Plots and saves the vertical profile figures, the ensemble RMS misfit 
%      histogram (Figure C2, bottom-right panel), and summary RMS statistics.
%   4. Computes and saves model response curves (apparent resistivity 
%      and phase) across all 16 MT stations for the same 100 random realizations 
%      (supporting Figures C1 and C2).
%
% Inputs:
%   - RSO_gemini_mu0p3_n500_samples/SAMPLE*.iter            : RamBO model realizations
%   - RSO_gemini_mu0p3_n500_samples/BL_ITER21.iter          : Blocky Occam solution
%   - RSO_gemini_mu0p3_n500_samples/OCC_ITER17.iter         : Smooth Occam solution
%   - RSO_gemini_mu0p3_n500_samples/Gemini_mean_resistivity_2Dmap.iter : Ensemble mean model
%   - RSO_gemini_mu0p3_n500_samples/SAMPLE*.resp            : Responses per sample
%   - RSO_gemini_mu0p3_n500_samples/gemini_data.dat         : Observed Gemini MT data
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

dataDir = 'RSO_gemini_mu0p3_n500_samples';

all_samples       = fullfile(dataDir, 'SAMPLE*.iter');                          % gray
blocky_model      = fullfile(dataDir, 'BL_ITER21.iter');                        % pink 
occam_model       = fullfile(dataDir, 'OCC_ITER17.iter');                       % green 
sample_mean       = fullfile(dataDir, 'RSO_Gemini_mean_resistivity.iter');      % brown 
all_reponse_files = fullfile(dataDir, 'SAMPLE*.resp');
data_file         = fullfile(dataDir, 'gemini_data.dat');

y_position = [15.764 20]; % 15.764 is the max top of the salt
rms_threshold = 3.0;
number_randomModels = 100; 


[rms_all, roughness_all, figConf, randinds_iteration_nums, models_structure] = ...
    plot_ensemble_profiles(all_samples, blocky_model, occam_model, ...
                           sample_mean, y_position, rms_threshold, number_randomModels,'RTO');


 
figDir = 'saved_figures';
if ~exist(figDir, 'dir'), mkdir(figDir); end

for pos = 1:numel(y_position)
    savefig(figConf.plotRamBO{pos}, ...
        fullfile(figDir, sprintf('RTO_pos%d_y%.3fkm.fig', pos, y_position(pos))));
    savefig(figConf.plotOccamModels{pos}, ...
        fullfile(figDir, sprintf('OccamModels_pos%d_y%.3fkm.fig', pos, y_position(pos))));
end

fprintf('Saved %d RTO figure(s) and %d Occam figure(s) to %s/\n', ...
    numel(y_position), numel(y_position), figDir);

%% Figures 
% RamBO figure position 1
figure(figConf.plotRamBO{1})
set(gca, 'YDir', 'reverse');    % or you can use axis ij
xlabel('log10 (ohm-m)'); 
ylabel('Depth (km)'); 
set(gcf,'color','w')
set(gcf,'Position',[123 191 354 565])
set(gca,'FontSize',24)
xlim([-1.5 2.0])
ylim([0 8.5])   
box off

% title(sprintf('RamBO and blocky Occam models: %.2f km', y_position(1)));

% RamBO figure position 2 
figure(figConf.plotRamBO{2})
set(gca, 'YDir', 'reverse');    % or you can use axis ij
xlabel('log10 (ohm-m)'); 
ylabel('Depth (km)'); 
set(gcf,'color','w')
set(gcf,'Position',[123 191 354 565])
set(gca,'FontSize',24)
xlim([-1.5 2.0])
ylim([0 8.5])   
box off

% title(sprintf('RamBO and blocky Occam models: %.2f km', y_position(2)));

%%  Figures for inversion models 

% blocky and smooth Occam models position 1
figure(figConf.plotOccamModels{1})
set(gca, 'YDir', 'reverse'); 
xlabel('log10 (ohm-m)');
ylabel('Depth (km)'); 
set(gcf,'color','w')
set(gcf,'Position',[123 191 354 565])
set(gca,'FontSize',24)
xlim([-1.5 1.5])
ylim([0 8.5])       % km 
box off


% blocky and smooth Occam models position 2
figure(figConf.plotOccamModels{2})
set(gca, 'YDir', 'reverse'); 
xlabel('log10 (ohm-m)');
ylabel('Depth (km)'); 
set(gcf,'color','w')
set(gcf,'Position',[123 191 354 565])
set(gca,'FontSize',24)
xlim([-1.5 1])
ylim([0 8.5])       % km 
box off



%%
figure;
histogram(rms_all,20,'normalization','pdf','FaceColor',[.2 .2 .2],'FaceAlpha',.2);
xlabel('RMS');
ylabel('Probability');
set(gca,'FontSize',30)
box off


%% 
mean_rms    = mean(rms_all);
median_rms = median(rms_all); 
stdDev_rms =  std(rms_all);

fprintf('\n');
fprintf('===== RMS Summary Statistics =====\n');
fprintf('  Mean RMS      : %8.4f\n', mean_rms);
fprintf('  Median RMS    : %8.4f\n', median_rms);
fprintf('  Std Dev RMS   : %8.4f\n', stdDev_rms);
fprintf('===================================\n\n');


%% Save results to a mat file
save_name = 'RSO_gemini_mu0p3_n500';

results = struct();
results.rms_all                = rms_all;                  % RMS misfit for each sampled model
results.roughness_all           = roughness_all;           % roughness/norm for each sampled model
results.randinds_iteration_nums = randinds_iteration_nums; % iteration numbers of the randomly selected samples
results.models_structure         = models_structure;       % full model structure for each sample

% RMS summary statistics
results.mean_rms   = mean_rms;
results.median_rms = median_rms;
results.stdDev_rms = stdDev_rms;

save([save_name '.mat'], 'results');

fprintf('Saved results to %s.mat\n', save_name);

%% reponses
plot_ensemble_response(all_reponse_files, data_file, randinds_iteration_nums, inf, 7, true, 'RTO');




