%% COMPUTE STD DEV MAPS
% Computes and visualizes the 2D standard deviation map for the 
% Gemini prospect marine MT field data (Line A, TM mode) using Randomized 
% Blocky Occam (RamBO), reproducing Figure 9c of Vargas Huitzil et al.
%
% Workflow:
%   1. Loads an ensemble of 500 RamBO realizations generated with fixed 
%      regularization strength log10(mu) = 0 (selected via the mu-sweep 
%      criterion: mean RMS < 3 and std(RMS) > 1; Section 5.1, Fig. 8a).
%   2. Discards non-convergent/unstable outliers with RMS > 3.0. Section 4.1 & Fig. 9) and computes cell-by-cell 
%      standard deviation and ensemble mean resistivity in log10(ohm-m).
%   3. Plots the 2D standard deviation map (Figure 9d) overlaid with the top 
%      and base of the salt body interpreted from 3D seismic reflection data 
%      (Key et al., 2006).
%
% Inputs:
%   - RSO_gemini_mu0p3_n500_samples/SAMPLE*.iter : randomized Smooth Occam
%   samples
%   - salt_profile_gemini.csv                  : 3D seismic top/base salt picks
%
% Outputs (written to disk):
%   - RSO_Gemini_stdDev_map.iter  : 2D grid of ensemble standard deviations
%   - RSO_Gemini_mean_resistivity.iter  : 2D grid of ensemble mean resistivities
%
% Reference:
%   Vargas Huitzil, E., Morzfeld, M., & Constable, S. (2026). Randomized 
%   blocky Occam for two-dimensional electromagnetic inversion and uncertainty 
%   quantification.

clear; close all; clc;


% Randomized Smooth Occam (RSO)
% 1. Compute Ensemble Statistics (Standard Deviation & Mean)
% Path to the 500 RSO realizations (run at log10(mu) = 0.3) and output files

dataDir = 'RSO_gemini_mu0p3_n500_samples';

all_samples      = fullfile(dataDir, 'SAMPLE*.iter');
output_file      = 'RSO_Gemini_stdDev_map.iter';
mean_output_file = 'RSO_Gemini_mean_resistivity.iter';
rms_threshold    = 3.0;


[std_rho, mean_rho, n] = PlotRamBO_standar_deviation_2D(all_samples,output_file,rms_threshold,mean_output_file); 

S1 = mean(std_rho);
fprintf('M3  S1 = %.4f  (mean cell spread, %d samples)\n', S1, n);

% 2. Plot 2D Standard Deviation Map
plotOccam2DMT(fullfile(dataDir, output_file))

load('CrameriColourMaps7.0.mat', 'lajolla'); 
colormap(flip(lajolla))

cb = colorbar;
cb.Label.String = 'Std Dev (log10 ohm-m)';
xlim([7.7 23.014])    % km
ylim([0 8.5])         % km
clim([0.0 0.5])

cb.Label.FontSize = 16;
cb.FontSize = 16;

% Paper
ax = gca;
ax.FontSize = 16;
ax.FontName = 'Arial';
ax.TickDir = 'in';

ax.XGrid = 'off';
ax.YGrid = 'off';
ax.LineWidth = 0.5;   
yticks([1 2 3 4 5 6 7 8])
% size of the figure
set(gcf, 'Position', [696 429 408 369]); % for paper


% Salt profile 
hold on
C = readtable('salt_profile_gemini.csv');
plot(C.Distance_km, C.Depth_top_km, '-', 'Color', [0.5 0.5 0.5], 'LineWidth', 2.5)
plot(C.Distance_km, C.Depth_base_km, '-', 'Color', [0.5 0.5 0.5], 'LineWidth', 2.5)
hold off


