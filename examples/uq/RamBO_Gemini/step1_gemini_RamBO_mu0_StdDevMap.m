%% COMPUTE STD DEV MAPS
% Computes and visualizes the 2D standard deviation map for the 
% Gemini prospect marine MT field data (Line A, TM mode) using Randomized 
% Blocky Occam (RamBO), reproducing Figure 9c of Vargas Huitzil et al.
%
% Workflow:
%   1. Loads an ensemble of 500 RamBO realizations generated with fixed 
%      regularization strength log10(mu) = 0 (selected via the mu-sweep 
%      criterion: mean RMS < 3 and std(RMS) > 1; Section 5.1, Fig. 8a).
%   2. Discards non-convergent/unstable outliers with RMS > 3.0. Section 4.1) and computes cell-by-cell 
%      standard deviation and ensemble mean resistivity in log10(ohm-m).
%   3. Plots the 2D standard deviation map (Figure 9c) overlaid with the top 
%      and base of the salt body interpreted from 3D seismic reflection data 
%      (Key et al., 2006).
%
% Inputs (on disk):
%   - RamBO_gemini_mu0_500samples/SAMPLE*.iter : Individual RamBO model realizations
%   - salt_profile_gemini.csv                  : 3D seismic top/base salt picks
%
% Outputs (written to disk):
%   - RamBO_Gemini_stdDev_map.iter  : 2D grid of ensemble standard deviations
%   - Gemini_mean_resistivity.iter  : 2D grid of ensemble mean resistivities
%
% Reference:
%   Vargas Huitzil, E., Morzfeld, M., & Constable, S. (2026). Randomized 
%   blocky Occam for two-dimensional electromagnetic inversion and uncertainty 
%   quantification.

clear; close all; clc;

% 1. Compute Ensemble Statistics (Standard Deviation & Mean)
% Path to the 500 RamBO realizations (run at log10(mu) = 0) and output files

dataDir = 'RamBO_gemini_mu0_n500_samples';

all_samples      = fullfile(dataDir, 'SAMPLE*.iter');
output_file      = 'RamBO_Gemini_stdDev_2Dmap.iter';       % name only
mean_output_file = 'Gemini_mean_resistivity_2Dmap.iter';   % name only

% Filter out unstable optimization artifacts exceeding the misfit threshold
rms_threshold = 3.0;

% Compute cell-wise standard deviation and mean across retained realizations

[std_rho, mean_rho, n] = PlotRamBO_standar_deviation_2D(all_samples, output_file, rms_threshold, mean_output_file); 

% Report spatially averaged cell spread across the 2D mesh
S1 = mean(std_rho);
fprintf('M3  S1 = %.4f  (mean cell spread, %d retained samples)\n', S1, n);

% 2. Plot 2D Standard Deviation Map
plotOccam2DMT(fullfile(dataDir, output_file))
load('CrameriColourMaps7.0.mat', 'lajolla'); 
colormap(flip(lajolla))

% Gemini Line A profile, 0-8.5 km depth
cb = colorbar;
cb.Label.String   = 'Std Dev (log10 ohm-m)';
cb.Label.FontSize = 16;
cb.FontSize       = 16;

xlim([7.7 23.014])   % Profile distance along Line A (km)
ylim([0 8.5])        % Depth below seafloor (km)
clim([0.0 0.5])      % Standardized uncertainty range 

% Format axes and figure dimensions for publication layout
ax = gca;
ax.FontSize  = 16;
ax.FontName  = 'Arial';
ax.TickDir   = 'in';
ax.XGrid     = 'off';
ax.YGrid     = 'off';
ax.LineWidth = 0.5;   
yticks(1:8)

set(gcf, 'Position', [696 429 408 369]);

%% 3. Overlay 3D Seismic Salt Interpretation
hold on
C = readtable('salt_profile_gemini.csv');
plot(C.Distance_km, C.Depth_top_km,  '-', 'Color', [0.5 0.5 0.5], 'LineWidth', 2.5)
plot(C.Distance_km, C.Depth_base_km, '-', 'Color', [0.5 0.5 0.5], 'LineWidth', 2.5)
hold off