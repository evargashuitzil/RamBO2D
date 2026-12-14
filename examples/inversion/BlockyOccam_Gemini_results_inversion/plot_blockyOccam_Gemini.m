%% plotLineA, Gemini field data
%  Reproduce Key (2003) thesis Figure 3.9 style for Line A:
%  Occam2D resistivity model + seismic salt outline + MT stations,
%  in the thesis' LOCAL Line-A frame (0 km = site u01 = MT01).
%
%  Requires in the working folder:
%    ITER21.iter, gemini_data.dat, gemini.mesh, gemini.model
%    salt_profile_table.csv   (positions in survey frame, m)
%    plotOccam2DMT.m
% -------------------------------------------------------------------------

clear; close all;clc; 
Colors = brewermap(8, 'dark2');                 % nice colors


plotOccam2DMT('ITER21.iter','plotlog','on')     % Last iteration of blocky Occ
colormap("turbo")

xlim([7.7 23.014])   
ylim([0 8.5]) 

c = colorbar;
c.Label.String = 'log10 (ohm-m)';
c.Label.FontSize = 16;
c.FontSize = 16;
clim([-0.4 log10(4)]) 

ax = gca;
ax.FontSize = 16;
ax.FontName = 'Arial';
ax.TickDir = 'in';

ax.XGrid = 'off';
ax.YGrid = 'off';
ax.LineWidth = 0.5;   
yticks([1 2 3 4 5 6 7 8])

set(gcf, 'Position', [696 429 408 369]); 

hold on
C = readtable('salt_profile_gemini.csv');
plot(C.Distance_km, C.Depth_top_km, 'w-', 'LineWidth', 2.5)
plot(C.Distance_km, C.Depth_base_km, 'w-', 'LineWidth', 2.5)
hold off

% Plot Responses 
plotOccam2DMTResponse('RESP21.resp','gemini_data.dat',Colors(4,:),'linear')