function fig = plotOneSiteResponse(figHandles, site_index, mode)

set(groot, 'DefaultFigureColor', 'w'); %  default figure background white
set(groot, 'DefaultAxesFontName', 'Arial'); %  axes font
set(groot, 'DefaultTextFontName', 'Arial'); %  text font
set(groot, 'DefaultLegendBox', 'off'); % turn off legend box
set(groot, 'DefaultAxesXGrid', 'off'); % x-grid off
set(groot, 'DefaultAxesYGrid', 'off'); % y-grid off

%%

if nargin < 3
    mode = 'BOTH';
else
    mode = upper(mode);
end


if site_index < 1 || site_index > figHandles.nsites
    error('Site index must be between 1 and %d', figHandles.nsites);
end


fig = figure('Name', sprintf('Site %d - %s Mode', site_index, mode), ...
             'Position', [100 100 800 600]);

switch mode
    case 'TM'
        % Copy TM resistivity axes
        ax1 = subplot(2,1,1);
        copyobj(allchild(figHandles.TM_rho_axes{site_index}), ax1);
        axis(ax1, axis(figHandles.TM_rho_axes{site_index}));
        set(ax1, 'XScale', 'log', 'YScale', 'log');
        % Fix Y tick labels to show regular numbers
        yticks_vals = get(ax1, 'YTick');
        set(ax1, 'YTickLabel', arrayfun(@num2str, yticks_vals, 'UniformOutput', false));
        ylabel('App. Resistivity','FontSize',20);
        title(get(figHandles.TM_rho_axes{site_index}, 'Title').String,'FontSize',18);
        grid(ax1, 'off');

%         ax1 = subplot(2,1,1);
%         copyobj(allchild(figHandles.TM_rho_axes{site_index}), ax1);
%         axis(ax1, axis(figHandles.TM_rho_axes{site_index}));
%         set(ax1, 'XScale', 'log', 'YScale', 'log');
%         ylabel('App. Resistivity','FontSize',22);
%         title(get(figHandles.TM_rho_axes{site_index}, 'Title').String,FontSize=18);
%         grid(ax1, 'off');
        
        % Copy TM phase axes
        ax2 = subplot(2,1,2);
        copyobj(allchild(figHandles.TM_phase_axes{site_index}), ax2);
        axis(ax2, axis(figHandles.TM_phase_axes{site_index}));
        set(ax2, 'XScale', 'log');
        ylabel('Phase (Degrees)','FontSize',20);
        xlabel('Period (s)','FontSize',20);
        grid(ax2, 'off');

    case 'TE'
        % Copy TE resistivity axes
        ax1 = subplot(2,1,1);
        copyobj(allchild(figHandles.TE_rho_axes{site_index}), ax1);
        axis(ax1, axis(figHandles.TE_rho_axes{site_index}));
        set(ax1, 'XScale', 'log', 'YScale', 'log');
        % Fix Y tick labels to show regular numbers
        yticks_vals = get(ax1, 'YTick');
        set(ax1, 'YTickLabel', arrayfun(@num2str, yticks_vals, 'UniformOutput', false));
        ylabel('App. Resistivity','FontSize',20);
        title(get(figHandles.TE_rho_axes{site_index}, 'Title').String,'FontSize',18);
        grid(ax1, 'off');

%     case 'TE'
%         % Copy TE resistivity axes
%         ax1 = subplot(2,1,1);
%         copyobj(allchild(figHandles.TE_rho_axes{site_index}), ax1);
%         axis(ax1, axis(figHandles.TE_rho_axes{site_index}));
%         set(ax1, 'XScale', 'log', 'YScale', 'log');
%         ylabel('App. Resistivity');
%         title(get(figHandles.TE_rho_axes{site_index}, 'Title').String,FontSize=18);
%         grid(ax1, 'off');
        
        % Copy TE phase axes
        ax2 = subplot(2,1,2);
        copyobj(allchild(figHandles.TE_phase_axes{site_index}), ax2);
        axis(ax2, axis(figHandles.TE_phase_axes{site_index}));
        set(ax2, 'XScale', 'log');
        ylabel('Phase (Degrees)','FontSize',20);
        xlabel('Period (s)','FontSize',20);
        grid(ax2, 'off');
        
    case 'BOTH'
        % Create 2x2 subplot layout
        % TM Resistivity
        ax1 = subplot(2,2,1);
        copyobj(allchild(figHandles.TM_rho_axes{site_index}), ax1);
        axis(ax1, axis(figHandles.TM_rho_axes{site_index}));
        set(ax1, 'XScale', 'log', 'YScale', 'log');
        % Fix Y tick labels to show regular numbers
        yticks_vals = get(ax1, 'YTick');
        set(ax1, 'YTickLabel', arrayfun(@num2str, yticks_vals, 'UniformOutput', false));
        ylabel('App. Resistivity','FontSize',20);
%         title(['TM Mode - ' get(figHandles.TM_rho_axes{site_index}, 'Title').String],'FontSize',18);
        grid(ax1, 'off');

%         ax1 = subplot(2,2,1);
%         copyobj(allchild(figHandles.TM_rho_axes{site_index}), ax1);
%         axis(ax1, axis(figHandles.TM_rho_axes{site_index}));
%         set(ax1, 'XScale', 'log', 'YScale', 'log');
%         ylabel('App. Resistivity');
%         title(['TM Mode - ' get(figHandles.TM_rho_axes{site_index}, 'Title').String],FontSize=18);
%         grid(ax1, 'off');
        
        % TM Phase
        ax2 = subplot(2,2,2);
        copyobj(allchild(figHandles.TM_phase_axes{site_index}), ax2);
        axis(ax2, axis(figHandles.TM_phase_axes{site_index}));
        set(ax2, 'XScale', 'log');
        ylabel('Phase (Degrees)','FontSize',20);
%         xlabel('Period (s)','FontSize',20);
        grid(ax2, 'off');
        
        % TE Resistivity
        ax3 = subplot(2,2,3);
        copyobj(allchild(figHandles.TE_rho_axes{site_index}), ax3);
        axis(ax3, axis(figHandles.TE_rho_axes{site_index}));
        set(ax3, 'XScale', 'log', 'YScale', 'log');
        ylabel('App. Resistivity','FontSize',20);
        xlabel('Period (s)','FontSize',20);
        % Fix Y tick labels to show regular numbers
        yticks_vals = get(ax3, 'YTick');
        set(ax3, 'YTickLabel', arrayfun(@num2str, yticks_vals, 'UniformOutput', false));
%         title(['TE Mode - ' get(figHandles.TE_rho_axes{site_index}, 'Title').String],'FontSize',18);
        grid(ax3, 'off');
%         ax3 = subplot(2,2,2);
%         copyobj(allchild(figHandles.TE_rho_axes{site_index}), ax3);
%         axis(ax3, axis(figHandles.TE_rho_axes{site_index}));
%         set(ax3, 'XScale', 'log', 'YScale', 'log');
% %         ylabel('App. Resistivity');
%         title(['TE Mode - ' get(figHandles.TE_rho_axes{site_index}, 'Title').String],FontSize=18);
%         grid(ax3, 'off');
        
        % TE Phase
        ax4 = subplot(2,2,4);
        copyobj(allchild(figHandles.TE_phase_axes{site_index}), ax4);
        axis(ax4, axis(figHandles.TE_phase_axes{site_index}));
        set(ax4, 'XScale', 'log');
        ylabel('Phase (Degrees)');
        xlabel('Period (s)','FontSize',20);
        grid(ax4, 'off');
        
    otherwise
        error('Mode must be ''TM'', ''TE'', or ''BOTH''');
end

end