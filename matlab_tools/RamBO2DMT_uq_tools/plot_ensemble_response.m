%-------------------------------------------------------------------------------
% plot_ensemble_response
%   For RamBO and RSO responses:
%     - log10(rho) on a LINEAR y-axis (semilogx), not linear rho on log-log
%     - plain-number period ticks (1, 10, 100 ...) built from the period range
%     - method = 'RamBO' : RamBO ensemble color (purple)
%       method = 'RTO'   : RTO ensemble color (gray)
%     - ensemble_alpha = transparency of the ensemble lines (default 0.1)
%-------------------------------------------------------------------------------
function [figHandles] = plot_ensemble_response(resp_files, data_file, randinds_iteration_nums, sites_per_fig, marker_size, make_individual_figs, method, ensemble_alpha)


figHandles = struct();

% set some nice colors
Colors = brewermap(8, 'dark2');


if nargin < 7, method = 'RamBO'; end
if nargin < 8, ensemble_alpha = 0.1; end   % transparency of the ensemble lines (0 = invisible, 1 = solid)

if strcmpi(method, 'RamBO')
    ensemble_color = Colors(3,:);                              % RamBO purple
elseif strcmpi(method, 'RTO')
    ensemble_color = Colors(8,:) + (1 - Colors(8,:)) * 0.6;    % RSO gray
else
    error('method must be ''RamBO'' or ''RTO''');
end

set(groot, 'DefaultFigureColor', 'w');
set(groot, 'DefaultAxesFontName', 'Arial');
set(groot, 'DefaultTextFontName', 'Arial');
set(groot, 'DefaultLegendBox', 'off');
set(groot, 'DefaultAxesXGrid', 'off');
set(groot, 'DefaultAxesYGrid', 'off');


% Input arguments
if nargin < 1, resp_files = 'SAMPLE*.resp'; end
if nargin < 2, data_file = []; end
if nargin < 3, randinds_iteration_nums = []; end
if nargin < 4, sites_per_fig = Inf; end             % default: everything in one figure
if nargin < 5, marker_size = 7; end                 % default data symbol size
if nargin < 6, make_individual_figs = true; end     % default: also make per-site/per-mode figures

% Get all the response files you have in the directory
response_files = dir(resp_files);
if isempty(response_files)
    error('No response files found matching pattern: %s', resp_files);
end

file_list = {};
sample_nums = [];

for i = 1:length(response_files)
    file_list{i} = fullfile(response_files(i).folder, response_files(i).name);
    [~, fname, ~] = fileparts(response_files(i).name);

    if strncmpi(fname, 'SAMPLE', 6)
        num_str = fname(7:end);
        sample_nums(i) = str2double(num_str);
    else
        sample_nums(i) = i;
    end
end

% sort the samples
[~, sort_idx] = sort(sample_nums);
file_list = file_list(sort_idx);
sample_nums = sample_nums(sort_idx);


%% then match response files to selected SAMPLE numbers, remember the variables
% randinds_iteration_nums has  sample numbers you need to look for in the
% resp files

if isempty(randinds_iteration_nums)
    fprintf('No models specified so we are gonna stop here!');
    return;

else
    % Find which files have SAMPLE numbers matching our selected models
    %      which samples match your random selection?
    files_to_load = ismember(sample_nums, randinds_iteration_nums);
end

%% Load ONLY the matching responses from above
all_responses = cell(length(file_list), 1);
load_count = 0;

for f = 1:length(file_list)
    if files_to_load(f)
        try
            RESP = load(file_list{f});
            all_responses{f} = RESP;
            load_count = load_count + 1;

            if mod(load_count, 10) == 0
                fprintf('Loaded %d/%d selected files\n', load_count, sum(files_to_load));
            end
        catch ME
            fprintf('Error loading %s: %s\n', file_list{f}, ME.message);
        end
    end
end

%% Create randinds as the actual array indices
randinds = find(files_to_load);

%------------------------------------------------------------------------------------
% GET DATA FILE 
%------------------------------------------------------------------------------------
if isempty(data_file)
    [file, path] = uigetfile('*', 'Select OCCAM DATA file:');
    data_file = fullfile(path, file);
end

[datfrm,datdes,nsites,sites,offsts,nfre,freqs, ...
    ndblks,DATA]= read_DATA(data_file);

freqs = freqs';

fprintf('We are done reading the data ... \n')
fprintf('================================= \n')

figHandles.nsites = nsites;

%% --------------------------------------------------------------------------------------
% PAGING SETUP
%--------------------------------------------------------------------------------------
sites_per_fig = min(sites_per_fig, nsites);
npages = ceil(nsites / sites_per_fig);
figHandles.npages = npages;
figHandles.sites_per_fig = sites_per_fig;

figHandles.TM_resistivity = gobjects(npages, 1);
figHandles.TE_resistivity = gobjects(npages, 1);
figHandles.TM_layout = cell(npages, 1);
figHandles.TE_layout = cell(npages, 1);
tl_TM = cell(npages, 1);
tl_TE = cell(npages, 1);

figHandles.TM_rho_axes = cell(nsites, 1);
figHandles.TM_phase_axes = cell(nsites, 1);
figHandles.TE_rho_axes = cell(nsites, 1);
figHandles.TE_phase_axes = cell(nsites, 1);

% per-site, per-mode figures
figHandles.TM_site_figs = cell(nsites, 1);
figHandles.TE_site_figs = cell(nsites, 1);

set(groot, 'defaultFigureRenderer', 'painters');


%% LOOP THROUGH EACH SITE
for i = 1:nsites
    % EXTRACT SITE'S DATA:
    isite = DATA(:,1) == i;
    site = DATA(isite,:);

    % NOTE: resistivity (TYPE 1 = TE, TYPE 5 = TM) and its error are already in
    % log10 units in the data file, so they are plotted directly (no 10.^ and
    % no log->linear error conversion).

    iTMr = site(:,3) == 5;
    % OLD: DTMr = [10.^site(iTMr,4),site(iTMr,5) ];
    DTMr = [site(iTMr,4), site(iTMr,5)];      % [log10(rho), error] already log10
    TTMr = 1./freqs(site(iTMr,2));
    % OLD: DTMr(:,2) = DTMr(:,1).*DTMr(:,2)./.434;

    iTMp = site(:,3) == 6;
    DTMp = site(iTMp,4:5);
    TTMp = 1./freqs(site(iTMp,2));

    iTEr = site(:,3) == 1;
    % OLD: DTEr = [10.^site(iTEr,4), site(iTEr,5)];
    DTEr = [site(iTEr,4), site(iTEr,5)];      % [log10(rho), error] already log10
    TTEr = 1./freqs(site(iTEr,2));
    % OLD: DTEr(:,2) = DTEr(:,1).*DTEr(:,2)./.434;

    iTEp = site(:,3) == 2;
    DTEp = site(iTEp,4:5);
    TTEp = 1./freqs(site(iTEp,2));

    iTPr = site(:,3) == 3;
    DTPr = site(iTPr,4:5);
    TTPr = 1./freqs(site(iTPr,2));

    iTPi = site(:,3) == 4;
    DTPi = site(iTPi,4:5);
    TTPi = 1./freqs(site(iTPi,2));

    % Set data plot limits
    Dlims = [1e-2, 1e3, 0, 4];   % fallback, overwritten below when there is resistivity data
    if ~isempty(DTEr) || ~isempty(DTMr)
        % OLD: Dlims = set_lims([],1./freqs,[DTMr(:,1)' DTEr(:,1)']);
        mx = max(1./freqs);
        mn = min(1./freqs);

        % x (period) limits - decade padded
        xx_min = 10^(floor(log10(mn)));
        if ((log10(mn)-log10(xx_min)) < 0.15)
            xx_min = 10^(log10(xx_min)-0.3);
        end
        xx_max = 10^(ceil(log10(mx)));
        if ((log10(xx_max)-log10(mx)) < 0.15)
            xx_max = 10^(log10(xx_max)+0.3);
        end

        % y (log10 rho) limits - values are already log10, pad linearly
        all_rho_log = [DTMr(:,1)' DTEr(:,1)'];
        y_min = min(all_rho_log);
        y_max = max(all_rho_log);
        rho_pad = 0.15*(y_max - y_min);
        if rho_pad <= 0, rho_pad = 0.2; end

        Dlims = [xx_min, xx_max, y_min-rho_pad, y_max+rho_pad];
    end

    if ~isempty(DTPr) || ~isempty(DTPi)
        mx = max(1./freqs);
        mn = min(1./freqs);
        DTlims = [mn/5 mx*5 -1 1 ];
    end

    % decade ticks with plain-number labels, built from the actual period range
    [xt, xtl] = period_ticks(Dlims(1:2));

    % EXTRACT SITE'S RESP:
    RESP = all_responses{randinds(1)};
    isite = RESP(:,1) == i;
    site = RESP(isite,:);

    iTMr = site(:,3) == 5;
    % OLD: RTMr = 10.^site(iTMr,6);
    RTMr = site(iTMr,6);        % already log10(rho)
    TMRres = site(iTMr,7);

    iTMp = site(:,3) == 6;
    RTMp = site(iTMp,6);
    TMPres = site(iTMp,7);

    iTEr = site(:,3) == 1;
    % OLD: RTEr = 10.^site(iTEr,6);
    RTEr = site(iTEr,6);        % already log10(rho)
    TERres = site(iTEr,7);

    iTEp = site(:,3) == 2;
    RTEp = site(iTEp,6);
    TEPres = site(iTEp,7);

    iTPr = site(:,3) == 3;
    RTPr = site(iTPr,6);
    TPRres = site(iTPr,7);

    iTPi = site(:,3) == 4;
    RTPi = site(iTPi,6);
    TPIres = site(iTPi,7);

    Rlims = Dlims;


    %% PAGING: which figure (page) and which column does this site go to?
    page  = ceil(i / sites_per_fig);
    col   = i - (page-1)*sites_per_fig;                             % column within this page
    ncols = min(sites_per_fig, nsites - (page-1)*sites_per_fig);    % columns on this page
    site_first = (page-1)*sites_per_fig + 1;                        % first site on page
    site_last  = site_first + ncols - 1;                            % last site on page

    %% figure sizing so MATLAB doesn't crash :(
    set(groot, 'defaultFigureRenderer', 'painters');

    maxFigWidth = 2000;
    figWidth = max(600, min(ncols*120, maxFigWidth));
    figHeight = 500;


    %% TM MODE FIGURE (created once per page, 2 rows x ncols)
    if col == 1
        h_TM = figure('Name', sprintf('TM Mode - Resistivity & Phase (sites %d-%d)', ...
            site_first, site_last));
        set(h_TM,'Position',[10+40*(page-1) 500-40*(page-1) figWidth figHeight]);
        figHandles.TM_resistivity(page) = h_TM;

        tl_TM{page} = tiledlayout(h_TM, 2, ncols, ...
            'TileSpacing', 'tight', 'Padding', 'compact');
        figHandles.TM_layout{page} = tl_TM{page};

        % shared axis labels (once for the whole figure)
%         ylabel(tl_TM{page}, 'App. Resistivity / Phase (Degrees)', 'FontSize', 20);
        xlabel(tl_TM{page}, 'Period (s)', 'FontSize', 20);
    end

    %% TM MODE RESISTIVITY (row 1, tile col) - log10(rho), linear y-axis
    figure(figHandles.TM_resistivity(page));
    rho_axes_TM = nexttile(tl_TM{page}, col);
    figHandles.TM_rho_axes{i} = rho_axes_TM;

    if ~isempty(DTMr)
        [xb,yb] = err_log(TTMr,DTMr(:,1),DTMr(:,2),'XLOG',Dlims);
        % OLD: lines = loglog(xb,yb,'k-',TTMr,DTMr(:,1),'kx','LineWidth',1.5,'MarkerSize',marker_size); % plot TM resis data
        lines = semilogx(xb,yb,'k-',TTMr,DTMr(:,1),'x','MarkerEdgeColor', [0.5, 0, 0],'LineWidth',1.5,'MarkerSize',marker_size); % plot TM resis data (log10 rho)
        uistack(lines, 'top')
        hold on;
    end

    % Plot ensemble
    for r = 1:length(randinds)
        ridx = randinds(r);
        if isempty(all_responses{ridx}), continue; end

        RESP_ensemble = all_responses{ridx};
        isite_ens = RESP_ensemble(:,1) == i;
        site_ens = RESP_ensemble(isite_ens,:);

        iTMr_ens = site_ens(:,3) == 5;
        % RTMr_ens = 10.^site_ens(iTMr_ens,6);
        RTMr_ens = site_ens(iTMr_ens,6);     % already log10(rho)

        if ~isempty(RTMr_ens)
            % OLD: hTMres = loglog(TTMr, RTMr_ens, 'Color', ensemble_color, 'LineWidth', 0.5);
            hTMres = semilogx(TTMr, RTMr_ens, 'Color', ensemble_color, 'LineWidth', 0.5);
            hTMres.Color(4) = ensemble_alpha; 
            uistack(hTMres, 'bottom')
        end
    end

    axis(rho_axes_TM, Dlims);

    if col == 1
        
        ylabel(rho_axes_TM, 'log10 App. Res. (ohm-m)','FontSize',20);
        set(rho_axes_TM,'ygrid','off','xgrid','off',...
            'XTickMode','manual',...
            'xtick',xt,...
            'xticklabel',[]);
    else
        
        set(rho_axes_TM,'ygrid','off','xgrid','off',...
            'XTickMode','manual','xtick',xt,...
            'Yticklabel',[],'Xticklabel',[]);
    end
    title(rho_axes_TM, char(sites(i)), 'FontSize', 20);


    %% TM MODE PHASE (row 2, tile ncols + col)
    phase_axes_TM = nexttile(tl_TM{page}, ncols + col);
    figHandles.TM_phase_axes{i} = phase_axes_TM;

    Dplims = [Dlims(1) Dlims(2) -25 115];

    if ~isempty(DTMp)
        [xb,yb] = err_log(TTMp,DTMp(:,1),DTMp(:,2),'XLOG',Dplims);
        lines = semilogx(xb,yb,'k-',TTMp,DTMp(:,1),'x','MarkerEdgeColor', [0.5, 0, 0],'LineWidth',1.5,'MarkerSize',marker_size);
        uistack(lines,"top")
        hold on;
    end

    % Plot ensemble
    for r = 1:length(randinds)
        ridx = randinds(r);
        if isempty(all_responses{ridx}), continue; end

        RESP_ensemble = all_responses{ridx};
        isite_ens = RESP_ensemble(:,1) == i;
        site_ens = RESP_ensemble(isite_ens,:);

        iTMp_ens = site_ens(:,3) == 6;
        RTMp_ens = site_ens(iTMp_ens,6);

        if ~isempty(RTMp_ens)
            hTMphz = semilogx(TTMp, RTMp_ens, 'Color', ensemble_color, 'LineWidth', 0.5); 
            hTMphz.Color(4) = ensemble_alpha; 
            uistack(hTMphz, 'bottom')
        end
    end

    axis(phase_axes_TM, Dplims);
    phase_ticks = [0,15,30,45,60,75,90,105,120,135,150];

    if col == 1
        ylabel(phase_axes_TM, 'Phase (Degrees)','FontSize',20);
        set(phase_axes_TM,'XTickMode','manual','xtick',xt,'XTickLabel',xtl);
    else
        
        set(phase_axes_TM,'ygrid','off','xgrid','off',...
            'YTickMode','manual','Ytick',phase_ticks,'Yticklabel',[],...
            'XTickMode','manual','xtick',xt,'XTickLabel',xtl);
    end


    %% TE MODE FIGURE (created once per page, 2 rows x ncols)
    if col == 1
        h_TE = figure('Name', sprintf('TE Mode - Resistivity & Phase (sites %d-%d)', ...
            site_first, site_last));
        set(h_TE,'Position',[10+40*(page-1) 200-40*(page-1) figWidth figHeight]);
        figHandles.TE_resistivity(page) = h_TE;

        tl_TE{page} = tiledlayout(h_TE, 2, ncols, ...
            'TileSpacing', 'tight', 'Padding', 'compact');
        figHandles.TE_layout{page} = tl_TE{page};

%         ylabel(tl_TE{page}, 'App. Resistivity / Phase (Degrees)', 'FontSize', 20);
        xlabel(tl_TE{page}, 'Period (s)', 'FontSize', 20);
    end

    %% TE MODE RESISTIVITY (row 1, tile col) - log10(rho), linear y-axis
    figure(figHandles.TE_resistivity(page));
    rho_axes_TE = nexttile(tl_TE{page}, col);
    figHandles.TE_rho_axes{i} = rho_axes_TE;

    if ~isempty(DTEr)
        [xb,yb] = err_log(TTEr,DTEr(:,1),DTEr(:,2),'XLOG',Dlims);
        lines = semilogx(xb,yb,'k-',TTEr,DTEr(:,1),'o','MarkerEdgeColor', [0.5, 0, 0],'LineWidth',1.5,'MarkerSize',marker_size);
        uistack(lines,"top")
        hold on;
    end

    % Plot ensemble
    for r = 1:length(randinds)
        ridx = randinds(r);
        if isempty(all_responses{ridx}), continue; end

        RESP_ensemble = all_responses{ridx};
        isite_ens = RESP_ensemble(:,1) == i;
        site_ens = RESP_ensemble(isite_ens,:);

        iTEr_ens = site_ens(:,3) == 1;
        RTEr_ens = site_ens(iTEr_ens,6);     % already log10(rho)

        if ~isempty(RTEr_ens)
            hTEResis = semilogx(TTEr, RTEr_ens, 'Color', ensemble_color, 'LineWidth', 0.5);
            hTEResis.Color(4) = ensemble_alpha; 
            uistack(hTEResis, 'bottom')
        end
    end

    axis(rho_axes_TE, Dlims);

    if col == 1
        
        ylabel(rho_axes_TE, 'log10 App. Res. (ohm-m)','FontSize',20);
   
        set(rho_axes_TE,'ygrid','off','xgrid','off',...
            'XTickMode','manual',...
            'xtick',xt,...
            'xticklabel',[]);
    else
        
        set(rho_axes_TE,'ygrid','off','xgrid','off',...
            'XTickMode','manual','xtick',xt,...
            'Yticklabel',[],'Xticklabel',[]);
    end

    title(rho_axes_TE, char(sites(i)), 'FontSize', 20);


    %% TE MODE PHASE (row 2, tile ncols + col)
    phase_axes_TE = nexttile(tl_TE{page}, ncols + col);
    figHandles.TE_phase_axes{i} = phase_axes_TE;

    if ~isempty(DTEp)
        [xb,yb] = err_log(TTEp,DTEp(:,1),DTEp(:,2),'XLOG',Dplims);
        lines = semilogx(xb,yb,'k-',TTEp,DTEp(:,1),'o','MarkerEdgeColor', [0.5, 0, 0],'LineWidth',1.5,'MarkerSize',marker_size);
        uistack(lines,"top")
        hold on;
    end

    % Plot ensemble
    for r = 1:length(randinds)
        ridx = randinds(r);
        if isempty(all_responses{ridx}), continue; end

        RESP_ensemble = all_responses{ridx};
        isite_ens = RESP_ensemble(:,1) == i;
        site_ens = RESP_ensemble(isite_ens,:);

        iTEp_ens = site_ens(:,3) == 2;
        RTEp_ens = site_ens(iTEp_ens,6);

        if ~isempty(RTEp_ens)
            hTEphz = semilogx(TTEp, RTEp_ens, 'Color', ensemble_color, 'LineWidth', 0.5);
            hTEphz.Color(4) = ensemble_alpha; 
            uistack(hTEphz, 'bottom')
        end
    end

    axis(phase_axes_TE, Dplims);

    if col == 1
        ylabel(phase_axes_TE, 'Phase (Degrees)','FontSize',20);
        
        set(phase_axes_TE,'XTickMode','manual','xtick',xt,'XTickLabel',xtl);
    else
 
        set(phase_axes_TE,'ygrid','off','xgrid','off',...
            'YTickMode','manual','Ytick',phase_ticks,'Yticklabel',[],...
            'XTickMode','manual','xtick',xt,'XTickLabel',xtl);
    end


    
    % Built by copying the tile axes we just made, same idea as
    % plotOneSiteResponse.m, but done here so it's one function call.
    if make_individual_figs

        % ---- TM: log10(resistivity) (top) + phase (bottom) ----
        hSiteTM = figure('Name', sprintf('%s - TM Mode', char(sites(i))), ...
            'Position', [100 100 500 700], 'Visible', 'off');

        axR = subplot(2,1,1);
        copyobj(allchild(rho_axes_TM), axR);
        set(axR, 'XScale', 'log');
        axis(axR, Dlims);
        set(axR, 'XTick', xt, 'XTickLabel', []);
        ylabel(axR, 'log10 App. Res. (ohm-m)', 'FontSize', 20, 'Interpreter', 'none');
        title(axR, char(sites(i)), 'FontSize', 18);
        grid(axR, 'off');

        axP = subplot(2,1,2);
        copyobj(allchild(phase_axes_TM), axP);
        % OLD: axis(axP, axis(phase_axes_TM));
        set(axP, 'XScale', 'log');
        axis(axP, Dplims);
        set(axP, 'XTick', xt, 'XTickLabel', xtl);
        ylabel(axP, 'Phase (Degrees)', 'FontSize', 20);
        xlabel(axP, 'Period (s)', 'FontSize', 20);
        grid(axP, 'off');

        figHandles.TM_site_figs{i} = hSiteTM;

        % ---- TE: log10(resistivity) (top) + phase (bottom) ----
        hSiteTE = figure('Name', sprintf('%s - TE Mode', char(sites(i))), ...
            'Position', [650 100 500 700], 'Visible', 'off');

        axR2 = subplot(2,1,1);
        copyobj(allchild(rho_axes_TE), axR2);
        
        set(axR2, 'XScale', 'log');
        axis(axR2, Dlims);
        set(axR2, 'XTick', xt, 'XTickLabel', []);
        ylabel(axR2, 'log10 App. Res. (ohm-m)', 'FontSize', 20, 'Interpreter', 'none');
        title(axR2, char(sites(i)), 'FontSize', 18);
        grid(axR2, 'off');

        axP2 = subplot(2,1,2);
        copyobj(allchild(phase_axes_TE), axP2);
        
        set(axP2, 'XScale', 'log');
        axis(axP2, Dplims);
        set(axP2, 'XTick', xt, 'XTickLabel', xtl);
        ylabel(axP2, 'Phase (Degrees)', 'FontSize', 20);
        xlabel(axP2, 'Period (s)', 'FontSize', 20);
        grid(axP2, 'off');

        figHandles.TE_site_figs{i} = hSiteTE;

        % go back to the tiled figures so the next site's tiles land correctly
        figure(figHandles.TM_resistivity(page));
    end


    drawnow;

  
end


linkaxes([figHandles.TM_rho_axes{:}], 'xy');    % all TM rho linked
linkaxes([figHandles.TM_phase_axes{:}], 'xy');  % all TM phase linked
linkaxes([figHandles.TE_rho_axes{:}], 'xy');    % all TE rho linked
linkaxes([figHandles.TE_phase_axes{:}], 'xy');  % all TE phase linked


%% HELPER FUNCTIONS 
function [lims,orient] = set_lims(dir,periods,rho)
% (no longer called - kept for reference; limits are now computed inline)
fid = fopen([dir '/limits.mat'],'r');
if(fid > 0 )
    fclose(fid)
    eval( [ 'load ' dir '/limits.mat'] ) ;
elseif(nargin == 3 )
    x_min = min(periods);
    x_max = max(periods);
    xx_min = 10^(floor(log10(x_min)));
    if ((log10(x_min)-log10(xx_min)) < 0.15)
        xx_min = 10^(log10(xx_min)-0.3);
    end
    xx_max = 10^(ceil(log10(x_max)));
    if ((log10(xx_max)-log10(x_max)) < 0.15)
        xx_max = 10^(log10(xx_max)+0.3);
    end
    y_min = min(min(rho));
    y_max = max(max(rho));
    yy_min = 10^(floor(log10(y_min)));
    if ((log10(y_min)-log10(yy_min)) < 0.15)
        yy_min = 10^(log10(yy_min)-0.3);
    end
    yy_max = 10^(ceil(log10(y_max)));
    if ((log10(yy_max)-log10(y_max)) < 0.15)
        yy_max = 10^(log10(yy_max)+0.3);
    end
    lims = [xx_min, xx_max, yy_min, yy_max];
    orient = 0.;
else
    lims = [.01,1000,1,10000];
    orient = 0.;
end

function [xt, xtl] = period_ticks(xlims)
% Decade ticks with plain-number labels, covering any period range.
p1 = ceil(log10(xlims(1)) - 1e-9);
p2 = floor(log10(xlims(2)) + 1e-9);
xt  = 10.^(p1:p2);
xtl = compose('%g', xt);

function [xb,yb] = err_log(x,y,yerr,ll,lims,bAllowNeg)
n = size(x);
xb = zeros(6,n(2));
yb = zeros(6,n(2));
barsize = .0075;
% barsize = .02;
if strcmpi(ll, 'XLOG')
    dx = log(lims(2)/lims(1))*barsize;
    xb(3,:)  = log(x);
    xb(4,:)  = xb(3,:);
    xb(1,:) = xb(3,:) - dx;
    xb(2,:) = xb(3,:) + dx;
    xb(5,:) = xb(3,:) - dx;
    xb(6,:) = xb(3,:) + dx;
    xb = exp(xb);
else
    dx = (lims(2)-lims(1))*barsize;
    xb(3,:)  = x;
    xb(4,:)  = xb(3,:);
    xb(1,:) = xb(3,:) - dx;
    xb(2,:) = xb(3,:) + dx;
    xb(5,:) = xb(3,:) - dx;
    xb(6,:) = xb(3,:) + dx;
end
yb(1,:) = (y - 2*yerr)';
yb(2,:) = (y - 2*yerr)';
yb(3,:) = (y - 2*yerr)';
yb(4,:) = (y + 2*yerr)';
yb(5,:) = (y + 2*yerr)';
yb(6,:) = (y + 2*yerr)';

if exist('bAllowNeg','var') && ~bAllowNeg
    yb(:) = max(yb,lims(3)/10);
end