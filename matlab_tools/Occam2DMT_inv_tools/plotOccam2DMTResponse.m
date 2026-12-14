%-------------------------------------------------------------------------------
% plotOccam2DMTResponse
%
% A matlab script to plot OCCAM2DMT model responses
%
% Written by:  Kerry Key
%              Scripps Institution of Oceanography
%              kkey@ucsd.edu
%
% Modified to ensure data plots on top with TE=color7, TM=color6
%
% *** MODIFIED: added optional 3rd input argument, respColor, so you can
%     choose the model-response line color per call, e.g.:
%       plotOccam2DMTResponse('RESP15.resp', 'data.dat', Colors(4,:))  % blocky
%       plotOccam2DMTResponse('RESP10.resp', 'data.dat', Colors(5,:))  % smooth
%     Default (if omitted) is still Colors(4,:), same as before. Note:
%     each call still creates its own NEW set of figures - this does NOT
%     overlay blocky and smooth response curves on the same axes. ***
%
% *** MODIFIED: added optional 4th input argument, rhoscale:
%       'log'    (default) - unchanged original function: linear
%                 resistivity plotted on a log-log axis.
%       'linear' - NEW: plots log10(rho) directly on a LINEAR y-axis
%                 (no 10.^ exponentiation), matching the
%                 plotRamBO2DMTResponse "log10(rho) (ohm-m)" style.
%     Example:
%       plotOccam2DMTResponse('RESP15.resp','data.dat',Colors(4,:),'linear')
%     ***
%
% *** MODIFIED: removed erroneous linkaxes([rho_axes, ph_axes], 'y') call
%     in the per-site figure (resistivity and phase are different units
%     and should not share a Y-axis). Also unified the resistivity y-axis
%     label to plain "log10 App. Res. (ohm-m)" in both the per-site AND
%     all-sites overview figures, and added plain-number XTickLabels
%     (e.g. '1','10','100') everywhere xtick is set manually, so period
%     axes no longer show MATLAB's default 10^0, 10^1... notation. ***
%
% A few of the subfunctions here are from the Matlab potting routines for Egbert's
% MT response files.
%
% Version 1.0,  2000...
%
% This program is very sloppy and at some point i'll rewrite it.  Limits
% are hardwired in some places.
%
%
%-------------------------------------------------------------------------------
function plotOccam2DMTResponse(varargin)
%-----------------------------------------------------------------------------------
% for Blocky Occam the color is Colors(4,:), 
% for Smooth Occam use Colors(5,:)
Colors = brewermap(8, 'dark2');                 % nice colors
set(groot, 'DefaultFigureColor', 'w'); %  default figure background white
set(groot, 'DefaultAxesFontSize', 18); %  axes font size
set(groot, 'DefaultTextFontSize', 18); % text font size
set(groot, 'DefaultAxesFontName', 'Arial'); %  axes font
set(groot, 'DefaultTextFontName', 'Arial'); %  text font
set(groot, 'DefaultLegendBox', 'off'); % turn off legend box
set(groot, 'DefaultAxesXGrid', 'off'); % x-grid off
set(groot, 'DefaultAxesYGrid', 'off'); % y-grid off
set(groot, 'DefaultLineMarkerSize', 7); 

%-----------------------------------------------------------------------------------
% GET MODEL RESPONSE FILE
%-----------------------------------------------------------------------------------


if nargin ==0
    [fname, pname]=uigetfile('*','Select OCCAM2DMT Model Response File: ');
    RESP=load(strcat(pname,fname));
else
    if exist(varargin{1},'file')
        RESP=load(varargin{1});
    else
        %        [p n e v ] = fileparts(varargin{1});
        [p, n, e] = fileparts(varargin{1});
        if exist(n,'file')
            RESP = load(n);
        else
            disp(sprintf('Error, can not open response file: %s',varargin{1}))
        end
    end
end

%------------------------------------------------------------------------------------
% GET DATA FILE
%------------------------------------------------------------------------------------
% Get file name
if nargin ==0
    [file, path] =uigetfile('*','Select OCCAM DATA file to plot:  ');
    filename = strcat(path,file);
else
    filename = varargin{2};
end

% GET RESPONSE LINE COLOR (optional 3rd argument)
% Default matches original behavior: Colors(4,:) (blocky Occam color)
if nargin >= 3 && ~isempty(varargin{3})
    respColor = varargin{3};
else
    respColor = Colors(4,:);
end


TE_Style = ':';    % TE model response
TM_Style = '-';   % TM model response

% GET RESISTIVITY AXIS SCALE (optional 4th argument)
% 'log' (default, original func) or 'linear' (log10(rho) on linear y-axis)
if nargin >= 4 && ~isempty(varargin{4})
    rhoscale = varargin{4};
else
    rhoscale = 'log';
end
useLinearRho = strcmpi(rhoscale, 'linear');
if useLinearRho
    plotRhoFcn = @semilogx;   % log10(rho) values plotted on a linear y-axis
else
    plotRhoFcn = @loglog;     % linear rho values plotted on a log y-axis (original)
end

% Get file contents:
[datfrm,datdes,nsites,sites,offsts,nfre,freqs, ...
    ndblks,DATA]= readDATA(filename);

freqs = freqs';
%--------------------------------------------------------------------------------------
% PLOT MODEL RESPONSES AND DATA
%--------------------------------------------------------------------------------------
h_all=figure;  set(h_all,'position',[10 10 nsites*120 250]);
h_all_resid=figure;  set(h_all_resid,'position',[10 10 nsites*120 250]);
Dlims = []; % [1 100000 1 1000];
all_rho_axes = []; all_ph_axes = []; all_rho_resid = []; all_ph_resid = [];

% DECODE EACH SITE'S DATA AND RESP ARRAYS
for i =1:nsites
    % EXTRACT SITE'S DATA:
    isite = DATA(:,1) ==i;
    site = DATA(isite,:);
    iTMr = site(:,3) == 5;                          % TM app rho index
    if useLinearRho
        DTMr = [site(iTMr,4), site(iTMr,5)];        % TM app rho data - already log10(rho), no conversion
    else
        DTMr = [10.^site(iTMr,4),site(iTMr,5) ];    % TM app rho data
        DTMr(:,2) = DTMr(:,1).*DTMr(:,2)./.434;     % TM error
    end
    TTMr = 1./freqs(site(iTMr,2));                  % TM periods
    iTMp = site(:,3) == 6;                          % TM phase index
    DTMp = site(iTMp,4:5);                          % TM phase data
    TTMp = 1./freqs(site(iTMp,2));                  % TM phase periods
    iTEr = site(:,3) == 1;                          % TE app rho index
    if useLinearRho
        DTEr = [site(iTEr,4), site(iTEr,5)];        % already log10(rho), no conversion
    else
        DTEr = [10.^site(iTEr,4), site(iTEr,5)];
        DTEr(:,2) = DTEr(:,1).*DTEr(:,2)./.434;
    end
    TTEr = 1./freqs(site(iTEr,2));
    iTEp = site(:,3) == 2;                          % TE phase index
    DTEp = site(iTEp,4:5);
    TTEp = 1./freqs(site(iTEp,2));
    iTPr = site(:,3) == 3;                          % Tipper real index
    DTPr = site(iTPr,4:5);
    TTPr = 1./freqs(site(iTPr,2));
    iTPi = site(:,3) == 3;                          % Tipper imaginary index
    DTPi = site(iTPi,4:5);
    TTPi = 1./freqs(site(iTPi,2));
    
    % Set data plot limits
    if ~isempty(DTEr) || ~isempty(DTMr)
        mx = max(1./freqs); mn = min(1./freqs);
        if useLinearRho
            % values are already log10(rho); pad linearly instead of by decade
            xx_min = 10^(floor(log10(mn)));
            if ((log10(mn)-log10(xx_min)) < 0.15), xx_min = 10^(log10(xx_min)-0.3); end
            xx_max = 10^(ceil(log10(mx)));
            if ((log10(xx_max)-log10(mx)) < 0.15), xx_max = 10^(log10(xx_max)+0.3); end
            all_rho_log = [DTMr(:,1)' DTEr(:,1)'];
            y_min = min(all_rho_log); y_max = max(all_rho_log);
            rho_pad = 0.15*(y_max - y_min);
            if rho_pad <= 0, rho_pad = 0.2; end
            Dlims = [xx_min xx_max y_min-rho_pad y_max+rho_pad];
        else
            Dlims = set_lims([],1./freqs,[DTMr(:,1)' DTEr(:,1)']);
        end
        %  Dlims = [Dlims(1) Dlims(2) .1 10000];
    end
    if ~isempty(DTPr) || ~isempty(DTPi)  % Tipper plot limits
        mx = max(1./freqs); mn = min(1./freqs);
        DTlims = [mn/5 mx*5 -1 1 ];
    end
    
    
    % EXTRACT SITE'S RESP:
    isite = RESP(:,1) ==i;
    site   = RESP(isite,:);
    iTMr   = site(:,3) == 5;
    if useLinearRho
        RTMr = site(iTMr,6);                % already log10(rho), no conversion
    else
        RTMr = 10.^site(iTMr,6);
    end
    TMRres = site(iTMr,7);
    iTMp   = site(:,3) == 6;
    RTMp   = site(iTMp,6);
    TMPres = site(iTMp,7);
    iTEr   = site(:,3) == 1;
    if useLinearRho
        RTEr = site(iTEr,6);                % already log10(rho), no conversion
    else
        RTEr = 10.^site(iTEr,6);
    end
    TERres = site(iTEr,7);
    iTEp   = site(:,3) == 2;
    RTEp   = site(iTEp,6);
    TEPres = site(iTEp,7);
    
    iTPr   = site(:,3) == 3;
    RTPr   = site(iTPr,6);
    TPRres = site(iTPr,7);
    iTPi   = site(:,3) == 4;
    RTPi   = site(iTPi,6);
    TPIres = site(iTPi,7);
    
    Rlims = Dlims;
    
    %         RTlims =  DTlims;
    
    %-----------------
    % Plot up current site as individual figure, and part of all in one
    % figure:
    %--------------
    if ~isempty(DTEr) || ~isempty(DTMr) || ~isempty(DTEp) || ~isempty(DTMp)
        % TE or TM data present
        % DGM 12/15/2005 - stack the figures
        if exist( 'hlast', 'var' )        % make sure prev plot is selected so
            figure(hlast);                % getStackedFig() will stack below it.
        end
        hlast = getStackedFig();
        
        % RHO
        rho_axes = subplot(2,1,1);
        
        % PLOT RESP FIRST (so data will be on top)
        h_RTM = plotRhoFcn(TTMr,RTMr(:,1), TM_Style,'Color',respColor,LineWidth=2);
        hold on;
        h_RTE = plotRhoFcn(TTEr,RTEr(:,1),TE_Style,'Color', respColor,LineWidth=2);
        
        % PLOT DATA IN BLACK (on top of response lines)
        [xb,yb] = err_log(TTMr,DTMr(:,1),DTMr(:,2),'XLOG',Dlims);
        h_DTM = plotRhoFcn(TTMr, DTMr(:,1), 'kx', xb, yb, 'k-','LineWidth', 1.5);
        
        if ~isempty(DTMr);
            hold on;
        end
        
        [xb,yb] = err_log(TTEr,DTEr(:,1),DTEr(:,2),'XLOG',Dlims);
        h_DTE = plotRhoFcn(TTEr, DTEr(:,1), 'ko', xb, yb, 'k-','LineWidth', 1.5);
        
        if ~isempty(DTEr); hold on; end
        
        axis(Dlims);
        % set(gca,'FontWeight','bold','FontSize',12)
        if useLinearRho
            ylabel('log10 App. Res. (ohm-m)');
        else
              ylabel('App. Resitivity');
        end
        %text = {'DATA TE' 'DATA TM' 'RESP TE' 'RESP TM'};
        leg_hndle=[];
        text = {};
        
        if ~isempty(h_DTE)
            leg_hndle =[leg_hndle, h_DTE(1)];
            text = [text {'DATA TE'}];
        end
        if ~isempty(h_DTM)
            leg_hndle = [leg_hndle,h_DTM(1)];
            text = [text {'DATA TM'}];
        end
        if ~isempty(h_RTE)
            leg_hndle =[leg_hndle, h_RTE(1)];
            text = [text {'RESP TE'}];
        end
        if ~isempty(h_RTM)
            leg_hndle = [leg_hndle,h_RTM(1)];
            text = [text {'RESP TM'}];
        end
        
        if ~isempty(leg_hndle)
            h_leg = legend(leg_hndle,text); set(h_leg);
        end
        
        title(char(sites(i)));
        
        % PHASE:
        ph_axes = subplot(2,1,2);
        
        % PLOT RESP FIRST (so data will be on top)
        Rlims = [Rlims(1) Rlims(2) -25 115];
        lines = semilogx(TTMp,RTMp(:,1),TM_Style, 'Color', respColor,LineWidth=2);
        hold on;
        lines = semilogx(TTEp,RTEp(:,1),TE_Style,'Color',respColor,LineWidth=2);
        
        % PLOT DATA IN BLACK (on top)
        Dplims = [Dlims(1) Dlims(2) -25 115];
        [xb,yb] = err_log(TTMp,DTMp(:,1),DTMp(:,2),'XLOG',Dplims);
        lines = semilogx(xb,yb,'k-',TTMp,DTMp(:,1),'kx','LineWidth',1.5);
        
        if ~isempty(DTMp); hold on; end;
        [xb,yb] = err_log(TTEp,DTEp(:,1),DTEp(:,2),'XLOG',Dplims);
        lines = semilogx(xb,yb,'k-',TTEp,DTEp(:,1),'ko','LineWidth',1.5);
        
        if ~isempty(DTEp); hold on; end
        
        %set(gca,'FontWeight','bold','FontSize',12)
        xlabel('Period (s)');
        ylabel('Phase (Degrees)');
        axis(Dplims);
        
        set(rho_axes,'ygrid','off','xgrid','off');
        %set(rho_axes,'FontWeight','bold');
        phase_ticks = [-150 -120 -90 -60 -30 0 30 60 90 120 150];
        % set(ph_axes,'ygrid','on','xgrid','on','YTickMode','manual',...
        % 'Ytick',phase_ticks);
        
        period_ticks_full = [0.01 0.1 1 10 100 1000];
        period_labels_full = {'0.01','0.1','1','10','100','1000'};
        
        if useLinearRho
            set(rho_axes,'ygrid','off','xgrid','off',...
                'XTickMode','manual','xtick',period_ticks_full,...
                'XTickLabel',period_labels_full);
        else
            set(rho_axes,'ygrid','off','xgrid','off',...
                'XTickMode','manual','xtick',period_ticks_full,...
                'XTickLabel',period_labels_full,...
                'YTickMode','manual','Ytick',[.1 1 10 100 1000 10000],...
                'YTickLabel',{'0.1','1','10','100','1000','10000'});
        end
        set(ph_axes,'ygrid','off','xgrid','off',...
            'XTickMode','manual','xtick',period_ticks_full,...
            'XTickLabel',period_labels_full);
        set(gcf, 'Position', [506 199 519 685])
        
        
    end  % TE | TM data figure
    
    
    % TIPPER FIGURE:
    if ~isempty(DTPr) || ~isempty(DTPi)
        if exist( 'hlast', 'var' )        % make sure prev plot is selected so
            figure(hlast);                % getStackedFig() will stack below it.
        end
        hlast = getStackedFig();
        
        tpr_axes = subplot(2,1,1);
        set(gca,'xscale','log')
        title(char(sites(i)));
        if ~isempty(DTPr); hold on; end
        
        [xb,yb] = err_log(TTPr,DTPr(:,1),DTPr(:,2),'XLOG',DTlims);
        lines = semilogx(xb,yb,'k-',TTPr,DTPr(:,1),'kx','LineWidth',1.5);
        lines = semilogx(TTPr,RTPr(:,1),'k-','LineWidth',1.5);
        ylabel('Tipper Real');
        axis(DTlims);
        tpi_axes = subplot(2,1,2);
        
        if ~isempty(DTPi); hold on; end
        
        set(gca,'xscale','log')
        [xb,yb] = err_log(TTPi,DTPi(:,1),DTPi(:,2),'XLOG',DTlims);
        %             lines = semilogx(xb,yb,'r-',TTPi,DTPi(:,1),'rx' );
        lines = semilogx(xb,yb,'k-',TTPi,DTPi(:,1),'kx','LineWidth',1.5);
        lines = semilogx(TTPi,RTPi(:,1),'k-','LineWidth',1.5);
        ylabel('Tipper Imaginary');
        xlabel('Period(s)')
        axis(DTlims);
        
    end
    
    %%
    %RHO
    figure(h_all);
    indx = i;
    
    if indx>ceil(nsites/2);
        indx = indx+ceil(nsites/2);
    end
    
    %rho_axes = subplot(4,ceil(nsites/2),indx);
    %postion rho axes to be upper 2/3 or so...
    rho_axes = subplot('position',[1/15+1/nsites*(i-1)*.9 .55 1/nsites-1/nsites*.10  .35]);
    
    % PLOT RESP FIRST (so data will be on top)
    h_RTM = plotRhoFcn(TTMr,RTMr(:,1),TM_Style, 'Color', respColor,'LineWidth',2);
    hold on;
    h_RTE = plotRhoFcn(TTEr,RTEr(:,1),TE_Style,'Color', respColor,'LineWidth',2);
    
    % PLOT DATA IN BLACK (on top)
    if ~isempty(DTMr)
        [xb,yb] = err_log(TTMr,DTMr(:,1),DTMr(:,2),'XLOG',Dlims);
        lines = plotRhoFcn(xb,yb,'k-',TTMr,DTMr(:,1),'kx','LineWidth',1.5);
    end
    
    if ~isempty(DTMr);
        hold on;
    end
    
    if ~isempty(DTEr)
        [xb,yb] = err_log(TTEr,DTEr(:,1),DTEr(:,2),'XLOG',Dlims);
        lines = plotRhoFcn(xb,yb,'k-',TTEr,DTEr(:,1),'ko','LineWidth',1.5);
    end
    
    if ~isempty(DTEr);
        hold on;
    end
    
    axis(Dlims);
    
    
    period_ticks = [1 10 100 1000];
    period_ticklabels = {'1','10','100','1000'};
    
    if i == 1;
        if useLinearRho
            ylabel('log10 App. Res. (ohm-m)');
            set(rho_axes,'ygrid','off','xgrid','off',...
                'XTickMode','manual',...
                'xtick',period_ticks,...
                'xticklabel',[]);
        else
            % ylabel('App. Resisitivity',FontSize=20);
            ylabel('App. Resistivity');
            set(rho_axes,'ygrid','off','xgrid','off',...
                'XTickMode','manual',...
                'xtick',period_ticks,...
                'xticklabel',[],...
                'YTickMode','manual',...
                'Ytick',[.1 1 10 100 1000 10000]);
        end
    else
        if useLinearRho
            set(rho_axes,'ygrid','off','xgrid','off',...
                'XTickMode','manual','xtick',period_ticks,...
                'Yticklabel',[],'Xticklabel',[]);
        else
            set(rho_axes,'ygrid','off','xgrid','off',...
                'YTickMode','manual','Ytick',[.1 1 10 100 1000 10000],...
                'XTickMode','manual','xtick',period_ticks,...
                'Yticklabel',[],'Xticklabel',[]);
        end
    end
    
    % set(rho_axes,'FontWeight','bold');
    text = strcat(char(sites(i)));     %,': ',' TE = Green, TM = Red');
    title(text)
    
    %PHASE:
    %ph_axes = subplot(4,ceil(nsites/2),indx+ceil(nsites/2));
    ph_axes = subplot('position',[1/15+1/nsites*(i-1)*.9 .20 1/nsites-1/nsites*.10  .30]);
    Dplims = [Dlims(1) Dlims(2) -25 115];
    
    %resp FIRST (so data on top)
    lines = semilogx(TTMp,RTMp(:,1),TM_Style,'Color', respColor,'LineWidth',2);
    hold on;
    lines = semilogx(TTEp,RTEp(:,1),TE_Style,'Color', respColor,'LineWidth',2);
    
    % DATA IN BLACK (on top)
    if ~isempty(DTMp)
        [xb,yb] = err_log(TTMp,DTMp(:,1),DTMp(:,2),'XLOG',Dplims);
        lines = semilogx(xb,yb,'k-',TTMp,DTMp(:,1),'kx','LineWidth',1.5);
    end
    
    if ~isempty(DTMp);
        hold on;
    end
    
    if ~isempty(DTEp)
        [xb,yb] = err_log(TTEp,DTEp(:,1),DTEp(:,2),'XLOG',Dplims);
        lines = semilogx(xb,yb,'k-',TTEp,DTEp(:,1),'ko','LineWidth',1.5);
    end
    
    if ~isempty(DTEp);
        hold on;
    end
    
    %  set(gca,'FontWeight','bold','FontSize',12)
    axis(Dplims)
    phase_ticks = [-0,15.,30.,45.,60.,75.,90. 105 120 135 150];
    
    if i==1
        xlabel('Period (s)');
        ylabel('Phase (Degrees)');
        set(ph_axes,'XTickMode','manual',...
            'xtick',period_ticks,'XTickLabel',period_ticklabels);
        

    else
        set(ph_axes,'ygrid','off','xgrid','off','YTickMode','manual',...
            'Ytick',phase_ticks,'Yticklabel',[],...
            'XTickMode','manual',...
            'xtick',period_ticks,'XTickLabel',[]);
    end
    %  set(ph_axes,'FontWeight','bold')
    all_rho_axes(end+1) = rho_axes; 
    all_ph_axes(end+1)  = ph_axes;  
    
    %-------------------
    % Residual Figure:
    %---------------------
    %RHO
    figure(h_all_resid);
    indx = i;
    if indx>ceil(nsites/2);
        indx = indx+ceil(nsites/2);
    end
    rho_axes = subplot('position',[1/15+1/nsites*(i-1)*.9 .55 1/nsites-1/nsites*.10  .35]);
    if ~isempty(DTMr)
        semilogx(TTMr,(DTMr(:,1)-RTMr(:,1))./DTMr(:,2),'.-','Color', respColor,'LineWidth',1.5);
    end
    if ~isempty(DTMr); hold on; end
    if ~isempty(DTEr)
        semilogx(TTEr,(DTEr(:,1)-RTEr(:,1))./DTEr(:,2),'.-','Color', respColor,'LineWidth',1.5);
    end
    if ~isempty(DTEr); hold on; end
    
    axis([Dlims(1) Dlims(2) -5 5]);
    
    if i == 1;
        ylabel('Ap. Res. Residual');
        set(rho_axes,'ygrid','off','xgrid','off');
    else
        set(rho_axes,'ygrid','off','xgrid','off');
    end
    text = strcat(char(sites(i)));     %,': ',' TE = Green, TM = Red');
    title(text)
    
    %PHASE:
    ph_axes = subplot('position',[1/15+1/nsites*(i-1)*.9 .20 1/nsites-1/nsites*.10  .30]);
    if ~isempty(DTMp)
        semilogx(TTMp,(DTMp(:,1)-RTMp(:,1))./DTMp(:,2),'.-', 'Color', respColor,'LineWidth',1.5);
    end
    if ~isempty(DTMp); hold on; end
    if ~isempty(DTEp)
        semilogx(TTEp,(DTEp(:,1)-RTEp(:,1))./DTEp(:,2),'.-','Color', respColor,'LineWidth',1.5);
    end
    axis([Dlims(1) Dlims(2) -5 5]);
    
    if i==1
        xlabel('Period (s)');
        ylabel('Phase Residual');
        set(ph_axes,'ygrid','off','xgrid','off');
    else
        set(ph_axes,'ygrid','off','xgrid','off');
    end
    all_rho_resid(end+1) = rho_axes; %#ok<AGROW>
    all_ph_resid(end+1)  = ph_axes;  %#ok<AGROW>
    
end
% END DATA STUFF

figure(h_all);
linkaxes(all_rho_axes, 'xy');   % link all resistivity x-axes
linkaxes(all_ph_axes, 'xy');    % link all phase x-axes


figure(h_all_resid);
linkaxes(all_rho_resid, 'xy');
linkaxes(all_ph_resid, 'xy');




%--------------------------------------------------------------------------
function [lims,orient] = set_lims(dir,periods,rho)
%--------------------------------------------------------------------------
fid = fopen([dir '/limits.mat'],'r');
if(fid > 0 )
    %   a limits file is found in the current directory; use this to define
    %   initial limits
    fclose(fid)
    eval( [ 'load ' dir '/limits.mat'] ) ;
elseif(nargin == 3 )
    % use max/min limits of periods, rho to set limits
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
    % use some general limits
    lims = [.01,1000,1,10000];
    orient = 0.;
end

%--------------------------------------------------------------------------
function [xb,yb] = err_log(x,y,yerr,ll,lims,bAllowNeg)
%--------------------------------------------------------------------------
%err_log : used for plotting error bars with a y-axis log scale
%  takes VECTORS x and y and outputs matrices (one row per
% data point) for plotting error bars
%    ll = 'XLOG' for log X axis
%***********************************************************************

n = size(x);
xb = zeros(6,n(2));
yb = zeros(6,n(2));
barsize = .0075;
if strcmpi(ll, 'XLOG');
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
yb(1,:) = (y - yerr)';
yb(2,:) = (y - yerr)';
yb(3,:) = (y - yerr)';
yb(4,:) = (y + yerr)';
yb(5,:) = (y + yerr)';
yb(6,:) = (y + yerr)';

% DGM 10/6/05 Don't allow negative values!
% DGM 8/7/06 By default, allow negatives.  This routine is used by many
% different fctns and some of them expect this behavior.
if exist('bAllowNeg','var') && ~bAllowNeg
    yb(:) = max(yb,lims(3)/10);
end

return

%--------------------------------------------------------------------------
function [hfig] = getStackedFig( nSize )
%--------------------------------------------------------------------------
% getStackedFig() - return a new figure handle, stacked below the last
% active figure (gcf) or at the top/left if there are no figures open.
%
% David Myer, Oct 2005
%
% Params:
%   nSize   - (optional) if specified, should be 2 numbers to use as the
%           width & height of the window in pixels.
%----------------------------------------------------------------------

% Force previous figures to finish showing so we can get accurate
% positions.
drawnow;

nScrn = get(0, 'ScreenSize');
nScrnRight = nScrn(3);
nScrnTop   = nScrn(4);
% There may be multiple screens or chopped off areas of the screen (such
% as for the menu bar).  ScreenSize gives the full area of combined
% screens, not the writable area of the main monitor.  Use
% monitorposition instead.  Note that it gives left,top instead of
% left,bottom like ScreenSize.
%     nMon = get(0,'monitorposition');
%     if size(nMon,1) > 1
%         % n monitor system, use widest monitor
%         nMon = sortrows(nMon, -3); % sort descending by col 3 (width)
%         nMon = nMon(1,:);
%     end
%     nScrnRight = nMon(3) + nMon(1) - 1;
%     nScrnTop   = nMon(4) + nMon(2) - 1;
%
%%BUG: if the 2nd monitor is *below* the primary, then nScrnTop is not high
%%enough.

%%BUG: if the 2nd monitor is *left* of the primary, then nScrnRight is not
%%far enough right and scrn left needs to be set.

% get current figure's size or use bottom left corner
f = get(0,'Currentfigure');
if isempty(f)       % no figure open
    nPos = [1-22 1 0 0];
else
    nPos = get( f, 'Position' );
end
nPos(1) = nPos(1) + 22;     % move to right
nPos(2) = nPos(2) - 22;     % and down

% Get new figure and its size.
hfig = figure;
if exist('nSize','var') && isnumeric(nSize) && length(nSize) == 2
    nPos(3:4) = nSize;
else
    rect_win = get(hfig, 'Position' );
    nPos(3:4) = rect_win(3:4);
end

% If position is off right edge of the screen, move back to left,top
if nPos(1) + nPos(3) > nScrnRight
    nPos(1) = 1;
    nPos(2) = -1;       % trigger repos of bottom.
end

% If position is off bottom, move back up to top
if nPos(2) < 0
    nPos(2) = nScrnTop - nPos(4);
end

set( hfig, 'Position', nPos );

return;

%--------------------------------------------------------------------------
function [datfrm,datdes,nsites,sites,offsts,nfre,freqs, ...
    ndblks,DATA]= readDATA(datfile)
%--------------------------------------------------------------------------
% function readDATA.m
% Version 1.0, July 2001
% Written by: Kerry Key IGPP/SIO/UCSD
%
% A matlab script to read an OCCAM2DMT DATA file
%
% Usage:
%        [datfrm,datdes,nsites,sites,offsts,nfre,freqs, ...
%         ndblks,DATA]= readDATA(datfile);
%
% Inputs
%        datfile: OCCAM2DMT DATA file name (string format)
%
% Outputs:
% 		datfrm
% 		datdes
% 		nsites
% 		sites(nsites)
% 		offsts(nsites)
% 		nfre:            Also can be found in MESH FILE, if running FWD PW2D
% 		freqs(nfre):     Also can be found in  MESH FILE, if running FWD PW2D
% 		ndblks:          Number of data blocks
% 		DATA(ndblks,5):  Ndblks by [SITE  FREQ#  TYPE  DATUM  ERR]
%
%--------------------------------------------------------------------------


% OPEN AND READ IN DATA FILE (to get site offsets):
fiddat = fopen(datfile,'r');
cline  = fgets(fiddat);
datfrm = sscanf(cline,'FORMAT:           %80c');
if  strcmp(deblank(datfrm),'OCCAM2DMTDATA_2.0')
    ndp = 4;
else
    ndp =3;
end

cline  = fgets(fiddat);
datdes = sscanf(cline,'DESCRIPTION:      %80c');
cline  = fgets(fiddat);
nsites = sscanf(cline,'SITES:            %f');
for i  = 1:nsites
    cline    = fgets(fiddat);
    sites(i) = cellstr(sscanf(cline,'%s'));
end
string = fgets(fiddat);   
offsts = fscanf(fiddat,'%f',nsites);
cline  = fgets(fiddat);  
cline  = fgetl(fiddat);
nfre   = sscanf(cline,'FREQUENCIES:%f');
freqs  = fscanf(fiddat,'%f',nfre);
cline  = fgets(fiddat); 
cline  = fgets(fiddat);
ndblks = sscanf(cline,'DATA BLOCKS:%f');
string = fgets(fiddat); 
DATA   = fscanf(fiddat,'%f %f %f %f %f',[ndp+2 ndblks]);
DATA=DATA';
fclose(fiddat);