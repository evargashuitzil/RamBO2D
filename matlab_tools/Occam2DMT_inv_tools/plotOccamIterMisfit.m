function plotOccamIterMisfit( sFullFile )
%--------------------------------------------------------------------------    
% function plotOccamIterMisfit(sFullFile);
%
% Reads in all iteration files up to lastfile and plots up the misfit and
% roughness
%
% Kerry Key
% Scripps Institution of Oceanography
% 
% 09/01/2006 Created
% DGM Nov 2006 - updated to new iteration format & file naming convention
%--------------------------------------------------------------------------
%     ilast = str2num(sFullFile(end-1:end));

    Colors = brewermap(8, 'dark2');
    set(groot, 'DefaultFigureColor', 'w'); %  default figure background white
    % set(groot, 'DefaultAxesColorOrder', Colors); %  color order
    % set(groot, 'DefaultLineLineWidth', 3); %  line width
    set(groot, 'DefaultAxesFontSize', 20); %  axes font size
    set(groot, 'DefaultTextFontSize', 20); % text font size
    set(groot, 'DefaultAxesFontName', 'Arial'); %  axes font
    set(groot, 'DefaultTextFontName', 'Arial'); %  text font
    set(groot, 'DefaultLegendBox', 'off'); % turn off legend box
    
    set(groot, 'DefaultAxesXGrid', 'off'); % x-grid off
    set(groot, 'DefaultAxesYGrid', 'off'); % y-grid off


    [sPath,sName,sExt] = fileparts( sFullFile );
    ilast = str2num( sName(end-1:end) );
    
    for i = 1:ilast
%        iterfl = sprintf('ITER%02.0f',i);
%         [itrform,descr,modfile,datfile,ittime,maxitr,tolreq,iruf, ...
%          idebug,numit,pmu,rlast,tobt,ifftol,nparam,iterrho]...
%          = readITER(iterfl);
%         misfit(i) = tobt;
%         roughness(i) = rlast;
        sIterFile = sprintf( '%s%02.0f%s', sName(1:end-2), i, sExt );
        [stIter, nParamValues] = readITER( fullfile( sPath, sIterFile ) );
        misfit(i)    = stIter.nMisfit;
        roughness(i) = stIter.nRoughness;
    end

% %%% TRY for Blocky Occam with occam start model 
%     for i = 1:ilast
%         sIterFile = sprintf( '%s%02.0f%s', sName(1:end-2), i, sExt );
%         sFullPath = fullfile( sPath, sIterFile );
%     
%         % CHECK IF FILE EXISTS BEFORE TRYING TO READ IT
%         if ~exist(sFullPath, 'file')
%             warning(['File not found, skipping: ' sIterFile]);
%             continue;
%         end
%     
%         [stIter, nParamValues] = readITER( sFullPath );
%         misfit(i)    = stIter.nMisfit;
%         roughness(i) = stIter.nRoughness;
%     end

    %%
    % plot it:
    
    figure;
    
    % Misfit
    subplot(3,1,1)
%     plot(misfit,'.-');
    plot(misfit, '.-', 'Color', Colors(1,:), 'MarkerSize', 25,...
            'LineWidth', 2);
    hold on 
    xlims = xlim;
    plot(xlims, [1, 1], '--k', 'LineWidth', 0.8); 
    xlabel('Iteration Number');
    ylabel('RMS Misfit');
    ylim([0.5*1 max(misfit)])
    
    % Model roughness
    subplot(3,1,2); 
    plot(roughness,'.-',  'Color', Colors(2,:), 'MarkerSize', 25,...
            'LineWidth', 2);
    xlabel('Iteration Number');
    ylabel('Roughness');
 
    subplot(3,1,3); 
    plot(roughness,misfit,'.-','Color', Colors(3,:), 'MarkerSize', 25,...
            'LineWidth', 2);
    xlabel('Roughness');
    ylabel('Misfit');
    set(gcf, 'Position', [382 94 756 883])

    %%
     figure;
    
    % Misfit
    subplot(1,2,1)
%     plot(misfit,'.-');
    plot(misfit, '.-', 'Color', Colors(1,:), 'MarkerSize', 25,...
            'LineWidth', 2);
    hold on 
    xlims = xlim;
    plot(xlims, [1, 1], '--k', 'LineWidth', 0.8); 
    xlabel('Iteration Number');
    ylabel('RMS Misfit');
    
    % Model roughness
    subplot(1,2,2); 
    plot(roughness,'.-',  'Color', Colors(2,:), 'MarkerSize', 25,...
            'LineWidth', 2);
    xlabel('Iteration Number');
    ylabel('Roughness');
    set(gcf, 'Position', [31 548 1577 429])

    %%
        figure;
    
    % Misfit
    subplot(2,1,1)
%     plot(misfit,'.-');
    plot(misfit, '.-', 'Color', Colors(1,:), 'MarkerSize', 25,...
            'LineWidth', 2);
    hold on 
    xlims = xlim;
    plot(xlims, [1, 1], '--k', 'LineWidth', 0.8); 
%     xlabel('Iteration Number');
    ylabel('RMS Misfit');
    
    % Model roughness
    subplot(2,1,2); 
    plot(roughness,'.-',  'Color', Colors(2,:), 'MarkerSize', 25,...
            'LineWidth', 2);
    xlabel('Iteration Number');
    ylabel('Roughness');
    set(gcf, 'Position', [325 387 820 522])

 
    %%

    % New March 6, 2007: read in logfile and plot that up....
    lfile= 'LogFile.logfile';
    if ~exist(lfile,'file')
        return
    end
    fid = fopen(lfile,'r');
    if fid<0 
        return
    end

    startingRMS = []; 
    misfit = [];
    mu = [];
    iter = 1;

    while 1
        line=fgets(fid);
        if line==-1
            break
        end

        % what to read starting RMS to plot it 
        if strfind(line,'STARTING R.M.S.') 
            if isempty(startingRMS)
                startingRMS = sscanf(line,' STARTING R.M.S. = %g');
            end
        end
       


        if strfind(line,'ITERATION');
            % first save last loop
            % Save previous iteration's data: Before moving to new 
            % iteration, stores accumulated
            stOCC(iter).misfit = misfit;
            stOCC(iter).mu = mu;
             
            iter = sscanf(line,' ** ITERATION      %i   **');
            misfit = []; % reset
            mu = [];
        end
        if strfind(line,'TOFMU'); 
           temp = sscanf(line,' TOFMU: MISFIT =   %g  AMU =   %g');
           misfit = [misfit, temp(1)];
           mu = [mu, temp(2)];
        end    

        % the funcion use to plot one iteration less, I dont know why but I
        % add the last part to be able to plot all the iterarions. 
        stOCC(iter).misfit = misfit;
        stOCC(iter).mu = mu;

%         fclose(fid);
    end
    figure;
    hold on;
    legendLabels = {};
    for i=1:length(stOCC)
        [ ~, isort] = sort(stOCC(i).mu);
        loglog(stOCC(i).mu(isort),stOCC(i).misfit(isort),'.-','Color', Colors(mod(i-1,8)+1,:), 'MarkerSize', 25,...
            'LineWidth', 2);
        legendLabels{end+1} = sprintf('Iter %d', i);
        hold all;
        
    end

    set(gca, 'XScale', 'log', 'YScale', 'log');

    xlims = xlim;
    plot(xlims, [1, 1], '--k', 'LineWidth', 0.8); 
    plot(xlims, [startingRMS, startingRMS], '--k', 'LineWidth', 0.8);  
    xlabel('Mu','FontSize',20); 
    ylabel('Misfit','FontSize',20); ylim([0.5*1, startingRMS + 1]);
    set(gcf, 'Position', [382 421 572 555])
    legend(num2str([1:length(stOCC)]'))
%     title('Misfit vs Lagrange multiplier for Occam2DMT iterations');
    
    
    
return    

%--------------------------------------------------------------------------    
function [stIter, nParams] = readITER( sFile )
%--------------------------------------------------------------------------
% readITER - read & parse an Occam2D iteration file.
%
% v1.0, July 2001 by: Kerry Key IGPP/SIO/UCSD
% v2.0, Nov 2006 by David Myer - rewritten to support new OCCAMITER_FLEX
% format files which have new entries for diagonal penalties, and roughness
% modification.  And which no longer require entries to be in a particular
% order.
%
% Parameters:
%   sFile   - path+name of iteration file to open.
% Returns:
%   stIter  - structure with members for each of the header items.  See code
%           for a list of possible members.  Structure will only have members
%           for the items that exist in the iteration file.  So not all
%           members will be present every time.
%   nParams - parameter values
%--------------------------------------------------------------------------

    % Open the iteration file
    fid = fopen( sFile, 'r' );
    
    % Default a value or two that should always exist.
    stIter.nMisfit      = 1000.0;
    stIter.nRoughness   = 0.0;
    
    % The header of the file consists of a bunch of "code: value" pairs
    % terminated by a pair that tells how many parameters there are (and is
    % immediately followed by the parameter list).
    % Read & process the pairs.
    while ~ feof(fid)
        % Get the current line & break up the code / value pair
        sLine = fgets( fid );
        [sCode, sValue] = strtok( sLine, ':' );
        sCode = lower(strtrim(sCode));
        sValue(1) = [];     % remove the leading token
        
        % If there is a user comment in the value, eliminate it.
        sValue = strtrim( strtok(sValue, '!%') );
        
        % Which code do we have?
        switch (sCode)
        case {'format'}
            stIter.sFormat = sValue;
            
        case {'description'}
            stIter.sDesc = sValue;
            
        case {'model file'}
            stIter.sModelFile = sValue;
            
        case {'data file'}
            stIter.sDataFile = sValue;
            
        case {'date/time'}
            stIter.sDateTime = sValue;
            
        case {'max iter', 'iterations to run'}
            stIter.nIterToRun = str2double( sValue );
            
        case {'req tol', 'target misfit'}
            stIter.nTargetMisfit = str2double( sValue );
            
        case {'iruf', 'roughness type'}
            stIter.nRoughnessType = str2double( sValue );
            stIter.bDiagPenalties = (stIter.nRoughnessType < 0);
            stIter.nRoughnessType = abs( stIter.nRoughnessType );
            
        case {'diagonal penalties'}
            stIter.bDiagPenalties = (str2double( sValue ) ~= 0);
            if isfield( stIter, 'nRoughnessType' )
                stIter.nRoughnessType = abs( stIter.nRoughnessType );
            end
            
        case {'debug level'}
            stIter.DebugLevel = str2double( sValue );
            
        case {'iteration'}
            stIter.nIteration = str2double( sValue );
            
        case {'pmu', 'lagrange value'}
            stIter.nLagrange = str2double( sValue );
            
        case {'rlast', 'roughness value'}
            stIter.nRoughness = str2double( sValue );
            
        case {'tlast', 'misfit value'}
            stIter.nMisfit = str2double( sValue );
            
        case {'ifftol', 'misfit reached'}
            stIter.bReachedMisfit = (str2double( sValue ) ~= 0);
            
        case {'modify roughness'}
            stIter.sModifyRoughness = sValue;
            
        case {'no. parms', 'param count'}
            stIter.nParams = str2double( sValue );
            break;	% The next thing in the file is the data param list!
            
            otherwise % do nothing
                
%         case default
%             disp( 'Error reading startup/iteration file!' );
%             error( ['Unknown or unsupported code: ' sCode] );
            
        end
        
    end
    if feof(fid) 
        error( ['Error: iteration file ' sFile ' terminated early!'] );
    end
    
    % Read the parameters
    nParams = fscanf( fid, '%f', stIter.nParams );
    
    % Close up & return
    fclose(fid);

    return
    