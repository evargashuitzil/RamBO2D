function [rms_all, roughness_all, figConf, randinds_iteration_nums, randinds_models_info]...
    = plot_ensemble_profiles(file_samples,blocky_model, occ_model,...
    sample_mean,y_positions, rms_threshold, num_random_models,method)
%--------------------------------------------------------------------------
%              plot_ensemble_profiles.m
%
% About:       Combined version of plotRamBO_profiles.m and plotRTO_profiles.m.
%              Extracts 1D resistivity profiles from many iteration files
%              (RamBO or RTO samples) and plots them together.
%              Supports multiple y-positions.
%
% Inputs:
%   file_samples      - file pattern (default 'SAMPLE*.iter')
%   blocky_model      - blocky-Occam .iter file
%   occ_model         - smooth Occam .iter file
%   sample_mean       - mean model .iter file (from PlotRamBO_standard_deviation_2D)
%   y_positions       - y position(s) in km for the profiles (default 0)
%   rms_threshold     - keep samples with RMS < threshold ([] = keep all)
%   num_random_models - how many random samples to plot ([] = all that pass)
%   method            - 'RamBO' (default) or 'RTO'
%                         'RamBO' -> FETTUCCINE plot: samples drawn as blocky
%                                    staircases, mean + blocky model on top
%                         'RTO'   -> SPAGHETTI plot: samples drawn as smooth
%                                    lines through the layer midpoints,
%                                    mean + Occam model on top
%
% Outputs:
%   rms_all, roughness_all   - RMS / roughness of the samples that passed
%   figConf                  - figure handles (.plotRamBO, .plotOccamModels)
%   randinds_iteration_nums  - SAMPLE numbers that were plotted (use these
%                              to pick the matching .resp files)
%   randinds_models_info     - struct with indices, rms, roughness, files...
%
% Example:
%   [rms_all, rough_all, figConf, ids, info] = plot_ensemble_profiles( ...
%       'SAMPLE*.iter', 'blocky.iter', 'occam.iter', ...
%       'RamBO_mean_resistivity.iter', 10, 2.5, 100, 'RTO');
%--------------------------------------------------------------------------

%% Input arguments. 

if nargin < 1 || isempty(file_samples),  file_samples  = 'SAMPLE*.iter'; end
if nargin < 2, blocky_model = []; end
if nargin < 3, occ_model    = []; end
if nargin < 4, sample_mean  = []; end
if nargin < 5 || isempty(y_positions),   y_positions   = 0;  end
if nargin < 6 || isempty(rms_threshold), rms_threshold = Inf; end
if nargin < 7, num_random_models = []; end
if nargin < 8 || isempty(method),        method = 'RamBO'; end

method = upper(method);
if ~ismember(method, {'RAMBO', 'RTO'})
    error('method must be ''RamBO'' or ''RTO''');
end

%% Nice colors

Colors = brewermap(8, 'dark2');
occam_model_color = Colors(5,:); 


 
% Colors for the ensemble
if strcmp(method, 'RAMBO')        % fettuccine plot
    sample_color = Colors(3,:);   % purple!
    sample_alpha = 0.1;
elseif strcmp(method, 'RTO')      % spaghetti plot
    sample_color = Colors(8,:) + (1 - Colors(8,:)) * 0.6;
    sample_alpha = 0.2;           % gray!
end


%% Find all the samples and sort files by SAMPLE number

% 1)  get all iteration files
files = dir(file_samples);
if isempty(files)
    error('No files found matching pattern: %s', file_samples);
end

% sort files by iteration number 
% sample1.iter sample2.iter ... sample#XX.iter 

nfiles         = numel(files);
file_list = {};
iteration_nums = [];
for i = 1:length(files)
    file_list{i} = fullfile(files(i).folder, files(i).name);
    [~, fname, ~] = fileparts(files(i).name);
    % iteration number from filename? 
    if strncmpi(fname, 'SAMPLE', 6)
        num_str = fname(7:end);
        iteration_nums(i) = str2double(num_str);
    else
        iteration_nums(i) = i;
    end
end

[~, sort_idx] = sort(iteration_nums);
file_list = file_list(sort_idx);
iteration_nums = iteration_nums(sort_idx);

fprintf('Found %d iteration files\n', length(file_list));

%% Initialize storage for multiple positions

num_positions = length(y_positions); 
all_resistivities = cell(num_positions, 1);
all_depths = cell(num_positions, 1);
rms_values = nan(1,nfiles);
roughness_values = nan(1,nfiles);

for pos = 1:num_positions
    all_resistivities{pos} = cell(1, nfiles);
    all_depths{pos} = cell(1, nfiles);
end

%% Read every sample 

fprintf('Processing files...\n');

% this big loop will go over all the files, 100 , 500 etc, 
for f = 1:length(file_list)
    try
               
        %--------------------------------------------------------------------------
        % READ ITERATION FILE: I am using the old readITER but change name.
        %--------------------------------------------------------------------------
        
        [stIter, nParamValues] = read_ITER(file_list{f});
        
        % get the file path
        [sIterPath, ~, ~] = fileparts(file_list{f});

        %--------------------------------------------------------------------------
        % READ MODEL FILE:
        % read the model, again is the old O.G functions but I change names
        % to avoid problems with the paths
        %--------------------------------------------------------------------------

        [~,~,~,~,mshfile,~,~,~,bndofs,nlayer,irz,nrcol,columns,~,~,~,~,~,~] = ...
            read_MODEL(fullfile(sIterPath, stIter.sModelFile));
        
        %--------------------------------------------------------------------------
        % READ MESH FILE:
        %--------------------------------------------------------------------------

        [~,~,~,nodey,nodez,~,~,~,~,~,meshy,meshz,~,~,mshres] = ...
            read_MESH(fullfile(sIterPath, mshfile));

        %--------------------------------------------------------------------------
        % MAKE FE MESH ELEMENTS:
        %--------------------------------------------------------------------------
        % mesh coordinates
        sumy = cumsum([0; meshy]);
        sumz = cumsum([0; meshz]);

        % ADJUST SUMY WITH BINDING OFFSET
        % BNDOFS is the right terminating edge of the left-most reg. brick
        temp = bndofs - sumy(columns(1,1)+1);

        sumy = (sumy + temp) / 1000;
        sumz = sumz / 1000;

        % NOTE: this part of the code are almost the same as plotOccam2D.m 
        % but here I am not making the FE mesh for the forward model. 
        % my focus is just plot resistivy-depth profiles. 

        %--------------------------------------------------------------------------
        % MAKE REGULARIZATION GRID
        %--------------------------------------------------------------------------
        [REGY, REGZ, freebrick, ~, ~] = assemble_REG(nlayer, nrcol, columns, irz, mshres, sumy, sumz);
        
        % Make a REGRHO array with either REG BRICK conductivity
        % or else a nan if seawater or air.
        REGRHO = nan*ones(size(REGY(1,:)));
        REGRHO(freebrick) = nParamValues(1:min(length(freebrick), length(nParamValues)));

        % This loop is almos the same as the loop you can find in
        % Extract2DMTProfile.m 
        % num_positions lenght of y position the user will input

        %% this loops is becaise you have multiple y-positions along your profile
        % and you want to plot all the positions at the same time. 
        for pos = 1:num_positions
            y_position = y_positions(pos);
            % find regy that bounds y(i)
            ii = find(REGY(1,:) <= y_position & REGY(2,:) > y_position);

            % ensures we only proceed if we found some matching cells
            if ~isempty(ii)
            % This part is similar to the jj = semilogx in the original
            % function. 
                resistivities = REGRHO(ii);                 % vector of the log10 resistivity (all the cells)
                depths = [REGZ(1,ii); REGZ(2,ii)];          % top and bottom depth of each cell. VERY IMPORTANT
            
            % Then just store the values
                all_resistivities{pos}{f} = resistivities;
                all_depths{pos}{f} = depths;

            end % end of if 

        end % end of the for loop

        % save the RMS and roughness values of all the files (f) 
        
        rms_values(f) = stIter.nMisfit;
        roughness_values(f) = stIter.nRoughness;

        if mod(f, 10) == 0
            fprintf('Processed %d/%d files\n', f, length(file_list));
        end

    catch ME
        fprintf('Error processing file %s: %s\n', file_list{f}, ME.message);
        continue;
    end
end
% end of for loop that prorcess al the files!
%%  
% We are done processing all the samples and we stores all the
% resistivities and depths of each file, the RMS and roughness. 
% Next step is: 
% 1. Filter your samples using a RMS threshold, so maybe you compute 500
% samples but you are just interested in the samples that have "good RMS"
% (e.g RMS < 3.0)

%%  Filter by RMS threshold
indx = find(~isnan(rms_values) & rms_values < rms_threshold);

for pos = 1:num_positions
    all_resistivities{pos} = all_resistivities{pos}(indx);
    all_depths{pos} = all_depths{pos}(indx);
end

% apply the filter

rms_values = rms_values(indx);
roughness_values = roughness_values(indx);
iteration_nums_filtered = iteration_nums(indx);
file_list_filtered = file_list(indx);

% how many samples are left after the filter?
fprintf('Filtered to %d/%d models with RMS < %.1f\n', length(indx), length(file_list), rms_threshold);

%%
% Second step is, you migth want to plot just some models of the samples
% you filter. Example: you compute 500 samples, filter RMS < 3.0 and you
% have 450 samples but you just want  to visualized 100 samples of those 450
% samples. 

%% Lets take #X number of random indices for plotting
% NOTE: randi can include repetitions and I had some problems with that
% when plotting a lot of things, so use randperm. 

nkept = numel(indx);
if isempty(num_random_models) || num_random_models >= nkept
    if ~isempty(num_random_models) && num_random_models > nkept
        warning('Only %d models available after filtering, but %d requested.', nkept, num_random_models);
    end
    randinds = 1:nkept;
else
    randinds = sort(randperm(nkept, num_random_models));
end


% from the files you already filter and pick the random indices, you will
% select the randids and save it in a strct, so you can use those models to
% pick their responses in the second part. 
% VERY IMPORTANT: IF YOU HAVE EX. SAMPLE 352 YOU WANT THE RESPONSE OF THAT
% SAMPLE NUMBER THAT IS WHY I SAVE THE INDICES!

randinds_models_info = struct();
randinds_models_info.method             = method;
randinds_models_info.indices            = randinds;          
randinds_models_info.rms                = rms_values(randinds);
randinds_models_info.roughness          = roughness_values(randinds);
randinds_models_info.iteration_numbers  = iteration_nums_filtered(randinds);
randinds_models_info.file_names         = file_list_filtered(randinds);
randinds_models_info.num_models         = length(randinds);

% this is the output, the interarion numbers that will be use to pick the
% corresponding responses. THIS ARE SAMPLE NUMBERS THAT WE PICK RANDMONLY
% ABOVE 
randinds_iteration_nums = iteration_nums_filtered(randinds); 


%% ALMOST THERE...
% Next we need to plot all the random models that you have! 
% Create a figure for EACH y position  for RamBO or Randomized smooth Occam
% I found this a tricky part, because now we are gonna plot models that we
% stract a some y-position but also the random samples we pick. 
% See code from Kerry from Occam2DMT

%% Create a figure for EACH y position
figConf.plotRamBO = cell(num_positions,1);
figConf.plotOccamModels = cell(num_positions,1);

% for the "y-position"  the user want to plot
for pos = 1:num_positions
    figure;
    hold on;
    hSamples = [];   % keep the sample lines to send them behind the models

    % for the "random models" the user want to plot
    for f_idx = randinds

        resistivity = all_resistivities{pos}{f_idx};
        depths = all_depths{pos}{f_idx};

        % check if you have data in the cell array
        if ~isempty(resistivity)

            % extract top and bottoms
            ztops = depths(1,:);
            zbots = depths(2,:);
            rho = resistivity;

            % sort the layers by top depth
            [ztops , is] = sort(ztops);
            zbots = zbots(is);
            rho = rho(is);

            if strcmpi(method, 'RamBO')
                % ---- FETTUCCINE: staircase ----
                if numel(zbots) > 1
                    zbots(1:end-1) = ztops(2:end);
                end

                depth_vec = zeros(1, 2*numel(rho));
                rho_vec   = zeros(1, 2*numel(rho));

                idx = 1; % for walk over each k
                for k = 1:numel(rho)
                    depth_vec(idx)   = ztops(k); % layer k..
                    depth_vec(idx+1) = zbots(k);
                    rho_vec(idx)     = rho(k);
                    rho_vec(idx+1)   = rho(k);
                    idx = idx + 2; % 2 pts per layer
                end

                hSample = plot(rho_vec, depth_vec, 'Color', sample_color,...
                         'LineWidth', 0.5, 'LineStyle', '-');
                hSample.Color(4) = sample_alpha;

            elseif strcmpi(method, 'RTO')
                % ---- SPAGHETTI: midpoint of each layer ----
                zmid = (ztops + zbots) / 2;

                hSample = plot(rho, zmid, 'Color', sample_color,...
                         'LineWidth', 0.5, 'LineStyle', '-');
                hSample.Color(4) = sample_alpha;
            end

            hSamples = [hSamples, hSample];

        end % end if

    end % end of the for loop (f_idx)

    % Mean model + inversion model on top
    hold on
    if strcmpi(method, 'RamBO')
        plot_resistivity_model(sample_mean,y_positions(pos),Colors(7,:), 3, '-'); % mean model
        plot_resistivity_model(blocky_model, y_positions(pos), Colors(4,:), 3, '-'); % blocky model
    elseif strcmpi(method, 'RTO')
        plot_Occam_model(sample_mean,y_positions(pos),Colors(7,:), 3, '-'); % mean model
        plot_Occam_model(occ_model, y_positions(pos), occam_model_color, 3, '-'); % occam model
    end

    % send the samples behind the mean and the inversion model
    set(gca, 'SortMethod', 'childorder');
    if ~isempty(hSamples)
        uistack(hSamples, 'bottom');
    end
    hold off

    figConf.plotRamBO{pos} = gcf;


    % Plot blocky + smooth Occam
    figure;
    hold on;
    plot_resistivity_model(blocky_model, y_positions(pos), Colors(4,:), 3, '-');
    plot_Occam_model(occ_model, y_positions(pos), occam_model_color, 3, '-');
    hold off
    figConf.plotOccamModels{pos} = gcf;

end % pos loop

% outputs
rms_all = rms_values;
roughness_all = roughness_values;

figConf.y_positions = y_positions;
figConf.Colors = Colors;

end
