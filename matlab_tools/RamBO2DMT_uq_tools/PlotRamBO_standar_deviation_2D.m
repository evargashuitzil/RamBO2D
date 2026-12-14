function [std_resistivity, mean_resistivity, num_samples] = PlotRamBO_standar_deviation_2D(file_pattern, output_file,rms_threshold,mean_output_file)
%--------------------------------------------------------------------------
% PlotRamBO_standar_deviation_2D.m
%
% Read all SAMPLE*.iter files from RamBO, calculate std of resistivity
% values, and write a new iter file with the std values
%
% Inputs:
%   file_pattern - e.g., 'SAMPLE*.iter' 
%   output_file  - e.g., 'std_model.iter'
%
% Outputs:
%   std_resistivity  - standard deviation values
%   mean_resistivity - mean resistivity values
%   num_samples      - number of samples used
%--------------------------------------------------------------------------
set(groot, 'DefaultFigureColor', 'w');          %  default figure background white
set(groot, 'DefaultAxesFontSize', 20);          %  axes font size
set(groot, 'DefaultTextFontSize', 20);          %  text font size
set(groot, 'DefaultAxesFontName', 'Arial');     %  axes font
set(groot, 'DefaultTextFontName', 'Arial');     %  text font
set(groot, 'DefaultLegendBox', 'off');          %  turn off legend box
set(groot, 'DefaultAxesXGrid', 'off');          %  x-grid off
set(groot, 'DefaultAxesYGrid', 'off');          %  y-grid off


if nargin < 1, file_pattern = 'SAMPLE*.iter'; end
if nargin < 2, output_file  = 'std_model.iter'; end
if nargin < 3, rms_threshold = []; end 
if nargin < 4 || isempty(mean_output_file), mean_output_file = 'RamBO_mean_resistivity.iter'; end

%% Get all iter files
files = dir(file_pattern);
if isempty(files)
    error('No files found matching pattern: %s', file_pattern);
end

fprintf('Found %d sample files\n', length(files));

% Read all parameter values
all_params = [];
all_rms = []; 

for i = 1:length(files)
    filename = fullfile(files(i).folder, files(i).name);
    fprintf('Reading %s...\n', files(i).name);
    
    % Read iteration file, we have this function
    [stIter, nParamValues] = read_ITER(filename);

    % Store as row
    all_params = [all_params; nParamValues(:)'];
    all_rms = [all_rms; stIter.nMisfit];
    
   
    if i == 1
        template = stIter; % save all the Iter strcture to copy in the new file 
        file_path = files(i).folder;
    end


    
end


if ~isempty(rms_threshold)
    good_idx = all_rms < rms_threshold;
    all_params = all_params(good_idx, :);
    fprintf('Filtered: %d/%d models with RMS < %.2f\n', ...
        sum(good_idx), length(all_rms), rms_threshold);
else
  fprintf('No RMS filtering applied\n');
end 

fprintf('Loaded %d samples with %d parameters each\n', size(all_params, 1), size(all_params, 2));

%% Calculate statistics
% std across rows, and this is because when using read_ITER , the
% resistivity  will be in 1 column 

std_resistivity = std(all_params, 0, 1);    % std across samples, when using 0 sample standard deviation (divides by N-1)
mean_resistivity = mean(all_params, 1);     % mean across samples
num_samples = size(all_params, 1);


fprintf('================ \n');
fprintf('  Samples used: %d\n', num_samples);
fprintf('  Std range: %.2e to %.2e ohm-m\n', min(std_resistivity), max(std_resistivity));
fprintf('  Mean std: %.2e ohm-m\n', mean(std_resistivity));
fprintf('================ \n');



fprintf('Matrix dimensions: %d samples × %d parameters\n', size(all_params, 1), size(all_params, 2));
fprintf('Std output size: %d values\n', length(std_resistivity));
assert(length(std_resistivity) == size(all_params, 2), 'Std dimension mismatch!');

%% Prepare structure for writing
InvConfig = struct();
InvConfig.descr = sprintf('Std from %d RamBO samples', num_samples);
InvConfig.modfil = template.sModelFile;
InvConfig.datfil = template.sDataFile;
InvConfig.maxitr = 0;
InvConfig.tolreq = 0.0;
InvConfig.iruf = 1;
InvConfig.nite = 999;  % 999 so we know is the std 
InvConfig.pmu = 0.0;
InvConfig.rlast = 0.0;
InvConfig.tobt = mean(std_resistivity);
InvConfig.ifftol = 0;
InvConfig.idebug = 0;
InvConfig.nParams = length(std_resistivity);
InvConfig.pm = std_resistivity(:);  % THE STD VALUES

%% Write iter file

output_path = fullfile(file_path, output_file);
write_startup_file(output_path, InvConfig); %use my old function to write the iter file 

fprintf('\nDone! Std values saved to: %s\n', output_path);



%% for the mean resistivity 
%% Prepare structure for MEAN model
InvConfig_mean = struct();
InvConfig_mean.descr = sprintf('Mean from %d RamBO samples', num_samples);
InvConfig_mean.modfil = template.sModelFile;
InvConfig_mean.datfil = template.sDataFile;
InvConfig_mean.maxitr = 0;
InvConfig_mean.tolreq = 0.0;
InvConfig_mean.iruf = 1;
InvConfig_mean.nite = 998;   % so you know this is the mean
InvConfig_mean.pmu = 0.0;
InvConfig_mean.rlast = 0.0;
InvConfig_mean.tobt = 0.0;
InvConfig_mean.ifftol = 0;
InvConfig_mean.idebug = 0;
InvConfig_mean.nParams = length(mean_resistivity);
InvConfig_mean.pm = mean_resistivity(:);   % THE MEAN VALUES

% mean_output_file = 'mean_model.iter';

mean_output_path = fullfile(file_path, mean_output_file);
write_startup_file(mean_output_path, InvConfig_mean);

fprintf('\nDone! Mean values saved to: %s\n', mean_output_path);

end


% NOTE:
%   Each model vector returned by read_ITER is stored as a ROW in all_params.
%   This means all_params has size:
%       [nModels   ×   nParameters]  if models are row vectors
%       or
%       [nParameters × nModels]      if models are column vectors
%
%   read_ITER returns the parameters as a *row vector*, so we stack rows:
%       all_params = [all_params; nParamValues];
%
%   If someone modifies read_ITER to output a *column vector*, then the
%   stacking must change to:
%       all_params = [all_params, nParamValues];
%
%   Also update calls to mean(), std(), etc. accordingly:
%       Row-wise models → use std(all_params, 0, 1)   % across models
%       Column-wise models → use std(all_params, 0, 2)
