function write_startup_file(filename, InvConfig)


% I am going to use it to updte the iteration file with the model I am
% getting from SB
% !-----------------------------------------------------------------------
% subroutine itrout (itform,descr,modfil,datfil,maxitr,tolreq, &
%      &    iruf,nit,pmu,rlast,tobt,ifftol,iof2,cRoot)      
% !-----------------------------------------------------------------------

% INPUTS:
%   filename  - path to the output iteration file
%   InvConfig - structure containing configuration parameters
%   data      - structure containing model and data information
%
% Required fields in InvConfig:
% Check the read_iter_file
%   .itformat        - Format of iteration files
%   .descr           - Description line
%   .modfil          - Model file name
%   .datfil          - Data file name
%   .maxitr          - Maximum iterations to run
%   .tolreq          - Desired misfit
%   .iruf            - Roughness type
%   .nite            - Current iteration number
%   .pmu             - Current Lagrange multiplier
%   .rlast           - Last RMS measure of roughness
%   .tobt            - Current misfit
%   .ifftol          - Convergence info
%   .gbAddDiags      - Add diagonal penalties flag
%   .stepCut         - Stepsize cut count
%   .idebug          - Debug level
%   .gbModelLimited  - Model limits flag
%   .gnModelMin      - Model minimum value
%   .gnModelMax      - Model maximum value
%   .gbModelStepped  - Model steps flag
%   .gnModelSteps    - Model step size
%   .nParams         - Number of parameters
%   .pm              - Model parameters
%
% Required fields in data:
%   .nd              - Number of data points
%   .dp              - Data parameters
%   .d               - Observed data
%   .dm              - Computed response
%   .sd              - Standard deviation
%   .cnDataParams    - Number of data parameter columns
%%

    fid = fopen(filename, 'w');

    % Get current date and time
    currentTime = datestr(now);
    
    % Write header - exactly like Fortran format
    fprintf(fid, 'Format:             OCCAMITER_FLEX\n');
    fprintf(fid, 'Description:        %s\n', InvConfig.descr);
    fprintf(fid, 'Model File:         %s\n', InvConfig.modfil);
    fprintf(fid, 'Data File:          %s\n', InvConfig.datfil);
    fprintf(fid, 'Date/Time:          %s\n', currentTime);
    fprintf(fid, 'Iterations to run:  %3d\n', InvConfig.maxitr);
    fprintf(fid, 'Target Misfit:      %6.3f\n', InvConfig.tolreq);
    fprintf(fid, 'Roughness Type:     %3d\n', abs(InvConfig.iruf));
    
    if isfield(InvConfig, 'gbAddDiags') && InvConfig.gbAddDiags
        fprintf(fid, 'Diagonal Penalties: %3d\n', 1);
    else
        fprintf(fid, 'Diagonal Penalties: %3d\n', 0);
    end
    
    if isfield(InvConfig, 'nFracTimes')
        fprintf(fid, 'Stepsize Cut Count: %3d\n', InvConfig.nFracTimes);
    else
        fprintf(fid, 'Stepsize Cut Count: %3d\n', 8); % Default value
    end
    
    if isfield(InvConfig, 'gbModelLimited') && InvConfig.gbModelLimited
        fprintf(fid, 'Model Limits:       %8.6f,%8.6f\n', InvConfig.gnModelMin, InvConfig.gnModelMax);
    else
        fprintf(fid, '!Model Limits:        min,max\n');
    end
    
    if isfield(InvConfig, 'gbModelStepped') && InvConfig.gbModelStepped
        fprintf(fid, 'Model Value Steps:  %8.6f\n', InvConfig.gnModelSteps);
    else
        fprintf(fid, '!Model Value Steps:   stepsize (e.g. 0.2 or 0.1)\n');
    end
    
    fprintf(fid, 'Debug Level:        %3d\n', InvConfig.idebug);
    fprintf(fid, 'Iteration:          %3d\n', InvConfig.nite);
    fprintf(fid, 'Lagrange Value:     %15.7g\n', InvConfig.pmu);
    fprintf(fid, 'Roughness Value:    %15.7g\n', InvConfig.rlast);
    fprintf(fid, 'Misfit Value:       %15.7g\n', InvConfig.tobt);
    fprintf(fid, 'Misfit Reached:     %3d\n', InvConfig.ifftol);
    
    % Write parameter count and model parameters
    fprintf(fid, 'Param Count:        %4d\n', InvConfig.nParams);
    
    % Write model parameters in groups of 4 per line
    for i = 1:4:InvConfig.nParams
        endIdx = min(i+3, InvConfig.nParams);
        for j = i:endIdx
            fprintf(fid, '  %15.7g', InvConfig.pm(j));
        end
        fprintf(fid, '\n');
    end
    
    fclose(fid);
    fprintf('Wrote iteration file: %s\n', filename);
    
end