function [stIter, nParams] = read_ITER(sFile)
    fid = fopen(sFile, 'r');
    stIter.nMisfit = 1000.0;
    stIter.nRoughness = 0.0;
    
    while ~feof(fid)
        sLine = fgets(fid);
        [sCode, sValue] = strtok(sLine, ':');
        sCode = lower(strtrim(sCode));
        sValue(1) = [];
        sValue = strtrim(strtok(sValue, '!%'));
        
        switch (sCode)
            case {'model file'}
                stIter.sModelFile = sValue;
            case {'data file'}
                stIter.sDataFile = sValue;
            case {'iteration'}
                stIter.nIteration = str2double(sValue);
            case {'rlast', 'roughness value'}
                stIter.nRoughness = str2double(sValue);
            case {'tlast', 'misfit value'}
                stIter.nMisfit = str2double(sValue);
            case {'no. parms', 'param count'}
                stIter.nParams = str2double(sValue);
                break;
        end
    end
    
    nParams = fscanf(fid, '%f', stIter.nParams);
    fclose(fid);
end