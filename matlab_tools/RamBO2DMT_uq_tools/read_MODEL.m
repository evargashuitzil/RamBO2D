function [fidmod,modfrm,modnam,moddes,mshfile,mshtyp,stcfile,...
         prjfile,bndofs,nlayer,irz,nrcol,columns,nexep,l1,...
         c1,l2,c2,pen]= read_MODEL(modfile)
    
    fidmod = fopen(modfile,'r');
    cline = fgets(fidmod);
    modfrm = sscanf(cline,'FORMAT:           %80c');
    cline = fgets(fidmod);
    modnam = sscanf(cline,'MODEL NAME:       %80c');
    cline = fgets(fidmod);
    moddes = sscanf(cline,'DESCRIPTION:      %80c');
    cline = fgets(fidmod);
    mshfile = sscanf(cline,'MESH FILE:        %s');
    cline = fgets(fidmod);
    mshtyp = sscanf(cline,'MESH TYPE:        %s');
    cline = fgets(fidmod);
    stcfile = sscanf(cline,'STATICS FILE:     %s');
    cline = fgets(fidmod);
    prjfile = sscanf(cline,'PREJUDICE FILE:   %s');
    cline = fgets(fidmod);
    bndofs = sscanf(cline,'BINDING OFFSET:   %f');
    cline = fgets(fidmod);
    nlayer = sscanf(cline,'NUM LAYERS:       %f');
    
    for i = 1:nlayer
        irz(i) = fscanf(fidmod,'%i',1);
        nrcol(i) = fscanf(fidmod,'%i',1);
        if i==1
            columns = nan*ones(nlayer,nrcol(1));
        end
        columns(i,1:nrcol(i)) = (fscanf(fidmod,'%i',nrcol(i)))';
    end
    
    cline = fgets(fidmod);
    cline = fgets(fidmod);
    nexep = sscanf(cline,'%*18c%i');
    
    if nexep > 0
        for i = 1:nexep
            l1(i) = fscanf(fidmod,'%i',1);
            c1(i) = fscanf(fidmod,'%i',1);
            l2(i) = fscanf(fidmod,'%i',1);
            c2(i) = fscanf(fidmod,'%i',1);
            pen(i) = fscanf(fidmod,'%f',1);
        end
    elseif nexep < 0
        nexep = -nexep;
        for i = 1:nexep
            l1(i) = NaN;
            l2(i) = NaN;
            c1(i) = fscanf(fidmod, '%i', 1);
            c2(i) = fscanf(fidmod, '%i', 1);
            pen(i) = fscanf(fidmod, '%f', 1);
        end
    else
        l1 = nan; l2 = nan; c1 = nan; c2 = nan; pen = nan;
    end
    
    fclose(fidmod);
end