function[fidmsh,mshdesc,idx,nodey,nodez,nres,nfre,nexec,...
         fixres,freqs,meshy,meshz,nrc,nrl,mshres]...
          = read_MESH(mshfile)
    
    fidmsh = fopen(mshfile,'rt');
    mshdesc = fgets(fidmsh);
    idx = fscanf(fidmsh,'%i',1);
    nodey = fscanf(fidmsh,'%i',1);
    nodez = fscanf(fidmsh,'%i',1);
    nres = fscanf(fidmsh,'%i',1);
    nfre = fscanf(fidmsh,'%i',1);
    nexec = fscanf(fidmsh,'%i',1);
    
    if nres>0 && nres<=35
        fixres = fscanf(fidmsh,'%f',nres);
    else
        fixres = nan;
    end
    
    if nfre>0
        freqs = fscanf(fidmsh,'%f',nfre);
    else
        freqs = nan;
    end
    
    meshy = fscanf(fidmsh,'%f',nodey-1);
    meshz = fscanf(fidmsh,'%f',nodez-1);
    nrc = fscanf(fidmsh,'%i',1);
    
    if nrc>0
        nrl = fscanf(fidmsh,'%i',nrc);
    else
        nrl = nan;
    end
    
    [mshres, count] = fscanf(fidmsh,'%1s',[nodey-1 4*(nodez-1)]);
    mshres = mshres';
    
    fclose(fidmsh);
end
