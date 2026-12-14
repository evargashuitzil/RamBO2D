function [REGY, REGZ, freebrick, seabrick, fixedbrick] = ...
          assemble_REG(nlayer,nrcol,columns,irz,mshres,sumy,sumz)
    
    REGY = [];
    for i = 1:nlayer
        sumcols = [1; cumsum(columns(i,1:nrcol(i)))'+1]';
        regy = sumy(sumcols);
        E1 = repmat([1 2 2 1]',1,nrcol(i));
        E2 = repmat(1:nrcol(i),4,1);
        Y = E1+E2-1;
        REGY=[REGY regy(Y)];
    end
    
    regz=sumz([1 cumsum(irz)+1]);
    Z = repmat([1 1 2 2]',1,nlayer)+repmat(0:nlayer-1,4,1);
    Z2 = [];
    for i = 1:nlayer
        Z2 =[Z2 repmat(Z(:,i),1,nrcol(i))];
    end
    REGZ=regz(Z2);
    
    seabrick = [];
    fixedbrick = [];
    inz1 = 1;
    ibrknum = 0;
    freecnt = 1;
    fixcnt = 1;
    seacnt = 1;
    
    for i = 1:nlayer
        inz2 = inz1 + irz(i) - 1;
        iny1 = 1;
        
        for j = 1:nrcol(i)
            ibrknum = ibrknum+1;
            iny2 = iny1 + abs(columns(i,j)) - 1;
            isfree = 0;
            issea = 0;
            isfix = 0;
            
            for ii = inz1:inz2
                for jj = iny1:iny2
                    if mshres(4*(ii-1)+3,jj) =='?'
                        isfree = 1;
                        break;
                    elseif mshres(4*(ii-1)+3,jj) =='Z'
                        issea = 1;
                    elseif mshres(4*(ii-1)+3,jj) ~='?' && ...
                           mshres(4*(ii-1)+3,jj) ~='Z'
                        isfix = 1;
                    end
                end
                if isfree == 1
                    freebrick(freecnt) = ibrknum;
                    freecnt = freecnt + 1;
                    break
                end
            end
            
            if isfree~=1 && issea == 1
                seabrick(seacnt) = ibrknum;
                seacnt = seacnt + 1;
            elseif isfree~=1 && isfix == 1
                fixedbrick(fixcnt) = ibrknum;
                fixcnt = fixcnt + 1;
            end
            iny1 = iny2 + 1;
        end
        inz1 = inz2 + 1;
    end
    
    if isempty(seabrick)
        seabrick = nan;
    end
    if isempty(fixedbrick)
        fixedbrick = nan;
    end
end