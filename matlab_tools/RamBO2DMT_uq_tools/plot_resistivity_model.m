function plot_resistivity_model(blocky_model, y_position, plot_color, line_width, line_style)
%--------------------------------------------------------------------------
% Plot a 1D resistivity profile (log10 resistivity) extracted at a given
% y-position from an OCCAM2DMT or blocky-Occam iteration file.
%--------------------------------------------------------------------------

if ~exist(blocky_model, 'file')
    fprintf('Model file %s not found\n', blocky_model);
    return;
end

try
    % ---- Read iteration file ----
    [stIter, nParams] = read_ITER(blocky_model);
    [folder,~,~] = fileparts(blocky_model);

    % ---- Read model + mesh ----
    [~,~,~,~,mshfile,~,~,~,bndofs,nlayer,irz,nrcol,columns,~,~,~,~,~,~] = ...
        read_MODEL(fullfile(folder, stIter.sModelFile));
    [~,~,~,~,~,~,~,~,~,~,meshy,meshz,~,~,mshres] = read_MESH(fullfile(folder, mshfile));

    % ---- Build cumulative mesh coordinates (y,z) + offsets ----
    sumy = cumsum([0; meshy]);
    sumz = cumsum([0; meshz]);
    yshift = bndofs - sumy(columns(1,1)+1);
    sumy = (sumy + yshift) / 1000; % km
    sumz = sumz / 1000;             % km

    % ---- Build regularization grid ----
    [REGY, REGZ, freebrick] = assemble_REG(nlayer, nrcol, columns, irz, mshres, sumy, sumz);

    % ---- Fill resistivity vector ----
    REGRHO = nan(size(REGY(1,:)));
    REGRHO(freebrick) = nParams(1:length(freebrick));

    % ---- Extract 1D column at target y ----
    ii = find(REGY(1,:) <= y_position & REGY(2,:) > y_position);
    if isempty(ii)
        fprintf('No data at y = %.2f km in %s\n', y_position, blocky_model);
        return;
    end

    % ---- Build clean staircase arrays ----
    ztops = REGZ(1, ii);
    zbots = REGZ(2, ii);
    rho   = REGRHO(ii);

    % Ensure layers connect perfectly
    zbots(1:end-1) = ztops(2:end);

    depth_vec = zeros(1, 2*numel(ii));
    rho_vec   = zeros(1, 2*numel(ii));
    idx = 1;
    for k = 1:numel(ii)
        depth_vec(idx)   = ztops(k);
        depth_vec(idx+1) = zbots(k);
        rho_vec(idx)     = rho(k); % convert from log10
        rho_vec(idx+1)   = rho(k);
        idx = idx + 2;
    end

    % ---- Plot stairs ----
    plot(rho_vec, depth_vec, ...
             'Color', plot_color, ...
             'LineWidth', line_width, ...
             'LineStyle', line_style);
    hold on;

%     set(gca,'YDir','reverse'); % depth increases down


    fprintf('Plotted model: %s\n', blocky_model);

catch ME
    fprintf('Error reading %s: %s\n', blocky_model, ME.message);
end
end
