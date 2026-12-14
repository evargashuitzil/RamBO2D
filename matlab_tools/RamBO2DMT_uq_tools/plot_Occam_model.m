function plot_Occam_model(occam_model, y_position, plot_color, line_width, line_style)
%--------------------------------------------------------------------------
% Plot a 1D resistivity profile (log10 resistivity) extracted at a given
% y-position from an OCCAM2DMT iteration file.
%--------------------------------------------------------------------------
if ~exist(occam_model, 'file')
    fprintf('Model file %s not found\n', occam_model);
    return;
end

try
    % ---- Read iteration file ----
    [stIter, nParams] = read_ITER(occam_model);
    [folder,~,~] = fileparts(occam_model);

    % ---- Read model + mesh ----
    [~,~,~,~,mshfile,~,~,~,bndofs,nlayer,irz,nrcol,columns,~,~,~,~,~,~] = ...
        read_MODEL(fullfile(folder, stIter.sModelFile));
    [~,~,~,~,~,~,~,~,~,~,meshy,meshz,~,~,mshres] = ...
        read_MESH(fullfile(folder, mshfile));

    % ---- Build cumulative mesh coordinates (y,z) + offsets ----
    sumy = cumsum([0; meshy]);
    sumz = cumsum([0; meshz]);
    yshift = bndofs - sumy(columns(1,1)+1);
    sumy = (sumy + yshift) / 1000;   % km
    sumz = sumz / 1000;               % km

    % ---- Build regularization grid ----
    [REGY, REGZ, freebrick] = assemble_REG(nlayer, nrcol, columns, irz, mshres, sumy, sumz);

    % ---- Fill resistivity vector ----
    REGRHO = nan(size(REGY(1,:)));
    REGRHO(freebrick) = nParams(1:length(freebrick));

    % ---- Extract 1D column at target y ----
    ii = find(REGY(1,:) <= y_position & REGY(2,:) > y_position);
    if isempty(ii)
        fprintf('No data at y = %.2f km in %s\n', y_position, occam_model);
        return;
    end

    % ---- Extract tops, bottoms, resistivity ----
    ztops = REGZ(1, ii);
    zbots = REGZ(2, ii);
    rho   = REGRHO(ii);

    % ---- Midpoint depth of each layer ----
    zmid = (ztops + zbots) / 2;

    % ---- Normal line plot ----
    plot(rho, zmid, ...
        'Color',     plot_color, ...
        'LineWidth', line_width, ...
        'LineStyle', line_style);
    hold on;

    fprintf('Plotted model: %s\n', occam_model);

catch ME
    fprintf('Error reading %s: %s\n', occam_model, ME.message);
end
end