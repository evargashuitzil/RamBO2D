function [rho_stairs, z_stairs] = makeTrue(data)


Z = data(:,1);      % Depth in meters
RhoX = data(:,2);   % Resistivity in ohm-m

rho_stairs = repelem(RhoX, 2);
thickness = diff(Z);         % layer thickness = next depth - current
thickness = [thickness; 45000]; 

% Build cumulative depth for plotting
z_cum = [0; cumsum(thickness)];
z_stairs = repelem(z_cum, 2);
z_stairs = z_stairs(2:end-1); % remove first and last extra points

end 