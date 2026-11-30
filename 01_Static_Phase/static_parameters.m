function p = static_parameters()
% STATIC_PARAMETERS
% Static methanol-ethanol mixing in a rectangular tank.
% All parameters are expressed in SI units.

%% Tank geometry
p.V_tank = 1.0;           % Tank volume [m^3]
p.H = 0.21;               % Liquid height [m]
p.A = p.V_tank / p.H;     % Horizontal area [m^2]

%% Initial fuel composition
p.phi_M = 0.25;           % Methanol volume fraction
p.phi_E = 1 - p.phi_M;    % Ethanol volume fraction

p.V_M = p.phi_M * p.V_tank;
p.V_E = p.phi_E * p.V_tank;

%% Initial layer thicknesses
p.h_M = p.V_M / p.A;      % Methanol layer [m]
p.h_E = p.V_E / p.A;      % Ethanol layer [m]

%% Physical properties
p.T = 293.15;             % Temperature [K]
p.rho_M = 792;            % Methanol density [kg/m^3]
p.rho_E = 789;            % Ethanol density [kg/m^3]
p.D = 1.5e-9;            % Molecular diffusivity [m^2/s]
p.nu = 1.0e-6;           % Kinematic viscosity [m^2/s]
p.g = 9.81;              % Gravitational acceleration [m/s^2]

%% Target mass fraction
p.w_target = (p.rho_M * p.V_M) / ...
    (p.rho_M * p.V_M + p.rho_E * p.V_E);

%% Spatial discretisation
p.N = 100;               % Number of computational cells
p.dz = p.H / p.N;        % Cell height [m]
p.z = ((1:p.N)' - 0.5) * p.dz;

%% Initial layering
p.layering = 'methanol_top';

%% Simulation parameters
p.t_end = 180 * 24 * 3600; % Simulation duration [s]
p.homogeneity_target = 0.95;

end
