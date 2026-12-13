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
    p.rho_M = 792;            % Methanol density at 20 deg C [kg/m^3]
    p.rho_E = 789;            % Ethanol density at 20 deg C [kg/m^3]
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
    p.layering = 'methanol_bottom';

    %% Simulation parameters
    p.tau = p.H^2 / (pi^2 * p.D);
    p.tend = 6 * p.tau;
    p.homogeneity_target = 0.95;

    %% Thermal properties
    p.rho = 790;           % [kg/m^3]
    p.c_p = 2450;          % [J/(kg·K)]
    p.k = 0.18;            % [W/(m·K)]

    % Thermal diffusivity
    p.alpha = p.k / (p.rho * p.c_p);  % [m^2/s]

    %% Natural convection parameters
    p.C_m = 0.1;           % dimensionless mixing coefficient
    p.l_m = 0.1 * p.H;     % characteristic mixing length [m]

    %% Temperature-dependent diffusion
    p.D_ref = 1.5e-9;        % [m^2/s]
    p.T_ref = 293.15;        % [K (20 deg C)]
    p.R = 8.314;             % [J/(mol·K)]

    % Assumed activation energy for sensitivity study
    p.E_D = 15000;            % [J/mol]

end