function dwdt = static_convection_model(~, w, p)

    % STATIC_CONVECTION_MODEL
    % One-dimensional diffusion with a density-dependent
    % natural convection mixing coefficient.

    %% Spatial discretisation
    w = w(:);
    N = length(w);
    dz = p.z(2) - p.z(1);

    %% Calculate mixture density
    rho = 1 ./ (w ./ p.rho_M + (1 - w) ./ p.rho_E);

    %% Calculate density gradient at cell interfaces
    drhodz = diff(rho) / dz;

    %% Identify unstable density gradients
    unstable_gradient = max(drhodz, 0);

    %% Calculate convection-induced diffusivity
    D_c = p.C_m * p.l_m^2 * sqrt((p.g / p.rho_ref) .* unstable_gradient);

    %% Calculate effective diffusivity
    D_eff = p.D + D_c;

    %% Calculate concentration gradient
    dwdz = diff(w) / dz;

    %% Calculate methanol flux at cell interfaces
    J = zeros(N + 1, 1);
    J(2:N) = -p.rho_ref .* D_eff .* dwdz;

    %% Zero-flux boundary conditions

    J(1) = 0;
    J(end) = 0;

    %% Methanol mass balance

    dwdt = -diff(J) / (p.rho_ref * dz);

end