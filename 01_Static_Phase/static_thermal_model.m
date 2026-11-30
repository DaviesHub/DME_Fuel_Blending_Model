function dydt = static_thermal_model(~,y,p)

    %% Extract state variables

    N = length(p.z);

    w = y(1:N);
    T = y(N+1:2*N);

    dz = p.z(2)-p.z(1);

    %% Temperature-dependent diffusivity

    D = p.D_ref .* exp( ...
        -(p.E_D/p.R) .* ...
        (1./T - 1/p.T_ref));

    %% Diffusivity at cell interfaces

    D_face = 0.5*(D(1:end-1) + D(2:end));

    %% Methanol diffusion flux

    J = zeros(N+1,1);

    J(2:N) = -D_face .* diff(w)/dz;

    % Zero-flux boundary conditions
    J(1) = 0;
    J(end) = 0;

    %% Methanol concentration derivative

    dwdt = -diff(J)/dz;

    %% Thermal diffusion flux

    q = zeros(N+1,1);

    q(2:N) = -p.alpha*diff(T)/dz;

    % Insulated boundary conditions
    q(1) = 0;
    q(end) = 0;

    %% Temperature derivative

    dTdt = -diff(q)/dz;

    % Half-sized boundary control volumes
    % for a grid containing z = 0 and z = H

    dwdt([1 end]) = 2*dwdt([1 end]);
    dTdt([1 end]) = 2*dTdt([1 end]);

    %% Combined state derivative

    dydt = [dwdt; dTdt];

end