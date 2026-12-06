function dwdt = static_diffusion_model(~, w, p)
    % Governing equation for 1D molecular diffusion

    N = p.N;
    D = p.D;
    dz = p.dz;

    % Initialize the derivative vector
    dwdt = zeros(N, 1);

    % Bottom boundary: zero flux
    dwdt(1) = (D / dz^2) * (w(2) - w(1));

    % Interior computational cells
    for i = 2:N-1

        dwdt(i) = (D / dz^2) * ...
            (w(i+1) - 2*w(i) + w(i-1));

    end

    % Top boundary: zero flux
    dwdt(N) = (D / dz^2) * (w(N-1) - w(N));

end
